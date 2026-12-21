# --- @FastTPSA ---
# Expansion of each expression with operations (see the docstring of @FastTPSA):
#
#   let a1 = <leaf 1>, a2 = <leaf 2>, ...
#     if any_tps(a1, a2, ...) isa IsTPS   # (by the inferred type: one branch is compiled)
#       <TPS branch>
#     else
#       <the expression as written>
#     end
#   end
#
# The TPS branch evaluates the operations with fast(f, args...), whose TPSA package methods use
# temporaries, and copies the result into a new TPS with fast_result, inside a try that gives the 
# temporaries back after an exception. For @FastTPSA! lhs = ex: the leaves are bound without a let,
# the first is the TPS of lhs, the last operation writes into it (fast_into!), and the other branch 
# is lhs = <ex as written>.

# Functions that @FastTPSA evaluates with fast, by name: the function is that of the caller's
# scope, a TPSA package gives fast methods for the functions it knows
const FAST_FUNCTIONS = Set{Symbol}([:+, :-, :*, :/, :^,
  :sqrt, :exp, :log, :log10, :sin, :cos, :tan, :cot, :sec, :csc, :sinh, :cosh, :tanh, :coth,
  :sech, :csch, :asin, :acos, :atan, :acot, :asec, :acsc, :asinh, :acosh, :atanh, :acoth, :asech,
  :acsch, :sinc, :sincu, :sinhc, :sinhcu, :asinc, :asincu, :asinhc, :asinhcu, :erf, :erfc, :erfcx,
  :erfi, :inv, :abs, :conj, :real, :imag, :angle, :complex, :zero, :one, :norm, :norm_tps,
  # (GTPSA's, which @FastGTPSA had: a package without them calls them as they are)
  :unit, :rect, :polar, :normTPS])

"""
    fast(f, args...)

`f(args...)` in the TPS branch of `@FastTPSA`: a TPSA package gives methods for its TPSs and
temporaries that return a temporary. Arguments that are temporaries are released (the last first).
The fallback calls `f` with the temporaries converted to TPSs (`fast_value`).
"""
@inline fast(f::F, a) where {F} = f(fast_value(a))
@inline function fast(f::F, a, b) where {F}
  vb = fast_value(b)
  va = fast_value(a)
  return f(va, vb)
end
@inline function fast(f::F, args...) where {F}
  vs = reverse(map(fast_value, reverse(args)))
  return f(vs...)
end

"`fast_value(x)`: a temporary of `@FastTPSA` as a new TPS (it is released), anything else as it is."
@inline fast_value(x) = x

"`fast_result(x)`: the result of the TPS branch of `@FastTPSA`, a temporary as a new TPS."
@inline fast_result(x) = fast_value(x)

"""
    fast_result!(t, x)

Sets the TPS `t` to the result `x` of the TPS branch of `@FastTPSA!` (a temporary is released), and
returns `t`.
"""
fast_result!(t, x) = (copy_tps!(t, fast_value(x)); return t)

"""
    fast_into!(t, f, args...)

Sets the TPS `t` to `f(args...)`, the last operation of the TPS branch of `@FastTPSA!`, and returns
`t`. A TPSA package may write into `t` directly; `t` can be one of the `args`.
"""
@inline fast_into!(t, f::F, args...) where {F} = fast_result!(t, fast(f, args...))

"""
    any_tps(args...)

`IsTPS()` if one of the arguments is a TPS (see `is_tps`), else `IsNotTPS()`.
"""
@inline any_tps(args...) = or_tps(map(is_tps, args))
or_tps(::Tuple{Vararg{IsNotTPS}}) = IsNotTPS()
or_tps(::Tuple) = IsTPS()

# The first TPS of a, b (b is the first of the others, or nothing)
@inline pick_tps(::IsTPS, a, b) = a
@inline pick_tps(::IsNotTPS, a, b) = b

"""
    fast_tps_state(t)
    fast_restore!(state)

For a TPSA package with temporaries: their state (of the TPSA of the TPS `t`, the first TPS of the
expression), and setting it back after an exception in the TPS branch of `@FastTPSA`.
"""
fast_tps_state(t) = nothing # (also for no TPS: t === nothing)
fast_restore!(::Nothing) = nothing
@doc (@doc fast_tps_state) fast_restore!

# --- The macros ---
# (The expressions given to these functions are escaped by the macro once at the end)

isfastcall(ex) = ex isa Expr && ex.head == :call && ex.args[1] isa Symbol &&
  ex.args[1] in FAST_FUNCTIONS && length(ex.args) >= 2 &&
  !any(a -> a isa Expr && a.head in (:..., :parameters, :kw), @view ex.args[2:end])

isliteral(x) = x isa Number || x isa QuoteNode || x isa AbstractString || x isa AbstractChar

isdotted(x::Symbol) = (s = string(x); length(s) > 1 && s[1] == '.')
isdotted(x::Expr) = isdotted(x.head) || (x.head == :. && Meta.isexpr(x.args[end], :tuple)) ||
                    any(isdotted, x.args)
isdotted(x) = false

# The expression as written with the leaves replaced by symbols (pushed to leaves as
# symbol => leaf), and the expression with the operations as calls of fast
function split_leaves!(leaves, ex)
  if isfastcall(ex)
    f = ex.args[1]
    args = Any[]
    fargs = Any[]
    for a in @view ex.args[2:end]
      p, q = split_leaves!(leaves, a)
      push!(args, p)
      push!(fargs, q)
    end
    plain = Expr(:call, f, args...)
    if f in (:+, :*) && length(fargs) > 2  # as Julia: from the left
      fex = Expr(:call, fast, f, fargs[1], fargs[2])
      for a in @view fargs[3:end]
        fex = Expr(:call, fast, f, fex, a)
      end
    else
      fex = Expr(:call, fast, f, fargs...)
    end
    return plain, fex
  elseif isliteral(ex)
    return ex, ex
  else
    s = gensym("leaf")
    push!(leaves, s => ex)
    return s, s
  end
end

# The expansion of the expression ex, or for @FastTPSA! of the assignment lhs = ex (into the TPS
# of lhs, if it is one; for other types the assignment as written)
function fast_expr(ex, lhs=nothing)
  isop = isfastcall(ex) && !isdotted(ex)
  isnothing(lhs) && !isop && return ex
  leaves = Pair{Symbol,Any}[]
  if !isnothing(lhs) # (evaluated first, as the TPS to write into)
    l = gensym("lhs")
    push!(leaves, l => lhs)
  end
  if isop
    plain, fex = split_leaves!(leaves, ex)
  else # (@FastTPSA!: the value is copied into the TPS)
    plain = fex = gensym("leaf")
    push!(leaves, fex => ex)
  end
  isempty(leaves) && return ex
  syms = first.(leaves)
  if isnothing(lhs)
    result = Expr(:call, fast_result, fex)
  elseif isop # the last operation into the TPS
    result = Expr(:call, fast_into!, l, fex.args[2:end]...)
  else
    result = Expr(:call, fast_result!, l, fex)
  end
  # The TPS branch: the temporaries are given back after an exception
  state = gensym("state")
  tpsbranch = quote
    $state = $fast_tps_state($(foldr((s, r) -> Expr(:call, pick_tps, Expr(:call, is_tps, s), s, r), 
                                    syms; init=nothing)))
    try
      $result
    catch
      $fast_restore!($state)
      rethrow()
    end
  end
  trait = isnothing(lhs) ? Expr(:call, any_tps, syms...) : Expr(:call, is_tps, l)
  # The trait is a singleton type, so the branch is decided by type inference: for other types
  # the TPS branch is not compiled, the code is the expression as written. For @FastTPSA! the 
  # variable of lhs is not assigned in the TPS branch (Julia 1.10 would allocate a variable assigned 
  # the value of a try)
  binds = [Expr(:(=), s, v) for (s, v) in leaves]
  if isnothing(lhs)
    return Expr(:let, Expr(:block, binds...), Expr(:if, Expr(:call, isa, trait, IsTPS), tpsbranch, plain))
  else # (no let, so that lhs = plain assigns the variable of the caller's scope)
    push!(tpsbranch.args, l)
    return Expr(:block, binds..., 
                Expr(:if, Expr(:call, isa, trait, IsTPS), tpsbranch, Expr(:(=), lhs, plain)))
  end
end

const COMPOUND = Dict(:(+=) => :+, :(-=) => :-, :(*=) => :*, :(/=) => :/, :(^=) => :^)

# Rewrites every assignment in ex: not inside quotes, not the iterations of loops and generators,
# not function signatures, and for @FastTPSA! not the bindings of let and the fields of tuples
function fast_block(ex, inplace::Bool)
  ex isa Expr || return ex
  ex.head in (:quote, :inert) && return ex
  rec(a) = fast_block(a, inplace)
  # (for @FastTPSA!, a tuple's a = x is a field of a named tuple)
  inplace && ex.head in (:tuple, :parameters) && return ex
  if ex.head in (:for, :while, :function, :->) || (ex.head == :let && inplace)
    return Expr(ex.head, ex.args[1], map(rec, ex.args[2:end])...)
  elseif ex.head == :generator
    return Expr(ex.head, rec(ex.args[1]), ex.args[2:end]...)
  end
  if ex.head in keys(COMPOUND) && !isdotted(ex)
    lhs = ex.args[1]
    ex = Expr(:(=), lhs, Expr(:call, COMPOUND[ex.head], lhs, ex.args[2]))
  end
  if ex.head == :(=) && !isdotted(ex)
    lhs, rhs = ex.args
    # (a short function definition: its body)
    Meta.isexpr(lhs, (:call, :where)) && return Expr(:(=), lhs, rec(rhs))
    inplace && return fast_expr(rhs, lhs)
    isfastcall(rhs) && return Expr(:(=), lhs, fast_expr(rhs))
    return Expr(:(=), lhs, rec(rhs))
  end
  return Expr(ex.head, map(rec, ex.args)...)
end

"""
    @FastTPSA expr
    @FastTPSA begin ... end

Evaluates the expression, or each right hand side of an assignment in the block (also `+=`,
`-=`, `*=`, `/=`, `^=`), with the temporaries of the TPSA package if it contains a TPS: only the
result is a new TPS. For any other type it is the expression exactly as written.

The operations are `+`, `-`, `*`, `/`, `^` and the functions of `TPSAInterface.FAST_FUNCTIONS` (as
they are called where the macro is used). Everything else (variables, indexing, literals, calls
of other functions, conditionals) is a leaf: the leaves are evaluated first, from left to right,
and the result is computed with the temporaries if one of them is a TPS (decided by the types, so
for other types only the expression as written is compiled). After an exception the temporaries
are given back. Broadcasted expressions are left as they are.
"""
macro FastTPSA(ex)
  if ex isa Expr && (ex.head == :block || ex.head == :(=) || ex.head in keys(COMPOUND))
    return esc(fast_block(ex, false))
  else
    return esc(fast_expr(ex))
  end
end

"""
    @FastTPSA! lhs = expr
    @FastTPSA! begin ... end

As `@FastTPSA`, but writes the result into the TPS `lhs` of each assignment (also `+=` etc.): if
`lhs` is a TPS no new TPS is made. The last operation writes into `lhs`, so it may be left partly
written if an exception occurs. For any other type of `lhs` it is the assignment as written. The 
left hand sides are evaluated first, so they must be defined.
"""
macro FastTPSA!(ex)
  return esc(fast_block(ex, true))
end
