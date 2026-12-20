"""
Interface to Truncated Power Series Algebra (TPSA) packages. Each package is a package extension 
that defines the functions below for its types.

The TPSs of a TPSA are truncated power series in `ndiffs` variables, all on the same footing 
(some packages distinguish variables and parameters, this interface does not). A monomial is the 
list of its orders in the variables, e.g. `[2,0,1]` for x₁²x₃. Trailing zeros can be left out.

The output is the first argument of every in-place function. It is overwritten, may have another 
number type if the result can be converted to it (e.g. a complex output for real inputs), and can 
be one of the inputs if not stated otherwise.
"""
module TPSAInterface
import LinearAlgebra: norm

# --- Types ---
"Trait of TPSs, see `is_tps`."
struct IsTPS end
"Trait of everything that is not a TPS, see `is_tps`."
struct IsNotTPS end

"""
    is_tps(x)
    is_tps(::Type)

Returns `IsTPS()` if `x` is a TPS or a TPS type, else `IsNotTPS()`. Dispatch on it to choose the 
method for TPSs:

    f(x) = f(is_tps(x), x)
    f(::IsTPS, x) = ...
    f(::IsNotTPS, x) = ...

A TPSA package defines `is_tps(::Type{<:ItsTPS}) = IsTPS()`.
"""
is_tps(x) = is_tps(typeof(x))
is_tps(::Type) = IsNotTPS()

"Returns the number type of the coefficients of a TPS (or TPS type), or the type of a number."
numtype(t::Number) = numtype(typeof(t))
numtype(::Type{T}) where {T<:Number} = T

# --- Definition of a TPSA ("init") ---
"""
    getinit(t)

Returns the definition of the TPSA of the TPS `t`, for `init_tps`, `init_tps_type`, `ndiffs`, 
`totalord`, `maxord`, `nmonos`, `isvalidm` and `mono`. It is an object of the TPSA package. For any 
such `init`, `Val(init)` is the same TPSA, but known to the compiler: packages with TPS types that 
contain the definition use these types for it.

Two TPSs have the same TPSA if their `getinit` are equal.
"""
function getinit end

"""
    init_tps(::Type{N}, init)

Returns a new TPS equal to zero, with coefficients of number type `N`.
"""
function init_tps end
init_tps(::Type{N}, v::Val{init}) where {N,init} = init_static_tps(typeof(init), N, v)

"""
    init_tps_type(::Type{N}, init)

Returns the type of `init_tps(N, init)`.
"""
function init_tps_type end
init_tps_type(::Type{N}, v::Val{init}) where {N,init} =
  init_static_tps_type(typeof(init), N, v)

"""
    init_static_tps(::Type{I}, ::Type{N}, ::Val{init})
    init_static_tps_type(::Type{I}, ::Type{N}, ::Val{init})

`init_tps(N, Val(init))` and `init_tps_type(N, Val(init))` for an `init` of type `I`, for a TPSA 
package to define for its type `I` (if it has TPS types that contain the definition).
"""
function init_static_tps end
function init_static_tps_type end
@doc (@doc init_static_tps) init_static_tps_type

"Returns the number of variables of the TPSA. `t` is a TPS or an `init`."
ndiffs(t) = ndiffs(getinit(t))
ndiffs(::Val{init}) where {init} = ndiffs(init)

"""
    totalord(t)

Returns the maximum total order of the monomials of the TPSA. `t` is a TPS or an `init`. `maxord` is 
the maximum order in one variable.
"""
totalord(t) = totalord(getinit(t))
totalord(::Val{init}) where {init} = totalord(init)

"""
    maxord(t, i::Integer)

Returns the maximum order in the `i`-th variable of the monomials of the TPSA. `t` is a TPS or an 
`init`.
"""
maxord(t, i::Integer) = maxord(getinit(t), i)
maxord(::Val{init}, i::Integer) where {init} = maxord(init, i)

"Returns the number of monomial coefficients of the TPSA. `t` is a TPS or an `init`."
nmonos(t) = nmonos(getinit(t))
nmonos(::Val{init}) where {init} = nmonos(init)

"""
    isvalidm(t, mono) -> Bool

Returns `true` if the TPSA has the monomial with orders `mono`. `t` is a TPS or an `init`.
"""
isvalidm(t, mono) = isvalidm(getinit(t), mono)
isvalidm(::Val{init}, mono) where {init} = isvalidm(init, mono)

"""
    mono([::Type{N}=Float64, ] init, i::Integer)
    mono([::Type{N}=Float64, ] init, mono)

Returns a new TPS with the `i`-th coefficient (e.g. the `i`-th variable), or the coefficient of 
the monomial with orders `mono`, set to 1.
"""
mono(::Type{N}, init, i::Integer) where {N<:Number} =
  (t = init_tps(N, init); seti!(t, 1, i); return t)
mono(::Type{N}, init, mono) where {N<:Number} =
  (t = init_tps(N, init); setm!(t, 1, mono); return t)
mono(init, i) = mono(Float64, init, i)

# --- Coefficients ---
"Returns the zeroth order (scalar) part of the TPS `t`, or the number `t`."
scalar(t::Number) = t

"""
    geti(t, i::Integer)

Returns the `i`-th monomial coefficient of the TPS `t`, where `i=0` is the scalar part, and the 
monomials are sorted by order (`i=1:ndiffs(t)` are the variables).
"""
function geti end

"`seti!(t, v, i)`: sets the `i`-th monomial coefficient (as in `geti`) of the TPS `t` to `v`."
function seti! end

"Returns the coefficient of the monomial with orders `mono`: `getm(t, mono)`."
function getm end

"Sets the coefficient of the monomial with orders `mono` to `v`: `setm!(t, v, mono)`."
function setm! end

"""
    trysetm!(t, v, mono) -> Bool

As `setm!` if the TPSA has the monomial with orders `mono`, else does nothing. Returns if it has.
"""
trysetm!(t, v, mono) = isvalidm(t, mono) && (setm!(t, v, mono); true)

"Sets all monomial coefficients of the TPS `t` to 0."
function clear! end

"""
    cycle!(t, i::Integer; mono=nothing, val=nothing)

Returns the index of the next nonzero monomial coefficient of the TPS `t` after the `i`-th (start 
with `i=-1`), or a negative number if there are none. If provided, its orders are written to the 
`Vector{UInt8}` `mono` and its coefficient to the `Ref{numtype(t)}` `val`. See `foreach_term`.
"""
function cycle! end

"""
    foreach_term(f, t)

Calls `f(mono, v)` for each nonzero term of the TPS `t`, with the orders of its monomial and its 
coefficient. `mono` is the same `Vector{UInt8}` for all terms; `f` may change it.
"""
@inline function foreach_term(f::F, t) where {F}
  mono = zeros(UInt8, ndiffs(t))
  val = Ref{numtype(t)}()
  i = cycle!(t, -1; mono=mono, val=val)
  while i >= 0
    f(mono, val[])
    i = cycle!(t, i; mono=mono, val=val)
  end
  return
end

"""
    copy_tps!(t, t1)

Sets the TPS `t` equal to `t1`, a TPS or a number. `t1` may be of another TPSA: its `i`-th variable 
is then the `i`-th of `t`, and the terms that the TPSA of `t` does not have are dropped.
"""
function copy_tps! end

"""
    gradient!(g, t)
    gradient(t)

First-order coefficients of the TPS `t` (the partial derivatives), of the first `length(g)` or of 
all variables.
"""
function gradient!(g, t)
  for i in eachindex(g)
    g[i] = geti(t, i)
  end
  return g
end
gradient(t) = gradient!(Vector{numtype(t)}(undef, ndiffs(t)), t)
@doc (@doc gradient!) gradient

"""
    jacobian!(J, m)
    jacobian(m)

First-order coefficients of each TPS of `m` in the rows of `J`, of the first `size(J, 2)` or of 
all variables.
"""
function jacobian!(J, m)
  for j in axes(J, 2), i in axes(J, 1)
    J[i,j] = geti(m[i], j)
  end
  return J
end
jacobian(m) = jacobian!(Matrix{numtype(eltype(m))}(undef, length(m), ndiffs(first(m))), m)
@doc (@doc jacobian!) jacobian

"Returns the sum of the absolute values of all monomial coefficients, or the norm of a number."
norm_tps(t::Number) = norm(t)

# --- Parts of a TPS ---
"""
    slice!(out, t, orders)
    slice(t, orders)

The terms of the TPS `t` with the specified orders. `orders` is the list of the orders, as for 
`getm`, but with a `:` for any order. Variables that are not listed have order 0, or any order if 
the last entry is a `:` (for all the following variables, also if there are none). E.g. `slice(t, (0,1,0,:))` are the terms that contain x₂ to first order and 
neither x₁ nor x₃. `out` cannot be `t`.
"""
slice!(out, t, orders) = low_slice!(out, t, orders, false)
slice(t, orders) = slice!(zero(t), t, orders)
@doc (@doc slice!) slice

"""
    par!(out, t, orders)
    par(t, orders)

As `slice`, but divided by the monomial with the specified orders, and variables that are not 
listed may have any order. E.g. `par(t, (0,1,0))` is the factor of x₂ in the terms that contain x₂ 
to first order and neither x₁ nor x₃. `out` cannot be `t`.
"""
par!(out, t, orders) = low_slice!(out, t, orders, true)
par(t, orders) = par!(zero(t), t, orders)
@doc (@doc par!) par

function low_slice!(out, t, orders, par)
  out === t && error("The result of a slice cannot be the sliced TPS")
  os = Int[o isa Colon ? -1 : o for o in orders]
  rest = !isempty(os) && last(os) == -1
  n = length(os) - rest
  n <= ndiffs(t) || error("Received $n orders for $(ndiffs(t)) variables")
  clear!(out)
  foreach_term(t) do mono, v
    for i in 1:n
      os[i] == -1 && continue
      mono[i] == os[i] || return
      par && (mono[i] = 0)
    end
    (par || rest || all(i->mono[i] == 0, n+1:length(mono))) && setm!(out, v, mono)
    return
  end
  return out
end

"""
    mulvar!(out, t, i::Integer, n::Integer=1)
    mulvar(t, i::Integer, n::Integer=1)

The TPS `t` times the `i`-th variable to the power `n`, without the terms that the TPSA does not 
have. `out` cannot be `t`.
"""
function mulvar!(out, t, i::Integer, n::Integer=1)
  out === t && error("The result cannot be the input")
  n >= 0 || error("The power must not be negative, received $n")
  clear!(out)
  foreach_term(t) do mono, v
    mono[i] + n <= totalord(t) || return
    mono[i] += n
    trysetm!(out, v, mono)
    return
  end
  return out
end
mulvar(t, i::Integer, n::Integer=1) = mulvar!(zero(t), t, i, n)
@doc (@doc mulvar!) mulvar

"""
    divvar!(out, t, i::Integer, n::Integer=1)
    divvar(t, i::Integer, n::Integer=1)

The quotient of the TPS `t` and the `i`-th variable to the power `n`, without remainder: the terms 
that do not contain this power are dropped. E.g. `divvar` of 2 + 3x₁ + 4x₁²x₂ by x₁ is 3 + 4x₁x₂, and 
that of a constant is 0. `out` cannot be `t`.
"""
function divvar!(out, t, i::Integer, n::Integer=1)
  out === t && error("The result cannot be the input")
  n >= 0 || error("The power must not be negative, received $n")
  clear!(out)
  foreach_term(t) do mono, v
    mono[i] >= n || return
    mono[i] -= n
    setm!(out, v, mono)
    return
  end
  return out
end
divvar(t, i::Integer, n::Integer=1) = divvar!(zero(t), t, i, n)
@doc (@doc divvar!) divvar

"""
    cutvar!(out, t, i::Integer)
    cutvar(t, i::Integer)

The TPS `t` without the terms whose product with the `i`-th variable is not in the TPSA. These are 
the terms that a quotient by this variable (`divvar`) or a derivative (`deriv`) of a truncated 
series, or a function of it, does not have or has incomplete. If all monomials up to the order 
`totalord(t)` are in the TPSA, it is `cutord(t, totalord(t))`, else (e.g. for a lower order of some 
variables) `cutord` is not enough. `out` cannot be `t`.
"""
function cutvar!(out, t, i::Integer)
  out === t && error("The result cannot be the input")
  clear!(out)
  foreach_term(t) do mono, v
    mono[i] += 1
    isvalidm(t, mono) || return
    mono[i] -= 1
    setm!(out, v, mono)
    return
  end
  return out
end
cutvar(t, i::Integer) = cutvar!(zero(t), t, i)
@doc (@doc cutvar!) cutvar

"""
    getord!(out, t, ord::Integer)
    getord(t, ord::Integer)

The terms of order `ord` of the TPS `t`.
"""
function getord! end
getord(t, ord) = getord!(zero(t), t, ord)
@doc (@doc getord!) getord

"""
    cutord!(out, t, ord::Integer)
    cutord(t, ord::Integer)

The TPS `t` without the terms of order `ord` and above or, if `ord` is negative or zero, without 
those of order `abs(ord)` and below.
"""
function cutord! end
cutord(t, ord) = cutord!(zero(t), t, ord)
@doc (@doc cutord!) cutord

# --- Operations ---
"Sets the TPS `t` to `a + b` (TPSs or numbers, at least one TPS): `add!(t, a, b)`."
function add! end
"Sets the TPS `t` to `a - b` (TPSs or numbers, at least one TPS): `sub!(t, a, b)`."
function sub! end
"Sets the TPS `t` to `a * b` (TPSs or numbers, at least one TPS): `mul!(t, a, b)`."
function mul! end
"Sets the TPS `t` to `a / b` (TPSs or numbers, at least one TPS): `div!(t, a, b)`."
function div! end
"Sets the TPS `t` to `a ^ b` (TPSs or numbers, at least one TPS): `pow!(t, a, b)`."
function pow! end

"Sets the TPS `t` to `real(t1)`: `real!(t, t1)`."
real!(t, t1) = copy_tps!(t, real(t1))
"Sets the TPS `t` to `imag(t1)`: `imag!(t, t1)`."
imag!(t, t1) = copy_tps!(t, imag(t1))

"""
    deriv!(out, t, i::Integer)
    deriv(t, i::Integer)

The derivative of the TPS `t` with respect to the `i`-th variable.
"""
function deriv! end
deriv(t, i) = deriv!(zero(t), t, i)
@doc (@doc deriv!) deriv

"`sin(x)/x` of a TPS."
function sincu end
"`sinh(x)/x` of a TPS."
function sinhcu end
"`asin(x)/x` of a TPS."
function asincu end
"`(sin(√x)/√x, cos(√x))` of a TPS."
function sincosq end

# --- Maps (vectors of TPSs) ---
"""
    compose!(m, m2, m1)

Sets `m` to `m2 ∘ m1`. `m1` has one TPS for each variable, `m` and `m2` are a TPS or a vector.
"""
function compose! end

"""
    inv!(m, m1)

Sets `m` to the inverse of the map `m1`, ignoring its scalar part. Both have one TPS for each 
variable.
"""
function inv! end

"""
    pinv!(m, m1, vars)

Sets `m` to the partial inverse of the map `m1`: with y = m1(x), it gives xᵢ for `i` in `vars` and 
yᵢ for the others, as functions of yᵢ for `i` in `vars` and xᵢ for the others.
"""
function pinv! end

"Sets the TPS `g` to `F⋅∇h`, with a vector of TPSs `F` and a TPS `h`: `fgrad!(g, F, h)`."
function fgrad! end

"`liebra!(G, F, H)`: sets `G` to the Lie bracket of the Hamiltonian vector fields `F` and `H`."
function liebra! end

end
