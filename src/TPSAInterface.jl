"""
Interface to Truncated Power Series Algebra (TPSA) packages. A TPSA package depends on this one,
makes its TPS types subtypes of `AbstractRealTPS` and `AbstractComplexTPS`, and defines the 
functions below for them (see "Implementing the interface" in the documentation).

The TPSs of a TPSA are truncated power series in `ndiffs` differentials x₁, x₂, ..., all on the
same footing (some packages distinguish variables and parameters, this interface does not). A
monomial is the list of its orders in the differentials, e.g. `[2,0,1]` for x₁²x₃. Trailing zeros
can be left out.

The monomials that a TPSA has (`isvalidm`) must include every divisor of each of them: e.g. all
monomials up to a total order, with lower orders for some differentials or groups of them. Then
sums, products and functions of TPSs are exact for all the monomials of the TPSA. A quotient by a
differential (`divdiff`) or a derivative (`deriv`) lacks the terms that come from monomials the
TPSA does not have: they are 0 instead, so functions of it are wrong there, and `cutdiff`
removes them. A composition is exact if it maps no monomial that the TPSA lacks to one that it 
has, see `compose!`.

A TPS type is a subtype of `Number` with Base's arithmetic (`+`, `-`, `*`, `/`, `^`, with numbers and
TPSs) and elementary functions, which users of this interface use directly: e.g. `sqrt`, `exp`,
`log`, `sin`, `cos`, `atan` (also with two arguments), `acos`, `abs`, `inv`, and for complex TPSs 
`real`, `imag`, `conj`, `angle`, `complex`.

The output is the first argument of every in-place function. It is overwritten, may have another 
number type if the result can be converted to it (e.g. a complex output for real inputs), and can 
be one of the inputs if not stated otherwise.
"""
module TPSAInterface
import LinearAlgebra: norm
export @FastTPSA, @FastTPSA!, AbstractTPS, AbstractRealTPS, AbstractComplexTPS

# --- Types ---
"""
    AbstractRealTPS <: Real
    AbstractComplexTPS <: Number
    AbstractTPS = Union{AbstractRealTPS,AbstractComplexTPS}

Supertypes of the TPS types of TPSA packages: methods written with the functions of this interface 
for them work for any TPSA package. A real TPS is a `Real` (it compares, e.g. for `max`, as a 
Dual number of ForwardDiff: by its coefficients in order); its coefficients have the number type 
`numtype`, which may be e.g. `Float32` or a SIMD vector.
"""
abstract type AbstractRealTPS <: Real end
abstract type AbstractComplexTPS <: Number end
const AbstractTPS = Union{AbstractRealTPS,AbstractComplexTPS}
@doc (@doc AbstractRealTPS) AbstractComplexTPS
@doc (@doc AbstractRealTPS) AbstractTPS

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

It is `IsTPS()` for the subtypes of `AbstractTPS`; a TPS type that is not one defines 
`is_tps(::Type{<:ItsTPS}) = IsTPS()`.
"""
is_tps(x) = is_tps(typeof(x))
is_tps(::Type) = IsNotTPS()
is_tps(::Type{<:AbstractTPS}) = IsTPS()

"Returns the number type of the coefficients of a TPS (or TPS type), or the type of a number."
numtype(t::Number) = numtype(typeof(t))
numtype(::Type{T}) where {T<:Number} = numtype(is_tps(T), T)
numtype(::IsNotTPS, ::Type{T}) where {T} = T
numtype(::IsTPS, ::Type{T}) where {T} = missing_method(numtype, T)
missing_method(f, T) = error("$T is a TPS type without a method of TPSAInterface.$f")

# --- Definition of a TPSA ("init") ---
"""
    getinit(t)

Returns the definition of the TPSA of the TPS `t`, for `init_tps`, `init_tps_type`, `ndiffs`, 
`totalord`, `nmonos`, `isvalidm` and `mono`. It is an object of the TPSA package. For any 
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

"Returns the number of differentials of the TPSA. `t` is a TPS or an `init`."
ndiffs(t) = ndiffs(getinit(t))
ndiffs(::Val{init}) where {init} = ndiffs(init)

"""
    totalord(t)

Returns the maximum total order of the monomials of the TPSA. `t` is a TPS or an `init`. The TPSA 
does not need to have all monomials up to this order, see `isvalidm`.
"""
totalord(t) = totalord(getinit(t))
totalord(::Val{init}) where {init} = totalord(init)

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

Returns a new TPS with the `i`-th coefficient (e.g. the `i`-th differential), or the coefficient of 
the monomial with orders `mono`, set to 1.
"""
mono(::Type{N}, init, i::Integer) where {N<:Number} =
  (t = init_tps(N, init); seti!(t, 1, i); return t)
mono(::Type{N}, init, mono) where {N<:Number} =
  (t = init_tps(N, init); setm!(t, 1, mono); return t)
mono(init, i) = mono(Float64, init, i)

"""
    like(x, refs...)

Returns the number `x` as a TPS of the TPSA of the first TPS in `refs`. If none of them is a TPS, or `x` is one
or is not a number, returns `x`.

Use it for a number that is stored next to TPSs, e.g. `[like(x, t), t]`, or set where one was: `convert` and
`promote` convert a number by the type of the TPS alone, which does not know the TPSA if it is not in the type
(GTPSA then uses its current `Descriptor`, which can be another one). A complex number next to a real TPS becomes
a complex TPS. For numbers without a TPS there is no cost.
"""
like(x, refs...) = is_tps(x) isa IsTPS ? x : next_to(first_tps(refs...), x)
# The first TPS of the arguments, or nothing (one less in each call: Julia 1.10 infers it for any number of them)
first_tps() = nothing
first_tps(ref, refs...) = is_tps(ref) isa IsTPS ? ref : first_tps(refs...)
next_to(ref, x) = x
next_to(::Nothing, x::Number) = x
function next_to(ref, x::Number)
  t = x isa Complex && !(numtype(ref) <: Complex) ? complex(zero(ref)) : zero(ref)
  seti!(t, x, 0)
  return t
end

# --- Coefficients ---
"Returns the zeroth order (scalar) part of the TPS `t`, or the number `t`."
scalar(t::Number) = scalar(is_tps(t), t)
scalar(::IsNotTPS, t) = t
scalar(::IsTPS, t) = missing_method(scalar, typeof(t))

"""
    geti(t, i::Integer)

Returns the `i`-th monomial coefficient of the TPS `t`, where `i=0` is the scalar part, and the 
monomials are sorted by order (`i=1:ndiffs(t)` are the differentials).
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

Sets the TPS `t` equal to `t1`, a TPS or a number. `t1` may be of another TPSA: its `i`-th 
differential is then the `i`-th of `t`, and the terms that the TPSA of `t` does not have are 
dropped.
"""
function copy_tps! end

"""
    gradient!(g, t)
    gradient(t)

First-order coefficients of the TPS `t` (the partial derivatives), of the first `length(g)` or of 
all differentials.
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
all differentials.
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
norm_tps(t::Number) = norm_tps(is_tps(t), t)
norm_tps(::IsNotTPS, t) = norm(t)
norm_tps(::IsTPS, t) = missing_method(norm_tps, typeof(t))

# --- Parts of a TPS ---
"""
    slice!(out, t, orders)
    slice(t, orders)

The terms of the TPS `t` with the specified orders. `orders` is the list of the orders, as for 
`getm`, but with a `:` for any order. Differentials that are not listed have order 0, or any 
order if the last entry is a `:` (for all the following differentials, also if there are none). 
E.g. `slice(t, (0,1,0,:))` are the terms that contain x₂ to first order and neither x₁ nor x₃. 
`out` cannot be `t`.
"""
slice!(out, t, orders) = low_slice!(out, t, orders, false)
slice(t, orders) = slice!(zero(t), t, orders)
@doc (@doc slice!) slice

"""
    par!(out, t, orders)
    par(t, orders)

As `slice`, but divided by the monomial with the specified orders, and differentials that are not 
listed may have any order. E.g. `par(t, (0,1,0))` is the factor of x₂ in the terms that contain x₂ 
to first order and neither x₁ nor x₃. As a quotient, it lacks terms of a truncated series (see 
`cutdiff`). `out` cannot be `t`.
"""
par!(out, t, orders) = low_slice!(out, t, orders, true)
par(t, orders) = par!(zero(t), t, orders)
@doc (@doc par!) par

function low_slice!(out, t, orders, par)
  out === t && error("The result of a slice cannot be the sliced TPS")
  os = Int[o isa Colon ? -1 : o for o in orders]
  rest = !isempty(os) && last(os) == -1
  n = length(os) - rest
  n <= ndiffs(t) || error("Received $n orders for $(ndiffs(t)) differentials")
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
    muldiff!(out, t, i::Integer, n::Integer=1)
    muldiff(t, i::Integer, n::Integer=1)

The TPS `t` times the `i`-th differential to the power `n`, without the terms that the TPSA does 
not have. `out` cannot be `t`.
"""
function muldiff!(out, t, i::Integer, n::Integer=1)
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
muldiff(t, i::Integer, n::Integer=1) = muldiff!(zero(t), t, i, n)
@doc (@doc muldiff!) muldiff

"""
    divdiff!(out, t, i::Integer, n::Integer=1)
    divdiff(t, i::Integer, n::Integer=1)

The quotient of the TPS `t` and the `i`-th differential to the power `n`, without remainder: the 
terms that do not contain this power are dropped. E.g. `divdiff` of 2 + 3x₁ + 4x₁²x₂ by x₁ is 
3 + 4x₁x₂, and that of a constant is 0. The quotient of a truncated series lacks terms, see 
`cutdiff`. `out` cannot be `t`.
"""
function divdiff!(out, t, i::Integer, n::Integer=1)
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
divdiff(t, i::Integer, n::Integer=1) = divdiff!(zero(t), t, i, n)
@doc (@doc divdiff!) divdiff

"""
    cutdiff!(out, t, i::Integer, n::Integer=1)
    cutdiff(t, i::Integer, n::Integer=1)

The TPS `t` without the terms whose product with the `i`-th differential to the power `n` is not 
in the TPSA. A quotient by this power (`divdiff`) or an `n`-th derivative (`deriv`) of a truncated 
series lacks these terms: they come from monomials that the TPSA does not have, and are 0 instead. 
A function of such a result is wrong there and right elsewhere, so `cutdiff` of it keeps the right 
terms. A product of results that lack different terms (e.g. derivatives in several differentials) 
is right where all of them are: apply `cutdiff` for each. If all monomials up to the order 
`totalord(t)` are in the TPSA, `cutdiff(t, i)` is `cutord(t, totalord(t))`, else (e.g. with lower 
orders for some differentials) `cutord` is not enough. `out` cannot be `t`.
"""
function cutdiff!(out, t, i::Integer, n::Integer=1)
  out === t && error("The result cannot be the input")
  n >= 0 || error("The power must not be negative, received $n")
  clear!(out)
  foreach_term(t) do mono, v
    mono[i] + n <= totalord(t) || return
    mono[i] += n
    isvalidm(t, mono) || return
    mono[i] -= n
    setm!(out, v, mono)
    return
  end
  return out
end
cutdiff(t, i::Integer, n::Integer=1) = cutdiff!(zero(t), t, i, n)
@doc (@doc cutdiff!) cutdiff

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

The derivative of the TPS `t` with respect to the `i`-th differential.
"""
function deriv! end
deriv(t, i) = deriv!(zero(t), t, i)
@doc (@doc deriv!) deriv

"""
    sincu(x)
    sinhcu(x)
    asincu(x)

`sin(x)/x`, `sinh(x)/x` and `asin(x)/x` of a number or a TPS, accurate near 0. For a number a Taylor
series near 0 (`|x| < 1/10`, for `asincu` `1/20`), whose derivatives (e.g. of dual numbers) stay
accurate where those of the quotient cancel. For a TPS the generic method sums the power series of
the TPS if its scalar part is small (`|s| < 1`, for `asincu` `1/2`), else divides; a TPSA package
may define faster methods.
"""
function sincu(x::Number)
  # Taylor series through x^8 for |x| < 0.1: its error x^10/39916800 is below eps(Float64)/2
  x2 = x*x
  s = 1 - x2/6*(1 - x2/20*(1 - x2/42*(1 - x2/72)))
  abs(x) < one(real(x))/10 && return s
  return sin(x)/x
end
function sinhcu(x::Number)
  # Taylor series through x^8 for |x| < 0.1, as in sincu
  x2 = x*x
  s = 1 + x2/6*(1 + x2/20*(1 + x2/42*(1 + x2/72)))
  abs(x) < one(real(x))/10 && return s
  return sinh(x)/x
end
function asincu(x::Number)
  # Taylor series through x^12 for |x| < 0.05 (coefficients c_{k+1} = c_k (2k+1)^2/((2k+2)(2k+3))):
  # its error 0.014 x^14 is below eps(Float64)/2
  x2 = x*x
  s = 1 + x2/6*(1 + 9*x2/20*(1 + 25*x2/42*(1 + 49*x2/72*(1 + 81*x2/110*(1 + 121*x2/156)))))
  abs(x) < one(real(x))/20 && return s
  return asin(x)/x
end
sincu(t::AbstractTPS) = abs(scalar(t)) < 1 ? even_series(t, k -> -1/((2k + 2)*(2k + 3))) : sin(t)/t
sinhcu(t::AbstractTPS) = abs(scalar(t)) < 1 ? even_series(t, k -> 1/((2k + 2)*(2k + 3))) : sinh(t)/t
asincu(t::AbstractTPS) =
  abs(scalar(t)) < 1/2 ? even_series(t, k -> (2k + 1)^2/((2k + 2)*(2k + 3))) : asin(t)/t
@doc (@doc sincu) sinhcu
@doc (@doc sincu) asincu

# The sum of c_k t^(2k), c_0 = 1, c_(k+1) = c_k ratio(k), until a term is below the precision of
# the coefficients relative to the sum (with a zero scalar part, until the terms are 0)
function even_series(t, ratio)
  t2 = t*t
  term = one(t)
  s = one(t)
  tol = eps(real(numtype(t)))
  for k in 0:1000
    term = term*t2*ratio(k)
    s += term
    norm_tps(term) <= tol*norm_tps(s) && return s
  end
  error("The series of a TPS with the scalar part $(scalar(t)) did not converge")
end
"`(sin(√x)/√x, cos(√x))` of a TPS."
function sincosq end

# --- Maps (vectors of TPSs) ---
"""
    compose!(m, m2, m1)

Sets `m` to `m2 ∘ m1`. `m1` has one TPS for each differential, `m` and `m2` are a TPS or a vector.

The result is exact for all the monomials of the TPSA if the substitution maps no monomial that 
the TPSA lacks to terms that it has; otherwise the terms of `m2` that the TPSA does not have 
contribute to terms it has. E.g. with a maximum order of x₁ and x₂ together below the total order, 
`m1[1] = x₁ + x₃` is not exact (x₁³ of `m2` would give x₁²x₃); with only a total order, neither is a 
scalar part; without the cross term x₃x₄ (but with x₄²), neither is `m1[3] = x₃ + x₄`. If each 
`m1[i]` is xᵢ times a series (e.g. x₁ + x₁x₃), the image of a monomial consists of its multiples 
and the result is always exact.
"""
function compose! end

"""
    inv!(m, m1)

Sets `m` to the inverse of the map `m1`, ignoring its scalar part. Both have one TPS for each 
differential. Exact under the condition of `compose!` (the scalar part aside). The linear part of
`m1` must be invertible (else an error). A TPSA package may invert only some maps (e.g. GTPSA
requires them to be linear in its parameters).
"""
function inv! end

"""
    pminv!(m, m1, vars)

Sets `m` to the partial inverse of the map `m1`: with y = m1(x), it gives xᵢ for `i` in `vars` and 
yᵢ for the others, as functions of yᵢ for `i` in `vars` and xᵢ for the others. The linear part of
the yᵢ in the xⱼ, `i` and `j` in `vars`, must be invertible (else an error).
"""
function pminv! end

"Sets the TPS `g` to `F⋅∇h`, with a vector of TPSs `F` and a TPS `h`: `fgrad!(g, F, h)`."
function fgrad! end

"""
    liebra!(G, F, H)

Sets `G` to the Lie bracket of the vector fields `F` and `H` (vectors of TPSs): 
`Gᵢ = F⋅∇Hᵢ - H⋅∇Fᵢ`, so that `G⋅∇` is the commutator `F⋅∇ H⋅∇ - H⋅∇ F⋅∇`.
"""
function liebra! end

include("fast.jl")
include("generic.jl")

end
