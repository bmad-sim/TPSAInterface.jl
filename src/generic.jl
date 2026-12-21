# --- Functions of Base for the TPSs of any TPSA package, with the functions of the interface ---

# Base's functions of Real numbers promote a number by its type, which does not know the TPSA (e.g.
# GTPSA's Descriptor) of the TPS: here the number takes the TPSA of the TPS t (the first TPS
# argument). (Base's number types: those of ForwardDiff and ReverseDiff have their own methods)
const BaseReal = Union{AbstractFloat,Integer,Rational,AbstractIrrational}
like(t, x::AbstractTPS) = x
like(t, x) = (r = zero(t); seti!(r, x, 0); return r)
like(t::AbstractRealTPS, x::Complex) = (r = complex(zero(t)); seti!(r, x, 0); return r)

# (a NaN scalar part is the result, as for Base's floating-point numbers)
Base.max(x::AbstractRealTPS, y::AbstractRealTPS) =
  isnan(scalar(x)) ? x : (isnan(scalar(y)) ? y : ifelse(isless(y, x), x, y))
Base.min(x::AbstractRealTPS, y::AbstractRealTPS) =
  isnan(scalar(x)) ? x : (isnan(scalar(y)) ? y : ifelse(isless(y, x), y, x))
Base.minmax(x::AbstractRealTPS, y::AbstractRealTPS) =
  isnan(scalar(x)) ? (x, x) : (isnan(scalar(y)) ? (y, y) : ifelse(isless(y, x), (y, x), (x, y)))
for f in (:max, :min, :minmax)
  @eval Base.$f(x::AbstractRealTPS, y::BaseReal) = Base.$f(x, like(x, y))
  @eval Base.$f(x::BaseReal, y::AbstractRealTPS) = Base.$f(like(y, x), y)
end
# (Base's isapprox, with promote(x, y) replaced: the number itself is used in x - y, as a TPS
# cannot hold the scalar part -0.0)
Base.isapprox(x::AbstractTPS, y::Union{BaseReal,Complex{<:BaseReal}}; kwargs...) =
  isapprox_tps(x, y, x, like(x, y); kwargs...)
Base.isapprox(x::Union{BaseReal,Complex{<:BaseReal}}, y::AbstractTPS; kwargs...) =
  isapprox_tps(x, y, like(y, x), y; kwargs...)
Base.isapprox(x::AbstractTPS, y::AbstractTPS; kwargs...) =
  invoke(isapprox, Tuple{Number,Number}, x, y; kwargs...)
function isapprox_tps(x, y, x′, y′; atol::Real=0, rtol::Real=Base.rtoldefault(x,y,atol),
                      nans::Bool=false, norm::Function=abs)
  return x == y || (isfinite(x) && isfinite(y) &&
                    norm(x-y) <= max(atol, rtol*max(norm(x′), norm(y′)))) ||
         (nans && isnan(x) && isnan(y))
end
Base.sign(t::AbstractRealTPS) = t > 0 ? one(t) : (t < 0 ? -one(t) : like(t, isnan(scalar(t)) ? NaN : 0))
# The default relative tolerance of isapprox: that of the coefficients (as ForwardDiff)
Base.rtoldefault(::Union{T,Type{T}}) where {T<:AbstractTPS} = Base.rtoldefault(real(numtype(T)))

# Three arguments, at least one a TPS: all combinations
for (X, Y, Z) in ((:AbstractRealTPS, :BaseReal, :BaseReal), (:BaseReal, :AbstractRealTPS, :BaseReal),
                  (:BaseReal, :BaseReal, :AbstractRealTPS), (:AbstractRealTPS, :AbstractRealTPS, :BaseReal),
                  (:AbstractRealTPS, :BaseReal, :AbstractRealTPS), (:BaseReal, :AbstractRealTPS, :AbstractRealTPS),
                  (:AbstractRealTPS, :AbstractRealTPS, :AbstractRealTPS))
@eval begin
Base.muladd(x::$X, y::$Y, z::$Z) = x*y + z
function Base.clamp(x::$X, lo::$Y, hi::$Z)
  t = x isa AbstractTPS ? x : (lo isa AbstractTPS ? lo : hi)
  return ifelse(x > hi, like(t, hi), ifelse(x < lo, like(t, lo), like(t, x)))
end
end
end

# Functions that Base's methods for Real numbers call with float(t), which is t (else an endless
# recursion or a MethodError). Written with the scalar part s and the rest u = t - s (whose scalar
# part is exactly 0), so that the scalar part is Base's function of s
Base.deg2rad(t::AbstractTPS) = t*(pi/180)
Base.rad2deg(t::AbstractTPS) = t*(180/pi)
Base.exp2(t::AbstractTPS) = (s = scalar(t); exp2(s)*exp((t - s)*log(2)))
Base.exp10(t::AbstractTPS) = (s = scalar(t); exp10(s)*exp((t - s)*log(10)))
Base.expm1(t::AbstractTPS) = (s = scalar(t); expm1(s) + exp(s)*(exp(t - s) - 1))
Base.log2(t::AbstractTPS) = (s = scalar(t); log2(s) + log(1 + (t - s)/s)/log(2))
Base.log1p(t::AbstractTPS) = (s = scalar(t); log1p(s) + log(1 + (t - s)/(1 + s)))
function Base.cbrt(t::AbstractRealTPS)
  s = scalar(t)
  s == 0 && throw(DomainError(t, "cbrt of a TPS with zero scalar part"))
  return cbrt(s)*(1 + (t - s)/s)^(1/3)
end
Base.sinpi(t::AbstractTPS) = (s = scalar(t); u = pi*(t - s); sinpi(s)*cos(u) + cospi(s)*sin(u))
Base.cospi(t::AbstractTPS) = (s = scalar(t); u = pi*(t - s); cospi(s)*cos(u) - sinpi(s)*sin(u))
