module TPSAInterfaceGTPSAExt
import TPSAInterface as TI
using GTPSA: GTPSA, Descriptor, TPS, TPS64, ComplexTPS64

TI.is_tps(::Type{<:TPS}) = TI.IsTPS()
TI.numtype(::Type{T}) where {T<:TPS} = GTPSA.numtype(T)

# The init is the Descriptor, or Val(Descriptor) for static Descriptor resolution
TI.getinit(t::TPS{GTPSA.Dynamic}) = GTPSA.getdesc(t)
TI.getinit(::TPS{D}) where {D} = Val(D)

for (N, T) in ((:Float64, :TPS64), (:ComplexF64, :ComplexTPS64))
@eval begin
TI.init_tps(::Type{$N}, d::Descriptor) = $T{GTPSA.Dynamic}(d)
TI.init_tps_type(::Type{$N}, ::Descriptor) = $T{GTPSA.Dynamic}
TI.init_static_tps(::Type{Descriptor}, ::Type{$N}, ::Val{D}) where {D} = $T{D}()
TI.init_static_tps_type(::Type{Descriptor}, ::Type{$N}, ::Val{D}) where {D} = $T{D}
end
end

TI.ndiffs(d::Descriptor) = Int(GTPSA.numnn(d))
TI.totalord(d::Descriptor) = GTPSA.totalord(d)
TI.nmonos(d::Descriptor) = Int(unsafe_load(d.desc).nc)
function TI.isvalidm(d::Descriptor, mono)
  mono isa Vector{UInt8} || all(o -> 0 <= o <= typemax(UInt8), mono) || return false
  m = mono isa Vector{UInt8} ? mono : UInt8[o for o in mono]
  return length(m) <= TI.ndiffs(d) && GTPSA.mad_desc_isvalidm(d.desc, Cint(length(m)), m)
end

TI.scalar(t::TPS) = GTPSA.scalar(t)
TI.geti(t::TPS, i::Integer) = t[i]
TI.seti!(t::TPS, v, i::Integer) = (t[i] = v; return v)
TI.getm(t::TPS, mono) = t[mono]
TI.setm!(t::TPS, v, mono) = (t[mono] = v; return v)
function TI.trysetm!(t::TPS, v, mono::Vector{UInt8})  # (one lookup instead of two)
  i = length(mono) <= GTPSA.numnn(t) ?
    GTPSA.mad_desc_idxm(GTPSA.getdesc(t).desc, Cint(length(mono)), mono) : Cint(-1)
  i >= 0 && (t[i] = v)
  return i >= 0
end
TI.clear!(t::TPS) = (GTPSA.clear!(t); return t)
function TI.cycle!(t::TPS, i::Integer; mono=nothing, val=nothing)
  n = isnothing(mono) ? 0 : length(mono)
  return GTPSA.cycle!(t, i, n, isnothing(mono) ? C_NULL : mono, isnothing(val) ? C_NULL : val)
end
TI.copy_tps!(t::TPS, t1) = GTPSA.setTPS!(t, t1, change=true)
TI.gradient!(g::Vector, t::TPS) = (GTPSA.gradient!(g, t, unsafe_inbounds=true); return g)
TI.norm_tps(t::TPS) = GTPSA.normTPS(t)

TI.slice!(out::TPS, t::TPS, orders) = GTPSA.slice!(out, t, orders)
TI.par!(out::TPS, t::TPS, orders) = GTPSA.par!(out, t, orders)
TI.getord!(t::TPS, t1::TPS, ord) = GTPSA.getord!(t, t1, ord)
TI.cutord!(t::TPS, t1::TPS, ord) = GTPSA.cutord!(t, t1, ord)

TI.add!(t::TPS, a, b) = (GTPSA.add!(t, a, b); return t)
TI.sub!(t::TPS, a, b) = (GTPSA.sub!(t, a, b); return t)
TI.mul!(t::TPS, a, b) = (GTPSA.mul!(t, a, b); return t)
TI.div!(t::TPS, a, b) = (GTPSA.div!(t, a, b); return t)
TI.pow!(t::TPS, a, b) = (GTPSA.pow!(t, a, b); return t)
TI.real!(t::TPS, t1) = (GTPSA.real!(t, t1); return t)
TI.imag!(t::TPS, t1) = (GTPSA.imag!(t, t1); return t)
TI.deriv!(t::TPS, t1::TPS, i) = GTPSA.deriv!(t, t1, i)

TI.sincu(t::TPS) = GTPSA.sincu(t)
TI.sinhcu(t::TPS) = GTPSA.sinhcu(t)
TI.asincu(t::TPS) = GTPSA.asincu(t)
TI.sincosq(t::TPS) = GTPSA.sincosq(t)

const TPSs = AbstractArray{<:TPS}
TI.compose!(m::Union{TPSs,TPS}, m2::Union{TPSs,TPS}, m1::Union{TPSs,TPS}) =
  GTPSA.compose!(m, m2, m1)
TI.inv!(m::TPSs, m1::TPSs) = GTPSA.inv!(m, m1)
function TI.pminv!(m::TPSs, m1::TPSs, vars)
  nn = length(m1)
  nn == GTPSA.numnn(first(m1)) ||
    error("Length of `m1` must be equal to the number of differentials")
  GTPSA.pminv!(nn, m1, GTPSA.numvars(first(m1)), m, Cint[i in vars for i in 1:nn])
  return m
end
TI.fgrad!(g::TPS, F::TPSs, h::TPS) = GTPSA.fgrad!(g, F, h)
TI.liebra!(G::TPSs, F::TPSs, H::TPSs) = (GTPSA.liebra!(length(G), F, H, G); return G)

# --- @FastTPSA: GTPSA's temporaries (GTPSA.TempTPS, a stack per task and Descriptor) ---
const Temp = GTPSA.TempTPS
const Fast = GTPSA.TPSType # (TPS or temporary)

TI.fast_value(t::Temp) = GTPSA.to_TPS(t)
TI.fast_result!(t::TPS, x) = GTPSA.to_TPS!(t, x, nothing)

# (bits only, so that it is not allocated; the exception is thrown in the same task)
TI.fast_tps_state(t::TPS) = temp_state(t.d)
@noinline temp_state(d) = (p = GTPSA.temp_pool(d); return (d, p.r.n, p.c.n))
@noinline function TI.fast_restore!(s::Tuple{Ptr{GTPSA.Desc},Int,Int})
  p = GTPSA.temp_pool(s[1])
  p.r.n = s[2]
  p.c.n = s[3]
  return
end

# Releases the temporary u that the temporary t (taken last) replaces: t takes its place in the 
# stack. (Releases a TPS or number: nothing to do)
release_under!(t, u) = nothing
function release_under!(t::Temp{T}, u::Temp{U}) where {T,U}
  if T == U
    s = T == Float64 ? t.p.r : t.p.c
    n = s.n # (t is the last)
    i = n - 1
    while s.t[i] != u.t
      i -= 1
    end
    s.t[i], s.t[n] = s.t[n], s.t[i]
    s.tps[i], s.tps[n] = s.tps[n], s.tps[i]
  end
  GTPSA.rel_temp!(u)
  return
end
release(x) = nothing
release(t::Temp) = GTPSA.rel_temp!(t)

for (f, g) in ((:+, :±), (:-, :∓), (:/, :⨱), (:^, :⤊))
@eval begin
TI.fast(::typeof($f), a::Fast, b::Fast) = GTPSA.$g(a, b)
TI.fast(::typeof($f), a::Fast, b) = GTPSA.$g(a, b)
TI.fast(::typeof($f), a, b::Fast) = GTPSA.$g(a, b)
end
end
TI.fast(::typeof(+), a::Fast) = GTPSA.:±(a)
TI.fast(::typeof(-), a::Fast) = GTPSA.:∓(a)

# A product of two TPSs into a fresh temporary: GTPSA's mul with the output also an input 
# allocates a copy
TI.fast(::typeof(*), a::Fast, b) = GTPSA.:⨰(a, b)
TI.fast(::typeof(*), a, b::Fast) = GTPSA.:⨰(a, b)
TI.fast(::typeof(*), a::TPS, b::TPS) = GTPSA.:⨰(a, b)
function TI.fast(::typeof(*), a::Fast, b::Fast)
  t = Temp{promote_type(GTPSA.numtype(a), GTPSA.numtype(b))}(a isa Temp ? a : b)
  GTPSA.mul!(t, a, b)
  release_under!(t, b)
  release_under!(t, a)
  return t
end

# Functions of one argument
for f in (:unit, :sqrt, :exp, :log, :sin, :cos, :tan, :cot, :sinh, :cosh, :tanh, :inv, :coth, 
          :asin, :acos, :atan, :acot, :asinh, :acosh, :atanh, :acoth, :erf, :erfc, :erfcx, :erfi,
          :sinc, :sincu, :sinhc, :sinhcu, :asinc, :asincu, :asinhc, :asinhcu, :csc, :csch, :acsc,
          :acsch, :sec, :sech, :asec, :asech, :conj, :log10, :real, :imag, :angle, :abs, :complex,
          :zero, :one)
  @eval TI.fast(::typeof(GTPSA.$f), a::Fast) = GTPSA.$(Symbol("__t_", f))(a)
end
TI.fast(::typeof(TI.sincu), a::Fast) = GTPSA.__t_sincu(a)
TI.fast(::typeof(TI.sinhcu), a::Fast) = GTPSA.__t_sinhcu(a)
TI.fast(::typeof(TI.asincu), a::Fast) = GTPSA.__t_asincu(a)
for f in (:atan, :complex)
@eval begin
TI.fast(::typeof($f), a::Fast, b::Fast) = GTPSA.$(Symbol("__t_", f))(a, b)
TI.fast(::typeof($f), a::Fast, b) = GTPSA.$(Symbol("__t_", f))(a, b)
TI.fast(::typeof($f), a, b::Fast) = GTPSA.$(Symbol("__t_", f))(a, b)
end
end

# The last operation into the result
for (f, g!) in ((:+, :add!), (:-, :sub!), (:/, :div!), (:^, :pow!), (:*, :mul!))
@eval begin
TI.fast_into!(t::TPS, ::typeof($f), a::Fast, b) = into!(GTPSA.$g!, t, a, b)
TI.fast_into!(t::TPS, ::typeof($f), a, b::Fast) = into!(GTPSA.$g!, t, a, b)
end
f == :* || @eval TI.fast_into!(t::TPS, ::typeof($f), a::Fast, b::Fast) = into!(GTPSA.$g!, t, a, b)
end
function into!(f!::F, t, a, b) where {F}
  f!(t, a, b)
  release(b)
  release(a)
  return t
end
# (the output also an input of a product: GTPSA's mul would allocate a copy)
function TI.fast_into!(t::TPS, ::typeof(*), a::Fast, b::Fast)
  (a === t || b === t) && return TI.fast_result!(t, TI.fast(*, a, b))
  return into!(GTPSA.mul!, t, a, b)
end

end
