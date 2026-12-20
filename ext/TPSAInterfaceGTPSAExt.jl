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
TI.totalord(d::Descriptor) = Int(unsafe_load(d.desc).mo)
function TI.maxord(d::Descriptor, i::Integer)
  1 <= i <= TI.ndiffs(d) || error("Invalid variable $i")
  return Int(unsafe_load(unsafe_load(d.desc).no, i))
end
TI.nmonos(d::Descriptor) = Int(unsafe_load(d.desc).nc)
function TI.isvalidm(d::Descriptor, mono)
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
function TI.pinv!(m::TPSs, m1::TPSs, vars)
  nn = length(m1)
  nn == GTPSA.numnn(first(m1)) || error("Length of `m1` must be equal to the number of variables")
  GTPSA.pminv!(nn, m1, GTPSA.numvars(first(m1)), m, Cint[i in vars for i in 1:nn])
  return m
end
TI.fgrad!(g::TPS, F::TPSs, h::TPS) = GTPSA.fgrad!(g, F, h)
TI.liebra!(G::TPSs, F::TPSs, H::TPSs) = (GTPSA.liebra!(length(G), F, H, G); return G)

end
