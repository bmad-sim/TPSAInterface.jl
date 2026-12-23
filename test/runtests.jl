using TPSAInterface: TPSAInterface as TI, @FastTPSA, @FastTPSA!
using GTPSA
using Test
using InteractiveUtils: code_llvm

coefs(t) = [TI.geti(t, i) for i in 0:TI.nmonos(t)-1]
same(a, b) = isequal(coefs(a), coefs(b))
same(a::AbstractArray, b::AbstractArray) = all(same.(a, b))

# TPS with random coefficients, and some zeros (a fraction 1 - p)
function rnd(N, init, p=0.8)
  t = TI.init_tps(N, init)
  for i in 0:TI.nmonos(init)-1
    rand() < p && TI.seti!(t, randn(N), i)
  end
  return t
end

# All monomials, sorted by order as the coefficients
function monomials(init)
  t = TI.init_tps(Float64, init)
  for i in 0:TI.nmonos(init)-1
    TI.seti!(t, i+1, i)
  end
  m = Vector{Int}[]
  TI.foreach_term((mono, v)->(@assert v == length(m)+1; push!(m, mono)), t)
  return m
end

# The generic method of a function that the extension also defines
generic(f, args...) = invoke(f, Tuple{map(_->Any, args)...}, args...)

ds = (Descriptor(3, 4), Descriptor(2, 1), Descriptor(2, 3; np=2, po=2), Descriptor(3, 3; np=1, no=[3,1,2,1]),
      Descriptor(2, 2; np=2, po=2, ko=2, to=3))

f(x) = f(TI.is_tps(x), x)
f(::TI.IsTPS, x) = "TPS"
f(::TI.IsNotTPS, x) = 1

@testset "Types" begin
  @test TI.is_tps(TPS64(ds[1])) == TI.is_tps(ComplexTPS64{ds[1]}) == TI.is_tps(TPS64) == TI.IsTPS()
  @test all(x->TI.is_tps(x) == TI.IsNotTPS(), (1.0, Float64, "a", Number, Any))
  @test TI.numtype(1f0) == Float32 && TI.numtype(ComplexTPS64) == ComplexF64
  @test TI.scalar(2.0) == 2 && TI.norm_tps(3+4im) == 5
  # The method is chosen by the type
  @test Base.return_types(f, (Float64,)) == [Int] && Base.return_types(f, (TPS64{GTPSA.Dynamic},)) == [String]
  @test Base.return_types(f, (Type{Float64},)) == [Int] && Base.return_types(f, (Type{TPS64{ds[1]}},)) == [String]
end

# A TPS type of a package that forgot methods of the interface
struct NoMethodsTPS <: Number end
TI.is_tps(::Type{NoMethodsTPS}) = TI.IsTPS()

@testset "TPSA definitions" begin
  for f in (TI.scalar, TI.norm_tps, TI.numtype)
    @test_throws ErrorException f(NoMethodsTPS())
  end
  @test TI.numtype(Float32) == Float32 && TI.scalar(2im) == 2im && TI.norm_tps(-2.0) == 2
  # orders that cannot be in a TPSA
  @test !TI.isvalidm(ds[1], [-1]) && !TI.isvalidm(ds[1], [256]) && !TI.isvalidm(ds[1], (0, 1000))
  for d in ds, init in (d, Val(d))
    @test TI.ndiffs(init) == GTPSA.numnn(d) && TI.nmonos(init) == numcoefs(TPS64(d))
    ms = monomials(init)
    @test TI.totalord(init) == maximum(sum, ms)
    @test allunique(ms) && length(ms) == TI.nmonos(init)
    for m in Iterators.product(ntuple(_->0:TI.totalord(d)+1, TI.ndiffs(d))...)
      @test TI.isvalidm(init, m) == (collect(m) in ms)
    end
    @test !TI.isvalidm(init, zeros(Int, TI.ndiffs(d)+1))
    for N in (Float64, ComplexF64)
      t = @inferred TI.init_tps(N, init)
      @test all(iszero, coefs(t)) && TI.numtype(t) == TI.numtype(typeof(t)) == N
      @test (@inferred TI.init_tps_type(N, init)) == typeof(t) && isconcretetype(typeof(t))
      @test TI.getinit(t) === init && typeof(@inferred TI.init_tps(N, TI.getinit(t))) == typeof(t)
      @test TI.ndiffs(t) == TI.ndiffs(init) && TI.totalord(t) == TI.totalord(init) && TI.nmonos(t) == TI.nmonos(init)
      @test TI.isvalidm(t, [1]) && !TI.isvalidm(t, [TI.totalord(t)+1])
      @test TI.getm(TI.mono(N, init, 2), (0,1)) == 1 && same(TI.mono(N, init, 2), TI.mono(N, init, [0,1]))
    end
    @test TI.mono(init, 1) isa TI.init_tps_type(Float64, init)
  end
  @test TI.getinit(TPS64(ds[1])) != TI.getinit(TPS64(ds[2])) && TI.getinit(TPS64(ds[1])) != TI.getinit(TPS64{ds[1]}())
end

@testset "Coefficients" begin
  for d in ds, init in (d, Val(d)), N in (Float64, ComplexF64)
    t = rnd(N, init); nn = TI.ndiffs(t)
    ms = monomials(init)
    @test [TI.getm(t, m) for m in ms] == [TI.getm(t, UInt8.(m)) for m in ms] == [TI.getm(t, Tuple(m)) for m in ms] == coefs(t)
    r = zero(t)
    n = 0
    TI.foreach_term((m, v)->(TI.setm!(r, v, m); n += 1; m .= 0x7), t)  # (the monomial may be changed)
    @test same(r, t) && n == count(!=(0), coefs(t))
    @test TI.cycle!(t, TI.nmonos(t)-1) < 0 && TI.scalar(t) == TI.geti(t, 0)
    @test TI.norm_tps(t) ≈ sum(abs, coefs(t))
    @test TI.gradient(t) == TI.gradient!(zeros(N, 1, nn), t)[:] == coefs(t)[2:nn+1]
    @test TI.gradient!(zeros(N, 2), t) == coefs(t)[2:3]
    m = [t, rnd(N, init)]
    @test TI.jacobian(m) == vcat(transpose(TI.gradient(m[1])), transpose(TI.gradient(m[2])))
    @test TI.jacobian!(zeros(N, 2, 2), m) == TI.jacobian(m)[:,1:2]
    @test TI.clear!(r) === r && all(iszero, coefs(r))
    for m in (ms[end], ms[end] .+ 1, [1], zeros(Int, nn+1)), mono in (m, UInt8.(m)), f! in (TI.trysetm!, (a...)->generic(TI.trysetm!, a...))
      TI.clear!(r)
      @test f!(r, 2, mono) == (m in (ms[end], [1])) && TI.norm_tps(r) == (m in (ms[end], [1]) ? 2 : 0)
    end
    # copies: numbers, other number types and other TPSAs
    @test same(TI.copy_tps!(rnd(N, init), 3), 0*t + 3)
    @test coefs(TI.copy_tps!(rnd(ComplexF64, init), t)) == coefs(t)
    for d2 in ds
      t2 = TI.copy_tps!(rnd(N, d2), t)
      @test all(zip(monomials(d2), coefs(t2))) do (m, v)
        v == (all(==(0), m[nn+1:end]) && TI.isvalidm(t, m[1:min(nn, end)]) ? TI.getm(t, m[1:min(nn, end)]) : 0)
      end
    end
  end
end

@testset "Slices, multiplication and division by a differential" begin
  for d in ds, init in (d, Val(d)), N in (Float64, ComplexF64)
    t = rnd(N, init); nn = TI.ndiffs(t); ms = monomials(init)
    function reference(o, rest, par)
      r = zero(t)
      for (m, v) in zip(ms, coefs(t))
        all(i->i <= length(o) ? o[i] isa Colon || m[i] == o[i] : rest || m[i] == 0, 1:nn) || continue
        TI.setm!(r, v, [par && i <= length(o) && !(o[i] isa Colon) ? 0 : m[i] for i in 1:nn])
      end
      return r
    end
    for o in ((1,), (0,1), (0,1,:), (:,), (:,1), (1,:), ntuple(i->i == 2 ? 1 : 0, nn), (1,0,:)[1:min(3,nn)], (9,9))
      for orders in (o, collect(Any, o), [o...])
        ref = reference(o, last(o) isa Colon, false); out = rnd(N, init)
        @test TI.slice!(out, t, orders) === out && same(out, ref)
        @test same(TI.slice(t, orders), ref) && same(generic(TI.slice!, rnd(N, init), t, orders), ref)
        ref = reference(o, true, true); out = rnd(N, init)
        @test TI.par!(out, t, orders) === out && same(out, ref)
        @test same(TI.par(t, orders), ref) && same(generic(TI.par!, rnd(N, init), t, orders), ref)
      end
    end
    for i in 1:nn, n in 0:TI.totalord(t)+1
      ref = zero(t); refd = zero(t)
      for (m, v) in zip(ms, coefs(t))
        mi = copy(m); mi[i] += n
        TI.isvalidm(t, mi) && TI.setm!(ref, v, mi)
        mi[i] -= 2n
        mi[i] >= 0 && TI.setm!(refd, v, mi)
      end
      @test same(TI.muldiff(t, i, n), ref) && same(TI.muldiff!(rnd(N, init), t, i, n), ref)
      @test same(TI.divdiff(t, i, n), refd) && same(TI.divdiff!(rnd(N, init), t, i, n), refd)
      # as the multiplication of TPSs
      TI.isvalidm(t, [n*(j == i) for j in 1:nn]) && @test TI.norm_tps(TI.muldiff(t, i, n) - t*TI.mono(N, init, i)^n) < 1e-12
    end
    for i in 1:nn, n in 0:TI.totalord(t)+1
      ref = zero(t)
      for (m, v) in zip(ms, coefs(t))
        mi = copy(m); mi[i] += n
        TI.isvalidm(t, mi) && TI.setm!(ref, v, m)
      end
      @test same(TI.cutdiff(t, i, n), ref) && same(TI.cutdiff!(rnd(N, init), t, i, n), ref)
      n == 1 && @test same(TI.cutdiff(t, i), ref)
      # the terms that a quotient or derivative lacks are 0
      @test same(TI.cutdiff(TI.divdiff(t, i, n), i, n), TI.divdiff(t, i, n))
      n == 1 && @test same(TI.cutdiff(TI.deriv(t, i), i), TI.deriv(t, i))
      TI.nmonos(t) == binomial(nn + TI.totalord(t), nn) && n == 1 &&
        @test same(TI.cutdiff(t, i), TI.cutord(t, TI.totalord(t)))
    end
    # a constant has no factor x₁: the quotient is 0
    @test all(iszero, coefs(TI.divdiff(0*t + 2, 1))) && same(TI.divdiff(0*t + 2, 1, 0), 0*t + 2)
    for f! in ((o, x)->TI.slice!(o, x, (1,)), (o, x)->TI.muldiff!(o, x, 1), (o, x)->TI.divdiff!(o, x, 1), (o, x)->TI.cutdiff!(o, x, 1), (o, x)->TI.cutdiff!(o, t+0, 1, -1),
               (o, x)->TI.muldiff!(o, t+0, 1, -1), (o, x)->TI.divdiff!(o, t+0, 1, -1), 
               (o, x)->generic(TI.slice!, o, x, (1,)), (o, x)->generic(TI.par!, o, t+0, zeros(Int, nn+1)))
      @test_throws ErrorException f!(t, t)
    end
    for o in -2:TI.totalord(t)+1
      o >= 0 && @test coefs(TI.getord(t, o)) == [sum(m) == o ? v : 0 for (m, v) in zip(ms, coefs(t))]
      @test coefs(TI.cutord(t, o)) == [(o > 0 ? sum(m) < o : sum(m) > -o) ? v : 0 for (m, v) in zip(ms, coefs(t))]
    end
  end
end

@testset "Operations, and the output being an input" begin
  for d in ds, init in (d, Val(d)), N in (Float64, ComplexF64)
    a = rnd(N, init); b = rnd(N, init); TI.seti!(a, 1.3, 0); TI.seti!(b, 0.7, 0)
    for (f!, op) in ((TI.add!, +), (TI.sub!, -), (TI.mul!, *), (TI.div!, /), (TI.pow!, ^)), (x, y) in ((a, b), (a, 2.5), (2.5, b), (a, a))
      out = rnd(N, init)
      @test f!(out, x, y) === out && TI.norm_tps(out - op(x, y)) < 1e-11*(1 + TI.norm_tps(out))
      if x === a
        c = copy(a); @test same(f!(c, c, y === a ? c : y), out)
      end
      y === b && (c = copy(b); @test same(f!(c, x, c), out))
    end
    @test same(TI.deriv(a, 2), deriv(a, 2)) && (c = copy(a); same(TI.deriv!(c, c, 2), deriv(a, 2)))
    for (f!, f) in ((TI.real!, real), (TI.imag!, imag))
      out = rnd(Float64, init)
      @test f!(out, a) === out && coefs(out) == f.(coefs(a)) && coefs(generic(f!, rnd(Float64, init), a)) == f.(coefs(a))
    end
    @test same(TI.sincu(a), GTPSA.sincu(a)) && same(TI.sinhcu(a), GTPSA.sinhcu(a)) && same(TI.asincu(b), GTPSA.asincu(b))
    @test all(same.(TI.sincosq(a), sincosq(a)))
  end
end

@testset "Maps" begin
  # (the last two variables are parameters for GTPSA in the second one)
  for d in (Descriptor(4, 3), Descriptor(2, 3; np=2, po=3, ko=3, to=3)), init in (d, Val(d)), N in (Float64, ComplexF64)
    x = [TI.mono(N, init, i) for i in 1:4]
    m1 = [x[1] + 0.3x[2] + x[3]*x[1] + x[2]^2, x[2] - 0.2x[1] + 0.1x[4] + x[1]*x[4], x[3], x[4]]
    m2 = [x[1] - x[2]^2 + x[3], x[2] + x[1]*x[2] + 0.1x[1], x[3], x[4]]
    isid(m) = all(TI.norm_tps(m[i] - x[i]) < 1e-12 for i in 1:4)
    cps(m) = copy.(m)
    ref = TI.compose!(zero(m1), m2, m1)
    @test all(TI.norm_tps.(ref .- [m1[1] - m1[2]^2 + x[3], m1[2] + m1[1]*m1[2] + 0.1m1[1], x[3], x[4]]) .< 1e-12)
    @test same(TI.compose!(zero(m1[1]), m2[2], m1), ref[2])
    c = cps(m1); @test same(TI.compose!(c, m2, c), ref)
    c = cps(m2); @test same(TI.compose!(c, c, m1), ref)
    mi = TI.inv!(zero(m1), m1)
    @test isid(TI.compose!(zero(m1), m1, mi)) && isid(TI.compose!(zero(m1), mi, m1))
    c = cps(m1); @test same(TI.inv!(c, c), mi)
    # x₁ and y₂ as functions of y₁ and x₂: with y = m1(x) both sides agree
    pm = TI.pminv!(zero(m1), m1, (1,))
    lhs = TI.compose!(zero(m1), pm, [m1[1], x[2], x[3], x[4]])
    @test TI.norm_tps(lhs[1] - x[1]) + TI.norm_tps(lhs[2] - m1[2]) < 1e-12
    c = cps(m1); @test same(TI.pminv!(c, c, [1])[1:2], pm[1:2])
    # A singular linear part, or block of the partial inverse, is an error
    sing = [x[1] + x[2] + x[1]^2, 2x[1] + 2x[2], x[3], x[4]]
    @test_throws Exception TI.inv!(zero(sing), sing)
    @test_throws Exception TI.pminv!(zero(sing), sing, (1, 2))
    lhs = TI.compose!(zero(sing), TI.pminv!(zero(sing), sing, (1,)), [sing[1], x[2], x[3], x[4]])
    @test TI.norm_tps(lhs[1] - x[1]) + TI.norm_tps(lhs[2] - sing[2]) < 1e-12
    ref = sum(m1[i]*deriv(m2[2], i) for i in 1:2)
    g = TI.fgrad!(zero(x[1]), m1[1:2], m2[2]); @test TI.norm_tps(g - ref) < 1e-12
    c = copy(m2[2]); @test same(TI.fgrad!(c, m1[1:2], c), g)
    F, H = m1[1:2], m2[1:2]
    G = TI.liebra!(zero(F), F, H)
    lb = [TI.fgrad!(zero(x[1]), F, H[i]) - TI.fgrad!(zero(x[1]), H, F[i]) for i in 1:2]
    @test all(TI.norm_tps.(G .- lb) .< 1e-12) && sum(TI.norm_tps.(lb)) > 1  # (the sign)
    c = cps(F); @test same(TI.liebra!(c, c, H), G)
    c = cps(H); @test same(TI.liebra!(c, F, c), G)
  end
end

# The TPSA of d is part of a full TPSA of a higher total order (`big`). With terms that the TPSA of 
# d does not have, the results in the TPSA of d must be those of `big` where the documentation says 
# they are right
@testset "Exactness for other truncations than the total order" begin
  project(b, init) = (t = TI.init_tps(Float64, init); TI.foreach_term((m, v)->TI.trysetm!(t, v, m), b); t)
  err(a, b) = maximum(abs, coefs(a - b))
  x(i, nn) = [Int(j == i) for j in 1:nn]
  # (d, differentials whose cut differs from cutord, compositions: (i, monomial added to xᵢ, exact))
  cases = (
    # all monomials up to the total order
    (Descriptor(4, 3), Int[], ((1, [1,0,1], true), (1, [0,0,1], true), (1, [0], false))),
    # x₁, x₂ to order 2 in total order 3, without cross terms of x₃ and x₄ (ko = 1)
    (Descriptor(2, 2; np=2, po=3, to=3), [1, 3], ((1, [1,0,1], true), (1, [0,0,1], false), 
      (1, [0], false), (3, [0,0,2], true), (3, [0,0,0,1], false))),
    # cross terms of x₃, x₄, x₅ to order 2, pure powers to 3 (ko = 2)
    (Descriptor(2, 2; np=3, po=3, ko=2, to=4), [1, 3], ((1, [1,0,1], true), (3, [0,0,1,1], true), 
      (3, [0,0,0,1], false))),
    # individual orders
    (Descriptor(3, 3; np=1, no=[3,1,2,1]), [2], ((2, [0,1,1], true), (2, [0,0,1], false), 
      (2, [0], false))))
  for (d, ctrl, comps) in cases
    nn = TI.ndiffs(d); to = TI.totalord(d)
    big = Descriptor(nn, to + 2)
    tb = rnd(Float64, big, 1)  # with all terms that the TPSA of d does not have
    t = project(tb, d)
    for i in 1:nn, n in 1:2
      # a function of a quotient or derivative
      fs = n == 1 ? ((exp(TI.divdiff(t, i, n)), exp(TI.divdiff(tb, i, n))), 
                     (exp(TI.deriv(t, i)), exp(TI.deriv(tb, i)))) :
                    ((exp(TI.divdiff(t, i, n)), exp(TI.divdiff(tb, i, n))),)
      for (f, fb) in fs
        @test err(TI.cutdiff(f, i, n), TI.cutdiff(project(fb, d), i, n)) < 1e-12
        # control: cutting by the total order is right only with all monomials up to it
        e = err(TI.cutord(f, to + 1 - n), TI.cutord(project(fb, d), to + 1 - n))
        isempty(ctrl) ? (@test e < 1e-12) : (i in ctrl && @test e > 1e-3)
      end
    end
    m2b = [rnd(Float64, big) for _ in 1:nn]
    m2 = [project(y, d) for y in m2b]
    for (p, a, exact) in comps
      m1b = [TI.mono(big, j) for j in 1:nn]
      TI.add!(m1b[p], m1b[p], TI.mono(big, a))
      m1 = [project(y, d) for y in m1b]
      mb = [zero(y) for y in m2b]; m = [zero(y) for y in m2]
      TI.compose!(mb, m2b, m1b); TI.compose!(m, m2, m1)
      e = maximum(err.(m, project.(mb, Ref(d))))
      exact ? (@test e < 1e-12) : (@test e > 1e-3)
      # the inverse of the map, made nonlinear in x_p (GTPSA inverts maps that are linear in the 
      # parameters only)
      if exact && p <= GTPSA.numvars(d)
        TI.add!(m1b[p], m1b[p], TI.mono(big, 2*x(p, nn)))
        m1 = [project(y, d) for y in m1b]
        TI.inv!(mb, m1b); TI.inv!(m, m1)
        @test maximum(err.(m, project.(mb, Ref(d)))) < 1e-12
      end
    end
  end
end

# --- @FastTPSA ---
# The same expressions with and without the macro
fa(x, y) = 1 + x*y*x - 2*x/(1.5 + y) + sqrt(2 + x^2) + atan(x, 2 + y) - exp(-x)*sin(y)^3 + x*y*x*y
fm(x, y) = @FastTPSA 1 + x*y*x - 2*x/(1.5 + y) + sqrt(2 + x^2) + atan(x, 2 + y) - exp(-x)*sin(y)^3 + x*y*x*y
ca(x, y) = (x + im*y)*conj(x - 2im*y)/(3 + x) + abs(x + 2im)*real(im*y) - angle(1 + im*x)
cm(x, y) = @FastTPSA (x + im*y)*conj(x - 2im*y)/(3 + x) + abs(x + 2im)*real(im*y) - angle(1 + im*x)
function ba(x, y)
  a = x*y + 1
  a += x^2
  b = zero(x)
  for i in 1:3
    b = b*y + i*a
    i == 2 && (b -= x)
  end
  c, e = a*b, (; n = a + b)
  g(z) = z*z + a
  return a, b, c, e.n, g(y), [x, y] .* 2
end
function bm(x, y)
  @FastTPSA begin
    a = x*y + 1
    a += x^2
    b = zero(x)
    for i in 1:3
      b = b*y + i*a
      i == 2 && (b -= x)
    end
    c, e = a*b, (; n = a + b)
    g(z) = z*z + a
    @inbounds h = [x, y][1]*a
  end
  return a, b, c, e.n, g(y), [x, y] .* 2
end
# @FastTPSA!: into the TPSs t and u
function im!(t, u, x, y)
  @FastTPSA! begin
    t = x*y + sin(x)
    t += x*t
    t = t*t
    u = x
    u /= 2 + y
  end
  return t, u
end
# A named tuple in @FastTPSA!: its fields are not assignments
function ntup!(t, x)
  ws = Any[]
  @FastTPSA! begin
    t = x*x
    push!(ws, (v = x*2,))
  end
  return t, ws[1]
end
# A function with the name of one of the macro, but its own
sinc(x::Number) = 2*x
fown(x) = @FastTPSA sinc(1 + x)*2
# Leaves are evaluated once, from left to right
const order = Int[]
leaf(i, x) = (push!(order, i); x)
fleaves(x, y) = @FastTPSA leaf(1, x)*leaf(2, y) + leaf(3, x)/(1 + leaf(4, y)^2)
# (specialized on f: else Julia 1.10 may compile it for any Function, and its call allocates 2 boxes)
allocs(f::F, args::Vararg{Any,N}) where {F,N} = (f(args...); @allocations f(args...))
# An exception in the TPS branch
fthrow(x) = @FastTPSA x*x + log(x - TI.scalar(x)) + 1
# A broadcast inside an expression is a leaf (@FastTPSA! still writes into lhs); a broadcasted
# assignment is as written
fbc!(out, a, v) = (@FastTPSA! out = a*sum(v .^ 2); out)
fbc2!(out, a, v) = (@FastTPSA! begin out += sin(a)*maximum(v .+ 1) end; out)
fbcdot!(w, v, a) = (@FastTPSA! w .= v .* a; w)
# The parts of lhs are evaluated once, as without the macro
const calls = Int[]
nxt() = (push!(calls, 1); length(calls))
fidx(v, a) = (@FastTPSA v[nxt()] += a; v)
fidx!(v, a) = (@FastTPSA! v[nxt()] += a; v)
fset!(v, a) = (@FastTPSA! v[nxt()] = 2*a; v)
fend!(v, a) = (@FastTPSA! v[end] += a; v)
fend2!(m, a) = (@FastTPSA! m[end, begin] *= a; m)
struct Box{T}; v::Vector{T}; end
fobj!(b, a) = (@FastTPSA! b.v[end-1] += a*a; b)

@testset "@FastTPSA" begin
  # Numbers: the expression as written, also in its machine code
  for (x, y) in ((0.3, 0.7), (0.3f0, 0.7f0), (BigFloat(0.3), BigFloat(0.7)))
    @test isequal(fm(x, y), fa(x, y)) && typeof(fm(x, y)) == typeof(fa(x, y))
    @test isequal(bm(x, y), ba(x, y))
    @test isequal(cm(x, y), ca(x, y))
  end
  @test isequal(bm(0.3 + 0.1im, 0.7 - 0.2im), ba(0.3 + 0.1im, 0.7 - 0.2im))
  t, u = im!(0.0, 0.0, 0.3, 0.7)
  t0 = 0.3*0.7 + sin(0.3); t0 += 0.3*t0; t0 = t0*t0
  @test isequal((t, u), (t0, 0.3/(2 + 0.7)))
  llvm(f, T) = replace(sprint(io -> code_llvm(io, f, (T, T); debuginfo=:none)), r"[@%]?\w*f[am]\w*" => "", 
                       r"\d+" => "")
  for T in (Float64, Float32)
    @test llvm(fm, T) == llvm(fa, T)
  end
  # (control: a different grouping changes the machine code)
  fr(x, y) = 1 + x*(y*x) - 2*x/(1.5 + y) + sqrt(2 + x^2) + atan(x, 2 + y) - exp(-x)*sin(y)^3 + x*y*x*y
  @test llvm(fr, Float64) != llvm(fa, Float64)

  # TPSs: the same results as without the macro, a new TPS and no temporaries left
  for d in ds
    x, y = rnd(Float64, d) + 0.5, rnd(Float64, d) + 0.3
    @test same(fm(x, y), fa(x, y)) && GTPSA.checktemps(d)
    @test same(cm(x, y), ca(x, y)) && GTPSA.checktemps(d)
    @test all(same.(bm(x, y)[1:5], ba(x, y)[1:5])) && GTPSA.checktemps(d)
    @test same(fown(x), sinc(1 + x)*2) && GTPSA.checktemps(d)
    # @FastTPSA!: into the same TPSs, without allocations
    t, u = zero(x), zero(x)
    t1, u1 = im!(t, u, x, y)
    @test t1 === t && u1 === u
    t0 = x*y + sin(x); t0 += x*t0; t0 = t0*t0
    @test same(t, t0) && same(u, x/(2 + y)) && GTPSA.checktemps(d)
    t1, w = ntup!(t, x)
    @test t1 === t && same(t, x*x) && same(w.v, x*2)
    # (returning the tuple of TPSs allocates on Julia 1.10, also without the macro)
    @test allocs((t, u, x, y) -> (im!(t, u, x, y); nothing), t, u, x, y) == 0
    @test allocs(fm, x, y) == allocs(zero, x) # (only the result)
    # The temporaries are given back after an exception
    @test_throws GTPSA.GTPSAError fthrow(x)
    @test GTPSA.checktemps(d)
    # (control: without @FastTPSA they are not)
    @test_throws GTPSA.GTPSAError TI.fast(+, TI.fast(*, x, x), TI.fast(log, x - TI.scalar(x)))
    @test !GTPSA.checktemps(d)
    GTPSA.cleartemps!(d)
  end
  # Static Descriptors
  d = Descriptor(2, 3)
  x, y = vars(Val(d))
  @test same(fm(x, y), fa(x, y)) && typeof(fm(x, y)) == typeof(fa(x, y))
  # Leaves
  x, y = vars(d)
  empty!(order); fleaves(x, y)
  @test order == [1, 2, 3, 4]
  empty!(order); fleaves(1.0, 2.0)
  @test order == [1, 2, 3, 4]
  # Broadcasts and the left hand sides
  v = [1.0, 2.0]
  out = zero(x)
  @test fbc!(out, x, v) === out && same(out, 5*x) && GTPSA.checktemps(d)
  out1 = 1 + y
  @test fbc2!(out1, x, v) === out1 && same(out1, 1 + y + sin(x)*3)
  @test fbc!(0.0, 2.0, v) == 10.0 && fbc2!(1.0, 2.0, v) == 1 + sin(2.0)*3
  w = [zero(x), zero(x)]
  @test fbcdot!(w, v, x) === w && same(w, [x, 2*x])
  eqv(a, b) = TI.is_tps(a) isa TI.IsTPS ? same(a, b) : isequal(a, b)
  for z in (x, 0.5)
    vs = [zero(z) + i for i in 1:3]
    t1 = vs[1]
    empty!(calls)
    @test fidx!(vs, z) === vs && length(calls) == 1 && eqv(vs[1], 1 + z) && vs[2] == 2
    z isa Number || @test vs[1] === t1
    empty!(calls)
    @test fidx(vs, z) === vs && length(calls) == 1 && eqv(vs[1], 1 + 2*z) && vs[2] == 2
    empty!(calls)
    @test fset!(vs, z) === vs && length(calls) == 1 && eqv(vs[1], 2*z)
    t2 = vs[3]
    @test fend!(vs, z) === vs && eqv(vs[3], 3 + z) && vs[2] == 2
    z isa Number || @test vs[3] === t2
    m = [zero(z) + i + 2j for i in 1:2, j in 1:2]
    @test fend2!(m, z) === m && eqv(m[2, 1], 4*z) && m[1, 1] == 3
    b = Box(vs)
    @test fobj!(b, z) === b && eqv(vs[2], 2 + z*z) && vs[1] == 2*z
  end
  @test GTPSA.checktemps(d)
end

# @FastTPSA in modules that import it in other ways, or define names the expansion could use
fimp(x) = x*x + sin(x)*x/3 - sqrt(1 + x)
module ImportAs
  import TPSAInterface as Matt
  f(x) = Matt.@FastTPSA x*x + sin(x)*x/3 - sqrt(1 + x)
  g(x) = Matt.@FastTPSA x*x + Matt.sincu(x) + Base.sin(x)*Base.:+(x, 1, x)
  bad(x) = Matt.@FastTPSA x*x + log(x - Matt.scalar(x)) + 1
end
module OnlyMacro
  using TPSAInterface: @FastTPSA
  f(x) = @FastTPSA x*x + sin(x)*x/3 - sqrt(1 + x)
end
module FromGTPSA
  using GTPSA: @FastTPSA, @FastGTPSA
  f(x) = @FastTPSA x*x + sin(x)*x/3 - sqrt(1 + x)
  f2(x) = @FastGTPSA x*x + sin(x)*x/3 - sqrt(1 + x)
end
module Captures
  import TPSAInterface as T
  fast(a...) = error("fast"); fast_value(a) = error("fast_value"); fast_result(a) = error("fast_result")
  is_tps(a) = error("is_tps"); any_tps(a...) = error("any_tps"); pick_tps(a...) = error("pick_tps")
  fast_tps_state(a) = error("fast_tps_state"); fast_restore!(a) = error("fast_restore!")
  fast_into!(a...) = error("fast_into!"); rethrow() = error("rethrow"); const IsTPS = Nothing
  f(x) = T.@FastTPSA x*x + sin(x)*x/3 - sqrt(1 + x)
  bad(x) = T.@FastTPSA x*x + log(x - T.scalar(x)) + 1
  inplace!(y, x) = (T.@FastTPSA! y = x*x + sin(x)*x/3 - sqrt(1 + x); y)
end
baremodule Bare
  using Base: sin, sqrt, log, +, -, *, /
  import TPSAInterface as T
  f(x) = T.@FastTPSA x*x + sin(x)*x/3 - sqrt(1 + x)
  bad(x) = T.@FastTPSA x*x + log(x - T.scalar(x)) + 1
end

# Long sums and products of other types: the operations of Base in the same order, without a call
# of its afoldl
struct Op; s::String; end # (the order of the operations)
Base.:*(a::Op, b::Op) = Op("($(a.s)*$(b.s))")
Base.:+(a::Op, b::Op) = Op("($(a.s)+$(b.s))")
l1(a, b, c, d, e) = a*b*c*d*e + b + c + d + e*a*b*c*d*e*a*b
l2(a, b, c, d, e) = @FastTPSA a*b*c*d*e + b + c + d + e*a*b*c*d*e*a*b
m1(A, B, C, D) = A*B*C + A*B*C*D
m2(A, B, C, D) = @FastTPSA A*B*C + A*B*C*D
# The largest number of operands of a call of + or * in an expression
noperands(ex) = 0
noperands(ex::Expr) = max(ex.head == :call && ex.args[1] in (:+, :*) ? length(ex.args) - 1 : 0,
                          maximum(noperands, ex.args; init=0))

@testset "@FastTPSA: long sums and products" begin
  @test l2(map(Op, ("a", "b", "c", "d", "e"))...) === l1(map(Op, ("a", "b", "c", "d", "e"))...)
  for T in (Float64, Float32)
    x = Tuple(randn(T, 5))
    @test l2(x...) === l1(x...)
  end
  @test noperands(@macroexpand @FastTPSA a*b*c*d*e*f*g*h) == 2
  @test noperands(@macroexpand @FastTPSA a + b + c + d + e) == 2
  # (3 and 4 as written: Julia chooses the order of the products of matrices)
  @test noperands(@macroexpand @FastTPSA a*b*c*d) == 4
  M = (randn(2, 9), randn(9, 2), randn(2, 9), randn(9, 9))
  @test m2(M...) == m1(M...)
end

@testset "@FastTPSA with any way of importing it" begin
  d = Descriptor(2, 3)
  x = rnd(Float64, d)
  TI.seti!(x, 0.5, 0) # (in the domain of sqrt(1 + x))
  for f in (ImportAs.f, OnlyMacro.f, FromGTPSA.f, FromGTPSA.f2, Captures.f, Bare.f)
    @test same(f(x), fimp(x)) && GTPSA.checktemps(d)
    @test f(0.3) === fimp(0.3) && f(0.3f0) === fimp(0.3f0)
  end
  # (each called directly: a call through the loop variable allocates on Julia 1.10)
  @test allocs(ImportAs.f, x) == allocs(OnlyMacro.f, x) == allocs(FromGTPSA.f, x) ==
    allocs(FromGTPSA.f2, x) == allocs(Captures.f, x) == allocs(Bare.f, x) == allocs(zero, x)
  # Qualified operations use the temporaries too
  @test same(ImportAs.g(x), x*x + sincu(x) + sin(x)*(x + 1 + x)) && GTPSA.checktemps(d)
  @test allocs(ImportAs.g, x) == allocs(zero, x)
  @test ImportAs.g(0.3) === 0.3*0.3 + TI.sincu(0.3) + sin(0.3)*(0.3 + 1 + 0.3)
  # The exception is rethrown and the temporaries are given back
  for b in (ImportAs.bad, Captures.bad, Bare.bad)
    @test_throws GTPSA.GTPSAError b(x)
    @test GTPSA.checktemps(d)
  end
  y = zero(x)
  @test Captures.inplace!(y, x) === y && same(y, fimp(x)) && GTPSA.checktemps(d)
end

@testset "exp2, exp10, expm1, log2, log1p, cbrt, sinpi, cospi of AbstractTPS" begin
  co(t) = [t[i] for i in 0:GTPSA.numcoefs(t)-1]
  err(a, b) = maximum(abs, co(a) .- co(b))/max(1, maximum(abs, co(b)))
  d = Descriptor(2, 5)
  x = vars(d)
  for c in (1.0, 1.0 + 0.3im), s in (0.3, 2.5)
    t = s + c*(x[1] + 0.5x[2] - 0.2x[1]*x[2])
    for (f, g) in ((exp2, t -> 2^t), (exp10, t -> 10^t), (expm1, t -> exp(t) - 1), 
                   (log2, t -> log(t)/log(2)), (log1p, t -> log(1 + t)), (sinpi, t -> sin(pi*t)), 
                   (cospi, t -> cos(pi*t)))
      @test f(t)[0] == f(t[0]) && err(f(t), g(t)) < 1e-13
    end
    c == 1 && @test cbrt(t)[0] == cbrt(s) && err(cbrt(t)^3, t) < 1e-13 && err(cbrt(-t)^3, -t) < 1e-13
  end
  # The scalar part as Base's where the plain forms lose it
  t = 1e-10 + x[1]
  @test log1p(t)[0] == log1p(1e-10) && expm1(t)[0] == expm1(1e-10) && log(1 + t)[0] != log1p(1e-10)
  @test log1p(t)[1] ≈ 1/(1 + 1e-10) && expm1(t)[1] ≈ exp(1e-10)
  @test sinpi(1 + x[1])[0] == 0 && sin(pi*(1 + x[1]))[0] != 0 && cospi(0.5 + x[1])[0] == 0
  @test_throws DomainError cbrt(x[1])
end

# A TPS type without the supertypes, only with the trait
struct TraitTPS <: Number
  t::TPS64{GTPSA.Dynamic}
end
TI.is_tps(::Type{TraitTPS}) = TI.IsTPS()
TI.numtype(::Type{TraitTPS}) = Float64
TI.seti!(t::TraitTPS, v, i::Integer) = TI.seti!(t.t, v, i)
Base.zero(t::TraitTPS) = TraitTPS(zero(t.t))

@testset "like: a number next to TPSs" begin
  d1 = Descriptor(3, 2)
  x = vars(d1)[1]
  z = complex(x)
  d2 = Descriptor(2, 1) # (the current one: a conversion by the type alone uses it)
  @test GTPSA.getdesc(TPS64(0.5)) == d2
  for (n, refs) in ((0.5, (x,)), (1, (0.2, x)), (0.5f0, (x, vars(d2)[1])), (true, ("a", nothing, x, 1)), (1//2, (x, z)))
    t = TI.like(n, refs...)
    @test t isa TPS64 && GTPSA.getdesc(t) == d1 && coefs(t) == [n; zeros(TI.nmonos(d1)-1)]
    @test isconcretetype(Base.promote_op(TI.like, typeof(n), map(typeof, refs)...))
  end
  for (n, ref) in ((0.5im, x), (0.5im, z), (0.5, z))
    t = TI.like(n, ref)
    @test t isa ComplexTPS64 && GTPSA.getdesc(t) == d1 && coefs(t) == [n; zeros(TI.nmonos(d1)-1)]
  end
  y = vars(Val(d1))[1] # (the Descriptor in the type)
  @test typeof(TI.like(0.5, y)) == typeof(y) && TI.like(0.5, y) == 0.5
  t = TI.like(0.5, TraitTPS(x))
  @test t isa TraitTPS && GTPSA.getdesc(t.t) == d1 && t.t == 0.5
  # Unchanged: without a TPS, a TPS (the object), and what is not a number
  @test TI.like(0.5) === 0.5 && TI.like(0.5, 1, 0.2f0, "a") === 0.5 && TI.like("a", x) == "a" && TI.like(nothing, x) === nothing
  v = vars(d2)[1]
  @test TI.like(v, x) === v && TI.like(x, 0.1) === x && TI.like([0.5], x) == [0.5]
  # Each its own TPS, and no cost for numbers
  @test TI.like(0.5, x) !== TI.like(0.5, x) && TI.like(0, x) !== x
  f(a, b) = TI.like(a, b, b, b, b, b, b)
  @test !occursin("call", sprint(io -> code_llvm(io, f, (Float64, Float64); debuginfo=:none)))
end

@testset "Base functions of AbstractTPS with numbers: NaN, complex numbers, tolerance" begin
  d = Descriptor(2, 3)
  x = vars(d)
  n = NaN + x[1]
  # A NaN scalar part is the result, as for Base's floating-point numbers
  for f in (min, max), y in (1.0, 1 + x[2])
    @test isnan(f(n, y)[0]) && isnan(f(y, n)[0])
  end
  @test all(t -> isnan(t[0]), minmax(n, 1.0)) && all(t -> isnan(t[0]), minmax(1.0, n))
  @test isnan(sign(n)[0]) && sign(0*x[1]) == 0 && sign(2 + x[1]) == 1 && sign(-2 + x[1]) == -1
  @test min(1 + x[1], 2.0) == 1 + x[1] && max(1 + x[1], 2.0) == 2 && minmax(2.0, 1 + x[1]) == (1 + x[1], 2)
  # A complex number with a real TPS, as Base for a real number
  t = 1 + 0*x[1]
  @test isapprox(t, 1 + 1e-20im) && isapprox(1 + 1e-20im, t) && !isapprox(t, 1 + 1e-3im)
  @test isapprox(1.0, 1 + 1e-20im) && !isapprox(1.0, 1 + 1e-3im)
  # The default relative tolerance is that of the coefficients
  @test Base.rtoldefault(typeof(t)) == Base.rtoldefault(t) == Base.rtoldefault(Float64)
  @test Base.rtoldefault(typeof(complex(t))) == Base.rtoldefault(Float64)
  @test isapprox(t + 1e-12, 1.0) && isapprox(t + 1e-12, t) && !isapprox(t + 1e-6, 1.0)
  @test isapprox(1.0 + 1e-12, 1.0) && !isapprox(1.0 + 1e-6, 1.0)
end

@testset "sincu, sinhcu, asincu: numbers, and the generic method for TPSs" begin
  # Numbers against BigFloat, within 2 eps
  ref(g, x) = iszero(x) ? one(x) : g(x)/x
  xs = (0.0, 1e-8, -0.05, 0.0999, 0.1, 0.3, -1.0, 2.5, 10.0)
  for (f, g, xs) in ((TI.sincu, sin, xs), (TI.sinhcu, sinh, xs),
                     (TI.asincu, asin, (0.0, 1e-8, -0.03, 0.0499, 0.05, 0.3, -0.7, 0.99)))
    for T in (Float64, Float32), x in xs
      r = ref(g, big(T(x)))
      @test f(T(x)) isa T && abs(f(T(x)) - r) <= 2*eps(T)*abs(r)
    end
    for z in (0.03 + 0.02im, 0.6 - 0.3im)
      @test f(z) isa ComplexF64 && abs(f(z) - g(z)/z) <= 4*eps()*abs(f(z))
    end
  end
  # The generic method for TPSs against GTPSA's, real and complex, with scalar parts on both sides
  # of the thresholds
  d = Descriptor(2, 6)
  x = vars(d)
  rel(a, b) = maximum(abs, coefs(a) .- coefs(b))/maximum(abs, coefs(b))
  s1 = (0.0, 1e-8, 0.3, -0.99, 1.0, 2.5)
  for (f, ss) in ((TI.sincu, s1), (TI.sinhcu, s1), (TI.asincu, (0.0, 1e-8, 0.3, -0.49, 0.5, 0.8)))
    for s in ss, c in (1.0, 1.0 + 0.5im)
      t = s + c*(x[1] + 0.5*x[2] - 0.2*x[1]*x[2])
      @test rel(invoke(f, Tuple{TI.AbstractTPS}, t), f(t)) < 1e-13
    end
  end
  # (control: the quotient where the series is summed loses the higher orders)
  t = 1e-8 + x[1]
  @test rel(sin(t)/t, TI.sincu(t)) > 1e-3
end
