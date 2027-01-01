```@meta
CurrentModule = TPSAInterface
```

# Implementing the interface for a TPSA package

A TPSA package makes its TPS types work with every package written on TPSAInterface (e.g.
NonlinearNormalForm, BeamTracking, SciBmad) by depending on TPSAInterface and defining the methods
below for its types. GTPSA.jl is the reference implementation: see its file
[`src/tpsainterface.jl`](https://github.com/bmad-sim/GTPSA.jl/blob/main/src/tpsainterface.jl).
Write the methods as `TPSAInterface.f(...) = ...` (e.g. after `import TPSAInterface as TI`).

## 1. The TPS types

Make the real TPS type a subtype of [`AbstractRealTPS`](@ref) (a `Real`) and the complex one a
subtype of [`AbstractComplexTPS`](@ref) (a `Number`):

```julia
struct MyTPS{...} <: TPSAInterface.AbstractRealTPS ... end
struct MyComplexTPS{...} <: TPSAInterface.AbstractComplexTPS ... end
TPSAInterface.numtype(::Type{<:MyTPS}) = Float64          # the number type of the coefficients
TPSAInterface.numtype(::Type{<:MyComplexTPS}) = ComplexF64
```

Then [`is_tps`](@ref) is `IsTPS()` for them, and the methods for `AbstractTPS` of some functions of
Base apply (see section 5). The supertypes are not required: a type without them defines
`TPSAInterface.is_tps(::Type{<:ItsTPS}) = IsTPS()` and, if it needs them, these functions of Base
itself. The coefficients may have any number type (e.g. `Float32`, a SIMD vector): `numtype`
gives it.

A TPS type is a `Number` with Base's arithmetic and elementary functions, which the users of the
interface call directly: `+`, `-`, `*`, `/`, `^` (with numbers and TPSs), `zero`, `one`, `sqrt`,
`exp`, `log`, `sin`, `cos`, `tan`, `sinh`, `cosh`, `asin`, `acos`, `atan` (also with two
arguments), `abs`, `inv`, `float` (the TPS itself; Base's methods for `Real` numbers call it),
`isfinite`, `isnan` and `isinf` (of the scalar part; `isapprox` uses them), and for complex TPSs
`real`, `imag`, `conj`, `angle`, `complex` (also of a real TPS). A real
TPS should compare as a Dual number of ForwardDiff (as GTPSA's): `==` and `isequal` compare all coefficients, `<` and
`isless` the coefficients in order (the scalar part first), and `hash` is that of the scalar part.

## 2. The definition of the TPSA (the "init")

An `init` is an object of the TPSA package that defines a TPSA: its differentials and the monomials
it keeps. `Val(init)` is the same TPSA known to the compiler (for TPS types that contain their
definition in a type parameter).

| Function | Returns |
| :-- | :-- |
| `getinit(t)` | the `init` of the TPS `t` (or `Val(init)` for a TPS type containing it) |
| `init_tps(::Type{N}, init)` | a new TPS equal to zero, with coefficients of number type `N` |
| `init_tps_type(::Type{N}, init)` | the type of `init_tps(N, init)` |
| `init_static_tps(::Type{I}, ::Type{N}, ::Val{init})`, `init_static_tps_type(...)` | the same for `Val(init)`, `I = typeof(init)` (only for TPS types containing the definition) |
| `ndiffs(init)` | the number of differentials |
| `totalord(init)` | the maximum total order of the monomials |
| `nmonos(init)` | the number of monomial coefficients |
| `isvalidm(init, mono)` | `true` if the TPSA has the monomial with orders `mono` (`false` for orders out of range) |

The monomials of a TPSA must include every divisor of each of them (e.g. all monomials up to a
total order, with lower orders for some differentials or groups of them): see the contract in the
docstring of [`TPSAInterface`](@ref). The interface does not know variables and parameters: all
`ndiffs` differentials are on the same footing.

## 3. Coefficients

The coefficients are numbered from 0 (the scalar part), sorted by order, so `1:ndiffs` are the
differentials. A monomial is the list of its orders (trailing zeros may be left out).

| Function | Does |
| :-- | :-- |
| `scalar(t)` | the scalar part |
| `geti(t, i)`, `seti!(t, v, i)` | get/set the `i`-th coefficient |
| `getm(t, mono)`, `setm!(t, v, mono)` | get/set the coefficient of a monomial |
| `clear!(t)` | sets all coefficients to 0 |
| `cycle!(t, i; mono, val)` | index of the next nonzero coefficient after `i` (start with `-1`, negative at the end), its orders written to `mono` and its value to `val` if given |
| `copy_tps!(t, t1)` | `t = t1` (a number or a TPS, also of another TPSA: differential `i` becomes differential `i`, monomials `t` does not have are dropped) |
| `norm_tps(t)` | the sum of the absolute values of the coefficients |

## 4. Operations and maps

The output is the first argument of every in-place function: it is overwritten, may be one of the
inputs, and may have another number type if the result can be converted to it (e.g. a complex
output for real inputs).

| Function | Does |
| :-- | :-- |
| `add!`, `sub!`, `mul!`, `div!`, `pow!` | `(t, a, b)`: `t = a op b`, `a`, `b` TPSs or numbers (at least one TPS) |
| `getord!(t, t1, ord)`, `cutord!(t, t1, ord)` | the terms of order `ord`; without those of order `ord` and above (or `abs(ord)` and below for `ord <= 0`) |
| `deriv!(t, t1, i)` | the derivative with respect to differential `i` |
| `sincosq` | `(sin(√x)/√x, cos(√x))` of a TPS |
| `compose!(m, m2, m1)` | `m = m2 ∘ m1` (TPSs or vectors of them; `m1` one TPS per differential) |
| `inv!(m, m1)` | the inverse map, ignoring the scalar part; an error if the linear part is singular |
| `pminv!(m, m1, vars)` | the partial inverse (solving for the differentials `vars`); an error if their block of the linear part is singular |
| `fgrad!(g, F, h)` | `g = F⋅∇h` |
| `liebra!(G, F, H)` | the Lie bracket `Gᵢ = F⋅∇Hᵢ - H⋅∇Fᵢ` |

## 5. Functions with generic methods

These are written with the functions above; define them only if the package has faster ones:
`trysetm!`, `gradient!`, `jacobian!`, `slice!`, `par!`, `muldiff!`, `divdiff!`, `cutdiff!`,
`real!`, `imag!`, `mono`, `foreach_term`, `sincu`, `sinhcu`, `asincu` (also for numbers: `sin(x)/x`,
`sinh(x)/x`, `asin(x)/x`, accurate near 0). The functions without `!` (`slice`, `deriv`, ...) use
`zero` of a TPS.

TPSAInterface also defines methods of Base's functions for `AbstractTPS`, written with these
functions, so a package gets them by subtyping: `exp2`, `exp10`, `expm1`, `log2`, `log1p`,
`cbrt`, `sinpi`, `cospi`, `deg2rad`, `rad2deg` (the scalar part is Base's function of the scalar
part), `Base.rtoldefault` (that of `numtype`, so `isapprox` has the default tolerance of the
coefficients), and for a real TPS with numbers `max`, `min`, `minmax`, `clamp`, `muladd`, `sign`
and `isapprox`, where the number takes the TPSA of the TPS (Base's methods for `Real` numbers would 
convert it by its type, which does not know the TPSA; a NaN scalar part is the result of `max`,
`min`, `minmax` and `sign`, as for Base's floating-point numbers).

## 6. `@FastTPSA` (optional)

Without these methods [`@FastTPSA`](@ref) works with the package's ordinary operations (each one
makes a new TPS). To evaluate the operations with temporaries:

| Function | Does |
| :-- | :-- |
| `fast(f, args...)` | `f(args...)` for the package's TPSs and temporaries (at least one of them): returns a temporary (or a number, e.g. for `norm_tps`), and releases the temporaries among the arguments, the last first. `f` is the function object (e.g. `typeof(+)`, `typeof(sin)`); the package defines methods for the functions it knows |
| `fast_value(x)` | a temporary as a new TPS (the temporary is released) |
| `fast_result!(t, x)` | sets the TPS `t` to the result `x` (default: `copy_tps!(t, fast_value(x))`) |
| `fast_into!(t, f, args...)` | the last operation of `@FastTPSA!`, directly into `t` (default: `fast_result!(t, fast(f, args...))`); `t` may be one of the arguments |
| `fast_tps_state(t)`, `fast_restore!(state)` | the state of the temporaries for the TPSA of `t` (taken before the operations), and setting it back after an exception (default: `nothing`, no temporaries) |

The leaves of the expression are evaluated before the operations, and the arguments of each
operation from left to right, so temporaries can be a stack per task: each operation takes its
result from the top and releases its arguments. Keep `fast_tps_state` free of allocations (e.g.
a tuple of bits) and `fast_restore!` out of line (`@noinline`): they are in every expression.
For other number types none of these methods is called: the expression is evaluated as written.

## 7. Testing

The tests of TPSAInterface (with GTPSA) and of GTPSA (`test/fast_tpsa.jl` for `@FastTPSA`) show
the checks: every in-place function with its output being each input, other truncations than a
total order against a TPSA of higher order, and the allocations of `@FastTPSA!`.
