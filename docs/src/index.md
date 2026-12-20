```@meta
CurrentModule = TPSAInterface
```

# TPSAInterface

```@docs
TPSAInterface
```

## Adding a TPSA package

Write a package extension that defines these functions for the types of the package:

- `is_tps`, `numtype`, `getinit`, `init_tps`, `init_tps_type`, `ndiffs`, `totalord`, `maxord`, `nmonos`, `isvalidm`
- `scalar`, `geti`, `seti!`, `getm`, `setm!`, `clear!`, `cycle!`, `copy_tps!`, `norm_tps`
- `getord!`, `cutord!`, `add!`, `sub!`, `mul!`, `div!`, `pow!`, `deriv!`, `compose!`, `inv!`, `pinv!`, `fgrad!`, `liebra!`
- `sincu`, `sinhcu`, `asincu`, `sincosq`

The others (`slice!`, `par!`, `mulvar!`, `divvar!`, `cutvar!`, `gradient!`, `jacobian!`, `trysetm!`, `real!`, `imag!`, `mono`, `foreach_term`) are defined with these, and can be overloaded if the package has faster ones. The functions without `!` only need `zero` of a TPS. See `ext/TPSAInterfaceGTPSAExt.jl` for an example.

## Functions

```@index
```

```@autodocs
Modules = [TPSAInterface]
Filter = t -> t !== TPSAInterface
```
