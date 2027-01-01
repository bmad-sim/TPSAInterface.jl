```@meta
CurrentModule = TPSAInterface
```

# TPSAInterface

```@docs
TPSAInterface
```

## Adding a TPSA package

See [Implementing the interface](implementing.md): the TPS types subtype `AbstractRealTPS` and
`AbstractComplexTPS` (recommended, not required), and the package defines the methods of the interface for them (GTPSA.jl is
the reference implementation).

## Functions

```@index
```

```@autodocs
Modules = [TPSAInterface]
Filter = t -> t !== TPSAInterface
```
