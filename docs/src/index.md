```@meta
CurrentModule = GadgetReader
```

# GadgetReader

[`GadgetReader`](https://github.com/lucasvalenzuela/GadgetReader.jl) provides an implementation of
[`CosmoReaderBase.jl`](https://lucasvalenzuela.github.io/CosmoReaderBase.jl/stable/) for reading the output of
cosmological simulations run with Gadget, in the formats 1 and 2, to enable working with particle and halo data.
Refer to the documentations of `CosmoReaderBase.jl` and
[`CosmoParticles.jl`](https://github.com/lucasvalenzuela/CosmoParticles.jl) for details of reading in data and
manipulating it.

## CAST Simulations

Simulations that are commonly used in the CAST group of the University Observatory of Munich are provided by
[`CASTSims.jl`](https://gitlab.com/juliacosmosims/CASTSims.jl).

## Installation

This package is available through the public registry
[CosmoAnalysisRegistry](https://github.com/lucasvalenzuela/CosmoAnalysisRegistry). Add the registry
once per Julia installation, together with the General registry, which provides the dependencies:
```julia
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(url="https://github.com/lucasvalenzuela/CosmoAnalysisRegistry")
```

The package requires Julia 1.12 or newer and can then be installed with:
```julia
Pkg.add("GadgetReader")
```
