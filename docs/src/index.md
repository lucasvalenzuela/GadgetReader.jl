```@meta
CurrentModule = GadgetReader
```

# GadgetReader

[`GadgetReader`](https://gitlab.com/juliacosmosims/GadgetReader.jl) provides an implementation of
[`CosmoReaderBase.jl`](https://gitlab.com/juliacosmosims/CosmoReaderBase.jl) for reading the Gadget 2 output
format for cosmological simulations, to enable working with particle and halo data.
Refer to the documentations of `CosmoReaderBase.jl` and
[`CosmoParticles.jl`](https://github.com/lucasvalenzuela/CosmoParticles.jl) for details of reading in data and
manipulating it.

## CAST Simulations

Simulations that are commonly used in the CAST group of the University Observatory of Munich are provided by
[`CASTSims.jl`](https://gitlab.com/juliacosmosims/CASTSims.jl).

## Installation

To install the package, make sure the JuliaCosmoSims registry is installed
([JuliaCosmoSimsDocs](https://juliacosmosims.gitlab.io/JuliaCosmoSimsDocs/dev/installation)).

The latest version of the package is available for Julia 1.7 and newer versions and can be installed with:

```julia
using Pkg
Pkg.add("GadgetReader")
```
