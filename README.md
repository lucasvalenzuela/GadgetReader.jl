# GadgetReader

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://lucasvalenzuela.github.io/GadgetReader.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://lucasvalenzuela.github.io/GadgetReader.jl/dev/)
[![Build Status](https://github.com/lucasvalenzuela/GadgetReader.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/lucasvalenzuela/GadgetReader.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/lucasvalenzuela/GadgetReader.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/lucasvalenzuela/GadgetReader.jl)
[![Aqua](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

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

## Usage

A simulation is created from its directory. The keyword arguments of `GadgetReaderConfig` describe the output, with
defaults for OpenGadget3. The functions of
[CosmoReaderBase.jl](https://lucasvalenzuela.github.io/CosmoReaderBase.jl/stable/) then return its snapshots and
read their particles and halos:
```julia
using GadgetReader

sim = GadgetSimulation("path/to/simulation"; name="Box")  # kind=:zoom or :isolated for other simulations
snapshot = get_last_snapshot(sim; forcesnap=true, forcesub=true)

# particles in physical units: pairs of a particle type and its properties
typeprops = [:gas => [:id, :pos, :mass], :stars => [:id, :pos, :mass]]
pc = read_particles(snapshot, typeprops)
pc[:stars][:mass]

# halos and subhalos from the subfind output
halos = read_halos(snapshot, [:pos, :m200_crit])
subhalos = read_subhalos(snapshot, [:pos, :msub])

# the progenitor of the first subhalo in the merger tree
progenitor = first_progenitor(Subhalo(snapshot, 0))
```

See the [documentation](https://lucasvalenzuela.github.io/GadgetReader.jl/stable/) for more details. The identifiers
of the properties, such as `:m200_crit` and `:msub`, are listed in its guide under Default properties.
