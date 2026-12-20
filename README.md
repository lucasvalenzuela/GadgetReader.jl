# GadgetReader

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://lucasvalenzuela.github.io/GadgetReader.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://lucasvalenzuela.github.io/GadgetReader.jl/dev/)
[![Build Status](https://github.com/lucasvalenzuela/GadgetReader.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/lucasvalenzuela/GadgetReader.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/lucasvalenzuela/GadgetReader.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/lucasvalenzuela/GadgetReader.jl)
[![Aqua](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

GadgetReader reads the output of simulations run with Gadget and OpenGadget3 into Julia, through the functions of
[CosmoReaderBase.jl](https://lucasvalenzuela.github.io/CosmoReaderBase.jl/stable/).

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

Create a simulation from the directory of its output, which holds, e.g., `snapdir_144` and `groups_144`. The defaults
describe a cosmological simulation run with OpenGadget3; keyword arguments such as `kind` adapt them to other
simulations (see `GadgetReaderConfig`). The functions of
[CosmoReaderBase.jl](https://lucasvalenzuela.github.io/CosmoReaderBase.jl/stable/) then find the snapshots and read
particles, halos, and merger trees. Values are returned in physical units (M☉, kpc, km/s, without factors of h)
unless you pass `units=:comoving` or `units=:sim`.
```julia
using GadgetReader

sim = GadgetSimulation("path/to/simulation"; name="Box")  # kind=:zoom or :isolated for other simulations
snapshot = get_last_snapshot(sim; forcesnap=true, forcesub=true)  # the last snapshot with particle and subfind files

# positions and masses of gas and star particles
typeprops = [:gas => [:id, :pos, :mass], :stars => [:id, :pos, :mass]]
pc = read_particles(snapshot, typeprops)
pc[:stars][:mass]

# halos and subhalos from the subfind output
halos = read_halos(snapshot, [:pos, :m200_crit])
subhalos = read_subhalos(snapshot, [:pos, :msub])

# the first progenitor of subhalo 0 (IDs start at 0) in the merger tree
progenitor = first_progenitor(Subhalo(snapshot, 0))
```

See the [documentation](https://lucasvalenzuela.github.io/GadgetReader.jl/stable/) for more details. The identifiers
of the properties, such as `:m200_crit` and `:msub`, are listed in its guide under
[Properties](https://lucasvalenzuela.github.io/GadgetReader.jl/stable/guide/#Properties).
