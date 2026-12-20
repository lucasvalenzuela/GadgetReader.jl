```@meta
CurrentModule = GadgetReader
```

# GadgetReader

[`GadgetReader`](https://github.com/lucasvalenzuela/GadgetReader.jl) reads the output of simulations run with Gadget
and OpenGadget3 into Julia. It implements the functions of
[`CosmoReaderBase.jl`](https://lucasvalenzuela.github.io/CosmoReaderBase.jl/stable/), such as `get_snapshot`,
`read_particles`, and `read_halos`, for this output. It reads
- the particles of the snapshots in the binary formats 1 and 2 (`SnapFormatType` 1 and 2),
- the halos and subhalos of the subfind output of OpenGadget3,
- the merger trees of L-HaloTree and the Poor Man's Tree.

The HDF5 output of Gadget is not supported.

The [Guide](@ref) starts with an example and then describes how a simulation is set up and what is specific to
Gadget. The functions that read the data are introduced in the [Quick Start](@extref CosmoReaderBase Quick-Start) of
CosmoReaderBase, and the particles are handled with
[`CosmoParticles.jl`](https://lucasvalenzuela.github.io/CosmoParticles.jl/stable/).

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
simulations (see [`GadgetReaderConfig`](@ref)). The functions of `CosmoReaderBase.jl` then find the snapshots and read
particles, halos, and merger trees. Values are returned in physical units (M☉, kpc, km/s, without factors of h)
unless you pass `units=:comoving` or `units=:sim`.
```julia
using GadgetReader

sim = GadgetSimulation("path/to/simulation"; name="Box")  # kind=:zoom or :isolated for other simulations
```
```jldoctest; setup = :(using GadgetReader; sim = Main.GadgetReaderDocs.docs_simulation())
julia> snapshot = get_snapshot(sim, 2)
Snapshot 2 of Box at z = 1.0
 available: particle and subfind data

julia> typeprops = [:gas => [:id, :pos, :mass]];  # positions and masses of the gas particles

julia> pc = read_particles(snapshot, typeprops);

julia> size(pc[:gas][:pos])
(3, 55)

julia> halos = read_halos(snapshot, [:pos, :m200_crit]);

julia> length(halos)
12

julia> progenitor = first_progenitor(Subhalo(snapshot, 0))
Subhalo 0 at z = 2.0 in Box
```

The properties of the particles and halos that the files of a snapshot have are listed by
[`particle_properties(snapshot)`](@extref CosmoReaderBase.particle_properties),
[`halo_properties(snapshot)`](@extref CosmoReaderBase.halo_properties), and
[`subhalo_properties(snapshot)`](@extref CosmoReaderBase.subhalo_properties).

## CAST simulations

The simulations of the CAST group of the University Observatory of Munich are set up with
[`CASTSims.jl`](https://gitlab.com/juliacosmosims/CASTSims.jl).
