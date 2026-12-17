```@meta
CurrentModule = GadgetReader
```

# GadgetReader

[`GadgetReader`](https://github.com/lucasvalenzuela/GadgetReader.jl) implements
[`CosmoReaderBase.jl`](https://lucasvalenzuela.github.io/CosmoReaderBase.jl/stable/) for the output of simulations
run with Gadget and OpenGadget3. It reads
- the particles of the snapshots in the binary formats 1 and 2 (`SnapFormatType` 1 and 2),
- the halos and subhalos of the subfind output of OpenGadget3,
- the merger trees of L-HaloTree and the Poor Man's Tree.

The HDF5 output of Gadget is not supported.

The [Guide](@ref) describes how a simulation is set up and what is specific to Gadget. The functions that read the
data are introduced in the [Quick Start](https://lucasvalenzuela.github.io/CosmoReaderBase.jl/stable/quickstart/) of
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

A simulation is created from its directory. The keyword arguments of [`GadgetReaderConfig`](@ref) describe the
output, with defaults for OpenGadget3. The functions of `CosmoReaderBase.jl` then return its snapshots and read their
particles and halos, by default in physical units:
```julia
using GadgetReader

sim = GadgetSimulation("path/to/simulation"; name="Box")
```
```jldoctest; setup = :(using GadgetReader; sim = Main.GadgetReaderDocs.docs_simulation())
julia> snapshot = get_snapshot(sim, 2)
Snapshot 2 of Box at z=1.0
 available: particle and subfind data

julia> typeprops = [:gas => [:id, :pos, :mass]];  # pairs of a particle type and its properties

julia> pc = read_particles(snapshot, typeprops);

julia> size(pc[:gas][:pos])
(3, 55)

julia> halos = read_halos(snapshot, [:pos, :m200cri]);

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
