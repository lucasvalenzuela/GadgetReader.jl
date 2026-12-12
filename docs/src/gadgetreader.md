```@meta
CurrentModule = GadgetReader
```

# Gadget Reader

`GadgetReader.jl` implements the API defined by
[`CosmoReaderBase.jl`](https://lucasvalenzuela.github.io/CosmoReaderBase.jl/stable/). This page describes what is
specific to Gadget simulations. For the functions of the API, such as `get_snapshot`, `read_particles`, and
`read_halos`, refer to the documentation of `CosmoReaderBase.jl`. GadgetReader re-exports CosmoReaderBase,
CosmoParticles, Unitful, and UnitfulAstro.

GadgetReader also exports `Not` of
[InvertedIndices.jl](https://github.com/JuliaData/InvertedIndices.jl), re-exported from NamedRowArrays, which selects
all rows of a `NamedRowArray` except the given ones, e.g. the masses of a subhalo by particle type without the gas,
`read_prop(subhalo, :massbytype)[Not(:gas)]`.

The functions and types that are public but not exported are listed in the section
[Developer documentation](@ref).


## Simulation and configuration

A simulation is created from its directory and the keyword arguments of [`GadgetReaderConfig`](@ref), whose defaults
describe the output of OpenGadget3. The defaults are returned by the functions [`default_particle_types`](@ref),
[`default_particle_config`](@ref), [`default_halo_config`](@ref), [`default_subhalo_config`](@ref),
[`default_tree_config`](@ref), [`default_block_alternatives`](@ref), and [`default_time_units`](@ref), and can be
modified before they are passed to the config.

Some blocks of the subfind output have different names depending on how OpenGadget3 was compiled, e.g. the mass
`MMEA`, which is `M200` with `SO_BAR_INFO`. The keyword argument `block_alternatives` of the config lists such names:
a block of the halo or subhalo config that the subfind output does not have is read under the first of its other
names that the output has. The merger trees of L-HaloTree hold three masses of the halos chosen when the tree was
built, which [`default_tree_config`](@ref) takes as keyword arguments.

The config holds the cache of the objects read from the files of the simulation, such as the headers. The cache
belongs to the directory of the first simulation that uses the config, so a config can be used for the simulations of
other directories only as a [`copy`](@ref Base.copy(::GadgetReaderConfig)), which has an empty cache.

```@docs
GadgetSimulation
GadgetReaderConfig
Base.copy(::GadgetReaderConfig)
GadgetFormat1
GadgetFormat2
```


## Snapshots

The snapshots of a simulation are found in its directory by the snapshot manager of its config, an
[`AbstractSnapshotManager`](@ref). The default [`SnapshotManager`](@ref) finds the files in the standard layout of
Gadget, with particle files in `snapdir_XXX/snap_XXX.N` and subfind files in `groups_XXX/sub_XXX.N`.

A snapshot can have particle files, subfind files, or both. The functions `get_first_snapshot`, `get_last_snapshot`,
`snapshots`, `prev_snapshot`, and `next_snapshot` return snapshots that have at least one of them, and take the
keyword arguments `forcesnap` and `forcesub`, which require the snapshots to have particle files or subfind files.
`snapshots` returns a `Vector` of the snapshots.

```jldoctest; setup = :(using GadgetReader; using Main.GadgetReaderDocs: MOCK, mock_simulation; sim = mock_simulation(MOCK.dir))
julia> get_snapshotid.(snapshots(sim))
4-element Vector{Int64}:
 0
 1
 2
 4

julia> get_snapshotid.(snapshots(sim; forcesub=true))
3-element Vector{Int64}:
 0
 1
 2

julia> get_snapshotid(get_last_snapshot(sim; forcesub=true))
2
```

```@docs
GadgetSnapshot
has_snapdata
has_subdata
```


## Reading particles

`read_particles(snapshot)` and `read_particles(snapshot, type)` read all the properties of the config that the
snapshot has. Reading with the keyword argument `files` reads only some of the files of a snapshot.

```@docs
CosmoReaderBase.read_particles(::GadgetSnapshot, ::AbstractVector{<:Union{Tuple,Pair}})
CosmoReaderBase.read_particles(::GadgetSnapshot)
```


## Halos

The halos and subhalos are read from the subfind output. Besides the properties of the config, the blocks of the
subfind output can be read by their names in simulation units. The `GadgetIO.HaloID` of a halo or subhalo, the
number of its subfind file and its 1-based index in that file, is returned by [`get_haloid`](@ref).

```@docs
CosmoReaderBase.read_prop(::AbstractHalo{<:GadgetSnapshot}, ::AbstractString)
```


## Merger trees

The merger trees of a simulation are found and read by the manager of its config, an
[`AbstractMergerTreeManager`](@ref):

- [`LHaloTreeManager`](@ref) reads the merger tree of L-HaloTree with
  [`LHaloTreeReader.jl`](https://github.com/lucasvalenzuela/LHaloTreeReader.jl) from the directory given by its
  keyword argument `dir`, by default `treedata` or `treedata.orig` in the directory of the simulation. The tree is a
  [`GadgetMergerTree`](@ref) with nodes of the type [`GadgetMergerTreeNode`](@ref). Merger trees split over several
  files are not supported.
- [`PoorMansTreeManager`](@ref) reads the Poor Man's Tree created by `PoorMansTrees.jl` from the directory given by
  its keyword argument `dir`, by default the directory `auxdir` of the config. The tree is a [`PoorMansTree`](@ref)
  with nodes of the type [`PoorMansTreeNode`](@ref).
- [`LHaloOrPoorMansTreeManager`](@ref), the default, uses the Poor Man's Tree if it exists and otherwise the tree of
  L-HaloTree.

```@docs
CosmoReaderBase.has_tree(::GadgetSimulation, ::AbstractMergerTreeManager)
CosmoReaderBase.get_tree(::GadgetSimulation, ::AbstractMergerTreeManager)
```


## Cache

The objects of a simulation that are read once, such as headers, snapshots, and merger trees, are kept in the
[`GadgetCache`](@ref) of its config and removed with [`clear_cache!`](@ref).

The IDs of halos and subhalos are found from the IDs of the first halo and subhalo in each subfind file, which are
read from the headers of the files. [`create_halo_subhalo_start_indices`](@ref) writes them into files in the
directory `auxdir` of the config, from which they are then read instead.


## Developer documentation

These functions and types are public but not exported.

### Configuration

```@docs
default_particle_types
default_particle_config
default_halo_config
default_subhalo_config
default_tree_config
default_block_alternatives
default_time_units
AbstractGadgetFormat
```

### Snapshot manager

```@docs
AbstractSnapshotManager
SnapshotManager
snapshot_ids
snapbase
subbase
```

### Halos

```@docs
get_haloid
```

### Merger trees

```@docs
AbstractMergerTreeManager
LHaloTreeManager
PoorMansTreeManager
LHaloOrPoorMansTreeManager
GadgetMergerTree
GadgetMergerTreeNode
PoorMansTree
PoorMansTreeNode
```

### Cache

```@docs
GadgetCache
clear_cache!
create_halo_subhalo_start_indices
```
