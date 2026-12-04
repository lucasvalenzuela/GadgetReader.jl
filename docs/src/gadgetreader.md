```@meta
CurrentModule = GadgetReader
```

# Gadget Reader

`GadgetReader.jl` implements the API defined by
[`CosmoReaderBase.jl`](https://gitlab.com/juliacosmosims/CosmoReaderBase.jl). Only additional information specific
to `GadgetReader.jl` are shown here. For all other matters, refer to the documentation of `CosmoReaderBase.jl`.


## Simulation & Configuration

```@docs
GadgetSimulation
GadgetReaderConfig
AbstractGadgetFormat
GadgetFormat1
GadgetFormat2
GadgetSnapshotManager
GadgetCache
GadgetSnapshot
```

There are default implementations for `GadgetSnapshotManager` and `AbstractMergerTreeManager` in the source folder
of this package (see [`DefaultSnapshotManager.get_snapshot_manager`](@ref) and [Gadget Trees](@ref)).
Packages like `CASTSims.jl` use these.

The only difference for the default `GadgetSnapshotManager` are the additional keyword arguments `forcesnap` and
`forcesub`, which can be set to `true` to force the snapshot searching algorithm to return a snapshot containing
particle and/or subfind data. The keywords can be used as follows:

```julia
sim::GadgetSimulation  # already obtained a Gadget simulation

get_first_snapshot(sim; forcesnap=true)  # will definitely contain particle data and maybe subfind data
get_first_snapshot(sim; forcesub=true)  # will maybe contain particle data and definitely subfind data
get_first_snapshot(sim; forcesnap=true, forcesub=true)  # will definitely contain both particle and subfind data
get_first_snapshot(sim; forcesnap=false, forcesub=false)  # will contain at least one of particle or subfind data
```

This applies to the following methods:
- `get_nearest_snapshot`
- `get_first_snapshot`
- `get_last_snapshot`
- `snapshots`: returns an iterator over all snapshots satisfying the given criteria
- `prev_snapshot`
- `next_snapshot`

The availability of particle and subfind data can be checked using the following methods on snapshots:
```@docs
has_snapdata
has_subdata
```

## Reading particles

```@docs
CosmoReaderBase.read_particles(::GadgetSimulation, ::AbstractVector{<:Union{Tuple,Pair}})
```


## Halos

```@docs
CosmoReaderBase.read_prop
get_haloid
```


## Gadget Trees

`GadgetReader.jl` provides a modular interface to use different kinds of merger trees.
This is managed by a merger tree manager:

```@docs
GadgetReader.AbstractMergerTreeManager
CosmoReaderBase.has_tree(::GadgetSimulation, ::AbstractMergerTreeManager)
CosmoReaderBase.get_tree(::GadgetSimulation, ::AbstractMergerTreeManager)
```

By default, two managers and a combining manager are provided in the module `DefaultMergerTreeManager`:

```@docs
DefaultMergerTreeManager.LHaloTreeManager
DefaultMergerTreeManager.PoorMansTreeManager
DefaultMergerTreeManager.LHaloOrPoorMansTreeManager
```

The merger trees created by `L-HaloTree` are read with
[`LHaloTreeReader.jl`](https://github.com/lucasvalenzuela/LHaloTreeReader.jl) and provided by the following types:

```@docs
GadgetReaderTrees.GadgetMergerTree
GadgetReaderTrees.GadgetMergerTreeNode
```

The default LHalo merger tree manager checks for a folder in the simulation directory called `treedata` or
`treedata.orig` and reads the tree file `trees_<snapnum>.0` from there. Merger trees split over several files are
not supported.

The `PoorMansTrees.jl` merger tree wrapper in `GadgetReader.jl` provides the following types:

```@docs
PoorMansTrees.PoorMansTree
PoorMansTrees.PoorMansTreeNode
```

The default `PoorMansTrees` merger tree manager checks in the cache directory of the simulation
to see if the `PoorMansTree.jl` files are available there.


## Default Snapshot Manager

```@docs
DefaultSnapshotManager.get_snapshot_manager
```

## Cache

```@docs
clear_cache!
create_halo_subhalo_start_indices
```

## Internals

```@docs
_get_halo
_get_subhalo
_read_halo_subhalo_start_indices
```
