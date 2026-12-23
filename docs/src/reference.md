```@meta
CurrentModule = GadgetReader
```

# Reference

## Simulations and configs

```@docs
GadgetSimulation
GadgetReaderConfig
GadgetFormat1
GadgetFormat2
AbstractGadgetFormat
Cosmology.cosmology(::GadgetSimulation)
GadgetReader.clear_cache!
```

## Default configs

```@docs
GadgetReader.default_particle_types
GadgetReader.default_particle_config
GadgetReader.default_halo_config
GadgetReader.default_subhalo_config
GadgetReader.default_tree_config
GadgetReader.default_subfind_block_alternatives
GadgetReader.default_time_units
```

## Snapshot functions

```@docs
GadgetSnapshot
CosmoReaderBase.has_snapdata(::GadgetSnapshot)
CosmoReaderBase.has_subdata(::GadgetSnapshot)
CosmoParticles.redshift(::GadgetSnapshot)
GadgetReader.snapbase(::GadgetSnapshot)
GadgetReader.subbase(::GadgetSnapshot)
SnapshotManager
```

## Particle functions

```@docs
CosmoReaderBase.read_particles(::GadgetSnapshot, ::AbstractVector{<:Union{Tuple,Pair}})
CosmoReaderBase.read_particles(::GadgetSnapshot)
CosmoReaderBase.read_particles_in_cuboid(::GadgetSnapshot, ::AbstractVector{<:Union{Tuple,Pair}}, ::AbstractArray, ::AbstractArray)
```

## Halo functions

```@docs
CosmoReaderBase.read_prop(::AbstractHalo{<:GadgetSnapshot}, ::AbstractString)
GadgetReader.get_haloid
GadgetReader.write_first_indices
```

## Merger tree functions and types

```@docs
CosmoReaderBase.has_tree(::GadgetSimulation, ::AbstractMergerTreeManager)
CosmoReaderBase.get_tree(::GadgetSimulation, ::AbstractMergerTreeManager)
LHaloTreeManager
PoorMansTreeManager
LHaloOrPoorMansTreeManager
LHaloMergerTree
LHaloMergerTreeNode
PoorMansTree
PoorMansTreeNode
```


## Developer documentation

These are the interfaces of the snapshot managers and the merger tree managers.

```@docs
AbstractSnapshotManager
GadgetReader.snapshot_ids
GadgetReader.snapbase
GadgetReader.subbase
AbstractMergerTreeManager
```
