```@meta
CurrentModule = GadgetReader
```

# Reference

```@docs
GadgetSimulation
GadgetReaderConfig
GadgetFormat1
GadgetFormat2
GadgetSnapshot
has_snapdata
has_subdata
CosmoParticles.redshift(::GadgetSnapshot)
Cosmology.cosmology(::GadgetSimulation)
CosmoReaderBase.read_particles(::GadgetSnapshot, ::AbstractVector{<:Union{Tuple,Pair}})
CosmoReaderBase.read_particles(::GadgetSnapshot)
CosmoReaderBase.read_prop(::AbstractHalo{<:GadgetSnapshot}, ::AbstractString)
CosmoReaderBase.has_tree(::GadgetSimulation, ::AbstractMergerTreeManager)
CosmoReaderBase.get_tree(::GadgetSimulation, ::AbstractMergerTreeManager)
default_particle_types
default_particle_config
default_halo_config
default_subhalo_config
default_tree_config
default_subfind_block_alternatives
default_time_units
SnapshotManager
LHaloTreeManager
PoorMansTreeManager
LHaloOrPoorMansTreeManager
LHaloMergerTree
LHaloMergerTreeNode
PoorMansTree
PoorMansTreeNode
get_haloid
write_first_indices
clear_cache!
```


## Developer documentation

These are the interfaces of the snapshot managers, the merger tree managers, and the formats.

```@docs
AbstractSnapshotManager
snapshot_ids
snapbase
subbase
AbstractMergerTreeManager
AbstractGadgetFormat
```
