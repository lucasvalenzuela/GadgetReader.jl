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
GadgetReader.default_particle_types
GadgetReader.default_particle_config
GadgetReader.default_halo_config
GadgetReader.default_subhalo_config
GadgetReader.default_tree_config
GadgetReader.default_subfind_block_alternatives
GadgetReader.default_time_units
SnapshotManager
LHaloTreeManager
PoorMansTreeManager
LHaloOrPoorMansTreeManager
LHaloMergerTree
LHaloMergerTreeNode
PoorMansTree
PoorMansTreeNode
GadgetReader.get_haloid
GadgetReader.write_first_indices
GadgetReader.clear_cache!
```


## Developer documentation

These are the interfaces of the snapshot managers, the merger tree managers, and the formats.

```@docs
AbstractSnapshotManager
GadgetReader.snapshot_ids
GadgetReader.snapbase
GadgetReader.subbase
AbstractMergerTreeManager
AbstractGadgetFormat
```
