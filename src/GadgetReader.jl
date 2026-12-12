module GadgetReader

using Reexport

@reexport using CosmoReaderBase
using CosmoReaderBase:
    AbstractCosmoReaderConfig,
    AbstractHalo,
    AbstractHalos,
    AbstractMergerTree,
    AbstractSimulationMergerTreeNode,
    SimulationMergerTreeNode
using CosmoReaderBase.ConfigManager
@reexport using CosmoParticles
using Cosmology
using FillArrays
using GadgetIO
using LHaloTreeReader: LHaloTreeReader, LHaloTree, read_tree
using NamedRowArrays
@reexport using Unitful, UnitfulAstro

export GadgetSimulation, GadgetReaderConfig, GadgetSnapshot, GadgetFormat1, GadgetFormat2
export has_snapdata, has_subdata

export Not

public AbstractSnapshotManager, SnapshotManager, snapshot_ids, snapbase, subbase
public AbstractMergerTreeManager, LHaloTreeManager, PoorMansTreeManager, LHaloOrPoorMansTreeManager
public GadgetMergerTree, GadgetMergerTreeNode, PoorMansTree, PoorMansTreeNode
public default_particle_types, default_particle_config, default_halo_config, default_subhalo_config
public default_tree_config, default_time_units, default_block_alternatives
public AbstractGadgetFormat, GadgetCache, clear_cache!, get_haloid, create_halo_subhalo_start_indices

include("cache.jl")
include("snapshot_manager.jl")
include("defaults.jl")
include("simulation.jl")
include("snapshot.jl")
include("snapshots.jl")
include("halos.jl")
include("readingsub.jl")
include("readingsnap.jl")
include("gadgettrees.jl")
include("poormanstrees.jl")
include("mergertree_manager.jl")

end
