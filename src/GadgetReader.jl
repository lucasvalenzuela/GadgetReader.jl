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
using CodecZlib: GzipDecompressorStream
using Cosmology
using FillArrays
using GadgetIO
using LHaloTreeReader: LHaloTreeReader, LHaloTree, read_tree
using Logging: NullLogger, with_logger
using Mmap: Mmap
using NamedRowArrays
using PrecompileTools: @compile_workload, @setup_workload
@reexport using Unitful, UnitfulAstro

export GadgetSimulation, GadgetReaderConfig, GadgetSnapshot, GadgetFormat1, GadgetFormat2
export has_snapdata, has_subdata

export Not, ConfigManager

public AbstractSnapshotManager, SnapshotManager, snapshot_ids, snapbase, subbase
public AbstractMergerTreeManager, LHaloTreeManager, PoorMansTreeManager, LHaloOrPoorMansTreeManager
public LHaloMergerTree, LHaloMergerTreeNode, PoorMansTree, PoorMansTreeNode
public default_particle_types, default_particle_config, default_halo_config, default_subhalo_config
public default_tree_config, default_time_units, default_subfind_block_alternatives
public AbstractGadgetFormat, clear_cache!, get_haloid, write_first_indices

include("cache.jl")
include("format.jl")
include("snapshot_manager.jl")
include("mergertree_manager.jl")
include("defaults.jl")
include("config.jl")
include("simulation.jl")
include("snapshot.jl")
include("simulation_snapshots.jl")
include("particles.jl")
include("halos.jl")
include("haloids.jl")
include("mergertrees.jl")
include("lhalotree.jl")
include("poormanstree.jl")
include("precompile.jl")

end
