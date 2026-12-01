module GadgetReader

using Reexport

@reexport using CosmoReaderBase
using CosmoReaderBase: AbstractCosmoReaderConfig, AbstractHalo, AbstractHalos
using CosmoReaderBase.ConfigManager
@reexport using CosmoParticles
using Cosmology
using FillArrays
using GadgetIO
using MappedArrays
using Memoize
using NamedRowArrays
@reexport using Unitful, UnitfulAstro

export GadgetSimulation,
    GadgetReaderConfig, GadgetSnapshotManager, GadgetSnapshot, GadgetFormat1, GadgetFormat2
export has_snapdata, has_subdata

export Not

include("simulation.jl")
include("snapshot.jl")
include("snapshotmanager.jl")
include("halos.jl")
include("gadgettrees.jl")
include("poormanstrees.jl")
include("mergertree_manager.jl")
include("readingsub.jl")
include("readingsnap.jl")

end
