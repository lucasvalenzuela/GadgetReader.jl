module GadgetReader

using Reexport

using Bijections
@reexport using CosmoReaderBase
using CosmoReaderBase: AbstractCosmoReaderConfig, AbstractHalo, AbstractHalos
using CosmoReaderBase.ConfigManager
@reexport using CosmoParticles
using Cosmology
using FillArrays
using GadgetIO
using MappedArrays
using Memoize

export GadgetSimulation,
       GadgetReaderConfig,
       GadgetSnapshotManager,
       GadgetSnapshot

include("simulation.jl")
include("snapshot.jl")
include("snapshotmanager.jl")
include("halos.jl")
include("gadgettrees.jl")
include("mergertree_manager.jl")
include("readingsub.jl")
include("readingsnap.jl")

end
