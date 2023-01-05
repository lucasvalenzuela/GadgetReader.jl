module GadgetReader

using Reexport

using Bijections
@reexport using CosmoReaderBase
using CosmoReaderBase: AbstractCosmoReaderConfig, AbstractHalo, AbstractHalos
@reexport using CosmoParticles
using Cosmology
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
