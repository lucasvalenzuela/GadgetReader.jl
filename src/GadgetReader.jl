module GadgetReader

using Reexport

using Bijections
@reexport using CosmoReaderBase
@reexport using CosmoParticles
using Cosmology
using GadgetIO
using MappedArrays
using Memoize

include("simulation.jl")
include("snapshot.jl")
include("snapshotmanager.jl")
include("halos.jl")
include("readingsub.jl")
include("readingsnap.jl")

export GadgetSimulation,
       GadgetReaderConfig,
       GadgetSnapshotManager,
       GadgetSnapshot

end
