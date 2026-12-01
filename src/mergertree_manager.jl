module DefaultMergerTreeManager

import ..GadgetReader
import ..GadgetReader: GadgetSimulation, AbstractMergerTreeManager
import ..GadgetReaderTrees: GadgetMergerTree
import ..PoorMansTrees: PoorMansTree
import CosmoReaderBase
using CosmoReaderBase.ConfigManager
using GadgetTrees
using Memoize


"""
    struct LHaloTreeManager <: AbstractMergerTreeManager
        tree_config::PropertyConfig{Symbol}
    end

Struct that provides the LHaloTree and the properties saved for the halo nodes and their units.

# Fields
- `tree_config::PropertyConfig{Symbol}`: configuration for the subhalo data in the tree output

This is not exported.
"""
struct LHaloTreeManager <: AbstractMergerTreeManager
    tree_config::PropertyConfig{Symbol}
end

function CosmoReaderBase.has_tree(sim::GadgetSimulation, manager::LHaloTreeManager)
    any(isfile.(joinpath.(sim.dir, ["treedata", "treedata.orig"])))
end

@memoize function CosmoReaderBase.get_tree(sim::GadgetSimulation, manager::LHaloTreeManager; verbose=false)
    dir = sim.dir
    if isdir(joinpath(dir, "treedata"))
        dir = joinpath(dir, "treedata")
    elseif isdir(joinpath(dir, "treedata.orig"))
        dir = joinpath(dir, "treedata.orig")
    else
        error("No tree available")
    end
    filename = readdir(dir; sort=false)[1]
    filenamebase = split(filename, ".")[1]
    gadget_tree = read_tree(joinpath(dir, filenamebase * ".0"); global_indices=false, verbose)
    return GadgetMergerTree(sim, gadget_tree)
end


"""
    struct PoorMansTreeManager <: AbstractMergerTreeManager
        padding::Int32
    end

Struct that provides the PoorMansTree.

# Fields
- `padding::Int32`: the length of the snapshot number of the saved files, usually 3

This is not exported.
"""
struct PoorMansTreeManager <: AbstractMergerTreeManager
    padding::Int32
end

function CosmoReaderBase.has_tree(sim::GadgetSimulation, manager::PoorMansTreeManager)
    zeropadded = '0'^manager.padding
    cachedir = CosmoReaderBase.get_config(sim).cache.dir
    return isfile(joinpath(cachedir, "poormanstree"))
end

@memoize function CosmoReaderBase.get_tree(sim::GadgetSimulation, manager::PoorMansTreeManager; kwargs...)
    @assert CosmoReaderBase.has_tree(sim, manager) "There is no Poor Man's Tree available!"

    cachedir = CosmoReaderBase.get_config(sim).cache.dir
    return PoorMansTree(sim, cachedir, manager.padding)
end


"""
    struct LHaloOrPoorMansTreeManager <: AbstractMergerTreeManager
        lhalo_manager::LHaloTreeManager
        poormans_manager::PoorMansTreeManager
    end

Struct that provides both the PoorMansTree and the LHaloTree.

Both [`CosmoReaderBase.has_tree`](@ref) and [`CosmoReaderBase.get_tree`](@ref) take a keyword argument `type`:
- `type=nothing`: if `nothing`, checks if PoorMansTree exists, else uses LHaloTree. The user
  can pass `type=:poormanstree` or `type=:lhalotree` to force one of the two.

Note that this keyword argument can be passed to any of the tree traversal methods.

Convenience constructor: `LHaloOrPoorMansTreeManager(tree_config::PropertyConfig{Symbol}, padding::Integer)`

This is not exported.
"""
struct LHaloOrPoorMansTreeManager <: AbstractMergerTreeManager
    lhalo_manager::LHaloTreeManager
    poormans_manager::PoorMansTreeManager
end

function LHaloOrPoorMansTreeManager(tree_config::PropertyConfig{Symbol}, padding::Integer)
    LHaloOrPoorMansTreeManager(LHaloTreeManager(tree_config), PoorMansTreeManager(padding))
end

function CosmoReaderBase.has_tree(sim::GadgetSimulation, manager::LHaloOrPoorMansTreeManager; type=nothing)
    if isnothing(type)
        CosmoReaderBase.has_tree(sim, manager.lhalo_manager) ||
            CosmoReaderBase.has_tree(sim, manager.poormans_manager)
    elseif type === :poormanstree
        CosmoReaderBase.has_tree(sim, manager.poormans_manager)
    elseif type === :lhalotree
        CosmoReaderBase.has_tree(sim, manager.lhalo_manager)
    end
end

function CosmoReaderBase.get_tree(
    sim::GadgetSimulation,
    manager::LHaloOrPoorMansTreeManager;
    type=nothing,
    kwargs...,
)
    if isnothing(type) && CosmoReaderBase.has_tree(sim, manager.poormans_manager)
        type = :poormanstree
    elseif isnothing(type)
        type = :lhalotree
    end

    if type === :poormanstree
        CosmoReaderBase.get_tree(sim, manager.poormans_manager; kwargs...)
    elseif type === :lhalotree
        CosmoReaderBase.get_tree(sim, manager.lhalo_manager; kwargs...)
    end
end

end # module
