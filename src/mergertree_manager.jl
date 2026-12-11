module DefaultMergerTreeManager

import ..GadgetReader: GadgetSimulation, AbstractMergerTreeManager, _cached!
import ..GadgetReaderTrees: GadgetMergerTree
import ..PoorMansTrees: PoorMansTree
import CosmoReaderBase
using CosmoReaderBase.ConfigManager: PropertyConfig
using LHaloTreeReader: LHaloTree, read_tree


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

# The directory of the merger tree files of the simulation, or `nothing` if there is none.
function _treedir(sim::GadgetSimulation)
    for name in ("treedata", "treedata.orig")
        dir = joinpath(sim.dir, name)
        isdir(dir) && return dir
    end
    return nothing
end

_tree_files(dir) = filter(contains(r"^trees_\d+\.\d+$"), readdir(dir)::Vector{String})

function CosmoReaderBase.has_tree(sim::GadgetSimulation, ::LHaloTreeManager)
    dir = _treedir(sim)
    return !isnothing(dir) && !isempty(_tree_files(dir))
end

# The merger tree of `key`, the manager or the manager and the kind of tree, in the cache of the simulation, which
# `read` reads if it is not cached yet. The lock is held while the tree is read, so that it is read once and all its
# nodes belong to the same tree object.
function _cached_tree(read, sim::GadgetSimulation, key)
    cache = CosmoReaderBase.get_config(sim).cache
    return _cached!(read, cache, Val(:trees), key, cache.treelock)
end

CosmoReaderBase.get_tree(sim::GadgetSimulation, manager::LHaloTreeManager; verbose=false) =
    _cached_tree(() -> _read_lhalotree(sim, manager; verbose), sim, manager)

function _read_lhalotree(sim::GadgetSimulation, manager::LHaloTreeManager; verbose)
    dir = _treedir(sim)
    isnothing(dir) &&
        throw(ArgumentError("there is no merger tree directory treedata or treedata.orig in $(sim.dir)"))
    files = _tree_files(dir)
    isempty(files) && throw(ArgumentError("there are no merger tree files trees_<snapnum>.<filenr> in $dir"))
    length(files) == 1 || error(
        "The merger tree in $dir is split over the files $(join(files, ", ")), " *
        "but only merger trees in a single file are supported",
    )
    lhalotree = read_tree(LHaloTree, joinpath(dir, only(files)); verbose)
    return GadgetMergerTree(sim, lhalotree, manager.tree_config)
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

function CosmoReaderBase.has_tree(sim::GadgetSimulation, ::PoorMansTreeManager)
    cachedir = CosmoReaderBase.get_config(sim).cache.dir
    return !isnothing(cachedir) && isfile(joinpath(cachedir, "poormanstree"))
end

# `verbose` is accepted like for the other managers; the tree is not read from files when it is created.
function CosmoReaderBase.get_tree(sim::GadgetSimulation, manager::PoorMansTreeManager; verbose=false)
    return _cached_tree(sim, manager) do
        CosmoReaderBase.has_tree(sim, manager) ||
            throw(ArgumentError("there is no Poor Man's Tree in the cache directory of the simulation"))
        cachedir = CosmoReaderBase.get_config(sim).cache.dir
        return PoorMansTree(sim, cachedir, manager.padding)
    end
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
    else
        _throw_tree_type(type)
    end
end

_throw_tree_type(type) = throw(
    ArgumentError("the tree type has to be nothing, :poormanstree, or :lhalotree, but is $(repr(type))"),
)

function CosmoReaderBase.get_tree(
    sim::GadgetSimulation,
    manager::LHaloOrPoorMansTreeManager;
    type=nothing,
    kwargs...,
)
    # the tree is cached for each value of `type`, so that `type=nothing` chooses the kind of tree once
    return _cached_tree(sim, (manager, type)) do
        kind = type
        if isnothing(kind)
            kind = CosmoReaderBase.has_tree(sim, manager.poormans_manager) ? :poormanstree : :lhalotree
        end
        if kind === :poormanstree
            CosmoReaderBase.get_tree(sim, manager.poormans_manager; kwargs...)
        elseif kind === :lhalotree
            CosmoReaderBase.get_tree(sim, manager.lhalo_manager; kwargs...)
        else
            _throw_tree_type(type)
        end
    end
end

end # module
