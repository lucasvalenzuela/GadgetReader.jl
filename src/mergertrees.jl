"""
    CosmoReaderBase.has_tree(sim::GadgetSimulation, manager::AbstractMergerTreeManager)

Returns whether the manager finds a merger tree of the simulation. `has_tree(sim)` uses the manager of the config of
the simulation.

# Examples
```jldoctest
julia> has_tree(sim, GadgetReader.PoorMansTreeManager())
false
```
"""
CosmoReaderBase.has_tree(::GadgetSimulation, ::AbstractMergerTreeManager)

"""
    CosmoReaderBase.get_tree(sim::GadgetSimulation, manager::AbstractMergerTreeManager)

Returns the merger tree of the simulation that the manager finds. `get_tree(sim)` uses the manager of the config of
the simulation. The tree is read once for each manager and then taken from the cache of the simulation.

# Examples
```jldoctest
julia> manager = GadgetReader.LHaloTreeManager();

julia> get_tree(sim, manager) isa GadgetReader.LHaloMergerTree
true
```
"""
CosmoReaderBase.get_tree(::GadgetSimulation, ::AbstractMergerTreeManager)

CosmoReaderBase.has_tree(sim::GadgetSimulation; kwargs...) =
    has_tree(sim, CosmoReaderBase.get_config(sim).mergertree_manager; kwargs...)

CosmoReaderBase.get_tree(sim::GadgetSimulation; kwargs...) =
    get_tree(sim, CosmoReaderBase.get_config(sim).mergertree_manager; kwargs...)


# The merger tree of `key`, the manager or the manager and the kind of tree, in the cache of the simulation, which
# `read` reads if it is not cached yet, so that it is read once and all its nodes belong to the same tree object.
_cached_tree(read, sim::GadgetSimulation, key) = _cached!(read, _cache(sim).trees, key)


function CosmoReaderBase.has_tree(sim::GadgetSimulation, manager::LHaloOrPoorMansTreeManager; type=nothing)
    if isnothing(type)
        CosmoReaderBase.has_tree(sim, manager.lhalotree_manager) ||
            CosmoReaderBase.has_tree(sim, manager.poormanstree_manager)
    elseif type === :poormanstree
        CosmoReaderBase.has_tree(sim, manager.poormanstree_manager)
    elseif type === :lhalotree
        CosmoReaderBase.has_tree(sim, manager.lhalotree_manager)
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
            kind = CosmoReaderBase.has_tree(sim, manager.poormanstree_manager) ? :poormanstree : :lhalotree
        end
        if kind === :poormanstree
            CosmoReaderBase.get_tree(sim, manager.poormanstree_manager; kwargs...)
        elseif kind === :lhalotree
            CosmoReaderBase.get_tree(sim, manager.lhalotree_manager; kwargs...)
        else
            _throw_tree_type(type)
        end
    end
end
