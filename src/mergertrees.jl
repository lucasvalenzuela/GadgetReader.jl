"""
    CosmoReaderBase.has_tree(sim::GadgetSimulation, manager::AbstractMergerTreeManager)

Returns whether the manager finds a merger tree of the simulation. `has_tree(sim)` uses the manager of the config of
the simulation.

# Keyword arguments
- `type=nothing`: the tree that is looked for, `nothing` for any tree, `:poormanstree`, or `:lhalotree`; the
  [`LHaloTreeManager`](@ref) and [`PoorMansTreeManager`](@ref) have only trees of their own type, so for them a type
  that is not their own gives `false`, and [`LHaloOrPoorMansTreeManager`](@ref) has both, for which `nothing` looks
  for the Poor Man's Tree first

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
the simulation. The files of the tree are read once and then taken from the cache of the simulation, also for other
manager objects with the same directory of the tree.

# Keyword arguments
- `verbose::Bool=false`: whether LHaloTreeReader prints what it reads, for the merger tree of L-HaloTree
- `type=nothing`: the tree that is returned, `:poormanstree` or `:lhalotree`; the [`LHaloTreeManager`](@ref) and
  [`PoorMansTreeManager`](@ref) have only trees of their own type, and for an
  [`LHaloOrPoorMansTreeManager`](@ref), `nothing` returns the Poor Man's Tree if it exists and otherwise the tree of
  L-HaloTree, which is chosen once and kept until [`clear_cache!`](@ref)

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


# The value of `key` in the cache of the trees of the simulation, which `read` reads if it is not cached yet. The keys
# are tuples of a Symbol and values that are equal for equal managers, so that new manager objects find the cached
# values: `(:lhalotree, dir)` for the LHaloTree in the directory `dir`, `(:lhalotreedir, dir)` for the directory of
# the tree of an `LHaloTreeManager` with the field `dir`, `(:treeconfig, nothing)` for the default tree config of an
# `LHaloTreeManager`, `(:poormanstree, manager)` for the tree of a `PoorMansTreeManager`, and `(:kind, manager)` for
# the kind of tree that an `LHaloOrPoorMansTreeManager` chooses for `type=nothing`.
_cached_tree(read, sim::GadgetSimulation, key::Tuple{Symbol,Any}) = _cached!(read, _cache(sim).trees, key)

# The properties of the nodes of all merger trees are given as Symbols.
_check_node_prop(prop) =
    prop isa Symbol ||
    throw(ArgumentError("the properties of the nodes are given as Symbols, but $(repr(prop)) is not one"))


function CosmoReaderBase.has_tree(sim::GadgetSimulation, manager::LHaloOrPoorMansTreeManager; type=nothing)
    if isnothing(type)
        # the Poor Man's Tree is looked for first, as by get_tree
        CosmoReaderBase.has_tree(sim, manager.poormanstree_manager) ||
            CosmoReaderBase.has_tree(sim, manager.lhalotree_manager)
    elseif type === :poormanstree
        CosmoReaderBase.has_tree(sim, manager.poormanstree_manager)
    elseif type === :lhalotree
        CosmoReaderBase.has_tree(sim, manager.lhalotree_manager)
    else
        _throw_tree_type(type)
    end
end

# Whether `type` is `nothing` or the type of tree `own` of the manager; throws for a type that no manager has.
function _tree_type_matches(own::Symbol, type)
    isnothing(type) && return true
    type in (:lhalotree, :poormanstree) || _throw_tree_type(type)
    return type === own
end

# Throws unless `type` is `nothing` or the type of tree `own` of the manager.
function _check_tree_type(manager::AbstractMergerTreeManager, own::Symbol, type)
    _tree_type_matches(own, type) && return nothing
    throw(
        ArgumentError(
            "the merger tree manager is a $(nameof(typeof(manager))), which has no trees of type $(repr(type))",
        ),
    )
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
    # `type=nothing` chooses the kind of tree once, when one of the trees exists
    kind = type
    if isnothing(kind)
        kind = _cached_tree(sim, (:kind, manager)) do
            CosmoReaderBase.has_tree(sim, manager.poormanstree_manager) && return :poormanstree
            CosmoReaderBase.has_tree(sim, manager.lhalotree_manager) && return :lhalotree
            # the L-HaloTree manager throws with the directories that it looks in
            return CosmoReaderBase.get_tree(sim, manager.lhalotree_manager)
        end
    end
    if kind === :poormanstree
        return CosmoReaderBase.get_tree(sim, manager.poormanstree_manager; kwargs...)
    elseif kind === :lhalotree
        return CosmoReaderBase.get_tree(sim, manager.lhalotree_manager; kwargs...)
    else
        _throw_tree_type(type)
    end
end
