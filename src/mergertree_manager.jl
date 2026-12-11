"""
    LHaloTreeManager(tree_config::PropertyConfig{Symbol}; dir=nothing)

Manager of the merger tree of a simulation in the output of L-HaloTree, which is read with
[LHaloTreeReader](https://github.com/lucasvalenzuela/LHaloTreeReader.jl).

`tree_config` names the fields of the halo data of the nodes and gives their units. The tree files
`trees_<snapnum>.<filenr>` are in the directory `dir`, which is relative to the directory of the simulation unless
it is an absolute path. For `dir=nothing`, they are in `treedata` or, if that does not exist, in `treedata.orig` in
the directory of the simulation.

# Examples
```jldoctest
julia> manager = GadgetReader.LHaloTreeManager(GadgetReader.default_tree_config(); dir="treedata");

julia> has_tree(sim, manager)
true
```
"""
struct LHaloTreeManager <: AbstractMergerTreeManager
    tree_config::PropertyConfig{Symbol}
    dir::Union{Nothing,String}
end

LHaloTreeManager(tree_config::PropertyConfig{Symbol}; dir=nothing) = LHaloTreeManager(tree_config, dir)

# The managers are copied with their configs by `copy(::GadgetReaderConfig)`.
_copy_manager(manager::AbstractMergerTreeManager) = manager
_copy_manager(manager::LHaloTreeManager) = LHaloTreeManager(copy(manager.tree_config), manager.dir)

# The directory of the merger tree files of the simulation, or `nothing` if there is none.
function _treedir(sim::GadgetSimulation, manager::LHaloTreeManager)
    if isnothing(manager.dir)
        for name in ("treedata", "treedata.orig")
            dir = joinpath(sim.dir, name)
            isdir(dir) && return dir
        end
        return nothing
    end
    dir = joinpath(sim.dir, manager.dir)
    return isdir(dir) ? dir : nothing
end

_tree_files(dir) = filter(contains(r"^trees_\d+\.\d+$"), readdir(dir)::Vector{String})

function CosmoReaderBase.has_tree(sim::GadgetSimulation, manager::LHaloTreeManager)
    dir = _treedir(sim, manager)
    return !isnothing(dir) && !isempty(_tree_files(dir))
end

# The merger tree of `key`, the manager or the manager and the kind of tree, in the cache of the simulation, which
# `read` reads if it is not cached yet, so that it is read once and all its nodes belong to the same tree object.
_cached_tree(read, sim::GadgetSimulation, key) = _cached!(read, _cache(sim).trees, key)

CosmoReaderBase.get_tree(sim::GadgetSimulation, manager::LHaloTreeManager; verbose=false) =
    _cached_tree(() -> _read_lhalotree(sim, manager; verbose), sim, manager)

function _read_lhalotree(sim::GadgetSimulation, manager::LHaloTreeManager; verbose)
    dir = _treedir(sim, manager)
    isnothing(dir) && throw(
        ArgumentError(
            "there is no merger tree directory " * (
                isnothing(manager.dir) ? "treedata or treedata.orig in $(sim.dir)" :
                joinpath(sim.dir, manager.dir)
            ),
        ),
    )
    files = _tree_files(dir)
    isempty(files) && throw(ArgumentError("there are no merger tree files trees_<snapnum>.<filenr> in $dir"))
    length(files) == 1 || throw(
        ArgumentError(
            "the merger tree in $dir is split over the files $(join(files, ", ")), " *
            "but only merger trees in a single file are supported",
        ),
    )
    lhalotree = read_tree(LHaloTree, joinpath(dir, only(files)); verbose)
    return GadgetMergerTree(sim, lhalotree, manager.tree_config)
end


"""
    PoorMansTreeManager(; dir=nothing, padding=3)

Manager of the Poor Man's Tree of a simulation, whose files are created by `PoorMansTrees.jl`.

The files of the tree are in the directory `dir`, which is relative to the directory of the simulation unless it is
an absolute path, or for `dir=nothing` in the directory `auxdir` of the config. The directory holds a file
`poormanstree`. `padding` is the number of digits of the snapshot IDs in the names of the files.

# Examples
```jldoctest
julia> manager = GadgetReader.PoorMansTreeManager(; dir="pmtcache");

julia> get_tree(sim, manager) isa GadgetReader.PoorMansTree
true
```
"""
struct PoorMansTreeManager <: AbstractMergerTreeManager
    dir::Union{Nothing,String}
    padding::Int
end

PoorMansTreeManager(; dir=nothing, padding=3) = PoorMansTreeManager(dir, padding)

# The directory of the Poor Man's Tree, or `nothing` if neither the manager nor the config has one.
function _poormansdir(sim::GadgetSimulation, manager::PoorMansTreeManager)
    isnothing(manager.dir) || return joinpath(sim.dir, manager.dir)
    return CosmoReaderBase.get_config(sim).auxdir
end

function CosmoReaderBase.has_tree(sim::GadgetSimulation, manager::PoorMansTreeManager)
    dir = _poormansdir(sim, manager)
    return !isnothing(dir) && isfile(joinpath(dir, "poormanstree"))
end

# `verbose` is accepted like for the other managers; the tree is not read from files when it is created.
function CosmoReaderBase.get_tree(sim::GadgetSimulation, manager::PoorMansTreeManager; verbose=false)
    return _cached_tree(sim, manager) do
        CosmoReaderBase.has_tree(sim, manager) || throw(
            ArgumentError(
                "there is no Poor Man's Tree, a file poormanstree, in " * (
                    isnothing(manager.dir) ? "the directory auxdir of the config" :
                    joinpath(sim.dir, manager.dir)
                ),
            ),
        )
        return PoorMansTree(sim, _poormansdir(sim, manager), manager.padding)
    end
end


"""
    LHaloOrPoorMansTreeManager(lhalo_manager::LHaloTreeManager, poormans_manager::PoorMansTreeManager)
    LHaloOrPoorMansTreeManager(tree_config::PropertyConfig{Symbol})

Manager of both the merger tree of L-HaloTree and the Poor Man's Tree. The second method uses the managers
`LHaloTreeManager(tree_config)` and `PoorMansTreeManager()`.

Both [`CosmoReaderBase.has_tree`](@ref) and [`CosmoReaderBase.get_tree`](@ref) take a keyword argument `type`:
`type=nothing` uses the Poor Man's Tree if it exists and else the tree of L-HaloTree, and `type=:poormanstree` or
`type=:lhalotree` uses that tree. This keyword argument can be passed to all the functions that traverse the tree.

# Examples
```jldoctest
julia> manager = GadgetReader.LHaloOrPoorMansTreeManager(GadgetReader.default_tree_config());

julia> get_tree(sim, manager; type=:lhalotree) isa GadgetReader.GadgetMergerTree
true
```
"""
struct LHaloOrPoorMansTreeManager <: AbstractMergerTreeManager
    lhalo_manager::LHaloTreeManager
    poormans_manager::PoorMansTreeManager
end

LHaloOrPoorMansTreeManager(tree_config::PropertyConfig{Symbol}) =
    LHaloOrPoorMansTreeManager(LHaloTreeManager(tree_config), PoorMansTreeManager())

_copy_manager(manager::LHaloOrPoorMansTreeManager) =
    LHaloOrPoorMansTreeManager(_copy_manager(manager.lhalo_manager), manager.poormans_manager)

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
