"""
    abstract type AbstractMergerTreeManager end

Abstract type of the managers that find and read the merger trees of a [`GadgetSimulation`](@ref).

Subtypes implement the methods
- [`has_tree(sim::GadgetSimulation, manager)`](@ref CosmoReaderBase.has_tree(::GadgetSimulation, ::AbstractMergerTreeManager))
- [`get_tree(sim::GadgetSimulation, manager)`](@ref CosmoReaderBase.get_tree(::GadgetSimulation, ::AbstractMergerTreeManager))

The manager of a simulation is the field `mergertree_manager` of its [`GadgetReaderConfig`](@ref).

# Examples
```jldoctest
julia> GadgetReader.PoorMansTreeManager() isa GadgetReader.AbstractMergerTreeManager
true
```
"""
abstract type AbstractMergerTreeManager end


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
