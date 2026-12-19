"""
    abstract type AbstractMergerTreeManager end

Abstract type of the managers that find and read the merger trees of a [`GadgetSimulation`](@ref).

This type is not exported; it is accessible as `GadgetReader.AbstractMergerTreeManager`.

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
    LHaloTreeManager(; tree_config=nothing, dir=nothing)

Manager of the merger tree of a simulation in the output of L-HaloTree, which is read with
[LHaloTreeReader](https://github.com/lucasvalenzuela/LHaloTreeReader.jl).

This type is not exported; it is accessible as `GadgetReader.LHaloTreeManager`.

# Keyword arguments
- `tree_config::Union{Nothing,PropertyConfig{Symbol}}=nothing`: names the fields of the halo data of the nodes and
  gives their units, see [`default_tree_config`](@ref); for `tree_config=nothing`, the default tree config for the
  halo config of the simulation, `default_tree_config(config.halo_config)`, without the masses that the halo config
  does not have
- `dir=nothing`: the directory of the tree files `trees_<snapnum>.<filenr>`, which the manager holds as an absolute
  path; for `dir=nothing`, `treedata` or, if that does not exist, `treedata.orig` in the directory of the
  simulation

# Examples
```jldoctest
julia> manager = GadgetReader.LHaloTreeManager(; dir=joinpath(CosmoReaderBase.get_dir(sim), "treedata"));

julia> has_tree(sim, manager)
true
```
"""
struct LHaloTreeManager <: AbstractMergerTreeManager
    tree_config::Union{Nothing,PropertyConfig{Symbol}}
    dir::Union{Nothing,String}

    LHaloTreeManager(tree_config, dir) = new(tree_config, _abspath(dir, "the directory of the merger tree"))
end

LHaloTreeManager(; tree_config::Union{Nothing,PropertyConfig{Symbol}}=nothing, dir=nothing) =
    LHaloTreeManager(tree_config, dir)


"""
    PoorMansTreeManager(; dir=nothing, padding=nothing)

Manager of the Poor Man's Tree of a simulation, whose files are created by `PoorMansTrees.jl`.

This type is not exported; it is accessible as `GadgetReader.PoorMansTreeManager`.

The directory of the tree holds a file `poormanstree`.

# Keyword arguments
- `dir=nothing`: the directory of the files of the tree, which the manager holds as an absolute path; for
  `dir=nothing`, the directory `auxdir` of the config
- `padding::Union{Nothing,Int}=nothing`: the number of digits of the snapshot IDs in the names of the files; for
  `padding=nothing`, the one of the snapshot manager of the config, which then has to be a [`SnapshotManager`](@ref)

# Examples
```jldoctest
julia> manager = GadgetReader.PoorMansTreeManager(; dir=joinpath(CosmoReaderBase.get_dir(sim), "pmtcache"));

julia> get_tree(sim, manager) isa GadgetReader.PoorMansTree
true
```
"""
struct PoorMansTreeManager <: AbstractMergerTreeManager
    dir::Union{Nothing,String}
    padding::Union{Nothing,Int}

    function PoorMansTreeManager(dir, padding)
        isnothing(padding) ||
            padding >= 1 ||
            throw(ArgumentError("the padding of the snapshot IDs has to be positive, but is $padding"))
        return new(_abspath(dir, "the directory of the Poor Man's Tree"), padding)
    end
end

PoorMansTreeManager(; dir=nothing, padding::Union{Nothing,Integer}=nothing) =
    PoorMansTreeManager(dir, padding)


"""
    LHaloOrPoorMansTreeManager(; lhalotree_manager=LHaloTreeManager(), poormanstree_manager=PoorMansTreeManager())

Manager of both the merger tree of L-HaloTree and the Poor Man's Tree.

This type is not exported; it is accessible as `GadgetReader.LHaloOrPoorMansTreeManager`.

Both [`has_tree`](@ref CosmoReaderBase.has_tree(::GadgetSimulation, ::AbstractMergerTreeManager)) and
[`get_tree`](@ref CosmoReaderBase.get_tree(::GadgetSimulation, ::AbstractMergerTreeManager)) take a keyword argument
`type`: `type=nothing` uses the Poor Man's Tree if it exists and else the tree of L-HaloTree, and
`type=:poormanstree` or `type=:lhalotree` uses that tree. This keyword argument can be passed to all the functions
that traverse the tree. The tree that `type=nothing` uses is chosen when it is first needed and kept until
[`clear_cache!`](@ref).

# Keyword arguments
- `lhalotree_manager::LHaloTreeManager=LHaloTreeManager()`: the manager of the merger tree of L-HaloTree
- `poormanstree_manager::PoorMansTreeManager=PoorMansTreeManager()`: the manager of the Poor Man's Tree

# Examples
```jldoctest
julia> manager = GadgetReader.LHaloOrPoorMansTreeManager();

julia> has_tree(sim, manager; type=:lhalotree), has_tree(sim, manager; type=:poormanstree)
(true, false)
```
"""
struct LHaloOrPoorMansTreeManager <: AbstractMergerTreeManager
    lhalotree_manager::LHaloTreeManager
    poormanstree_manager::PoorMansTreeManager
end

LHaloOrPoorMansTreeManager(;
    lhalotree_manager::LHaloTreeManager=LHaloTreeManager(),
    poormanstree_manager::PoorMansTreeManager=PoorMansTreeManager(),
) = LHaloOrPoorMansTreeManager(lhalotree_manager, poormanstree_manager)

# The directories that the manager is given, which are not `nothing`.
_dirs(::AbstractMergerTreeManager) = String[]
_dirs(manager::LHaloTreeManager) = isnothing(manager.dir) ? String[] : [manager.dir]
_dirs(manager::PoorMansTreeManager) = isnothing(manager.dir) ? String[] : [manager.dir]
_dirs(manager::LHaloOrPoorMansTreeManager) =
    [_dirs(manager.lhalotree_manager); _dirs(manager.poormanstree_manager)]
