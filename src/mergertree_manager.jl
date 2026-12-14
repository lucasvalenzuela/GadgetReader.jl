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
    LHaloTreeManager(; tree_config=default_tree_config(), dir=nothing)

Manager of the merger tree of a simulation in the output of L-HaloTree, which is read with
[LHaloTreeReader](https://github.com/lucasvalenzuela/LHaloTreeReader.jl).

This type is not exported; it is accessible as `GadgetReader.LHaloTreeManager`.

# Keyword arguments
- `tree_config::PropertyConfig{Symbol}=default_tree_config()`: names the fields of the halo data of the nodes and
  gives their units, see [`default_tree_config`](@ref)
- `dir=nothing`: the directory of the tree files `trees_<snapnum>.<filenr>`, which is relative to the directory of
  the simulation unless it is an absolute path; for `dir=nothing`, `treedata` or, if that does not exist,
  `treedata.orig` in the directory of the simulation

# Examples
```jldoctest
julia> manager = GadgetReader.LHaloTreeManager(; dir="treedata");

julia> has_tree(sim, manager)
true
```
"""
struct LHaloTreeManager <: AbstractMergerTreeManager
    tree_config::PropertyConfig{Symbol}
    dir::Union{Nothing,String}
end

LHaloTreeManager(; tree_config=default_tree_config(), dir=nothing) = LHaloTreeManager(tree_config, dir)


"""
    PoorMansTreeManager(; dir=nothing, padding=nothing)

Manager of the Poor Man's Tree of a simulation, whose files are created by `PoorMansTrees.jl`.

This type is not exported; it is accessible as `GadgetReader.PoorMansTreeManager`.

The directory of the tree holds a file `poormanstree`.

# Keyword arguments
- `dir=nothing`: the directory of the files of the tree, which is relative to the directory of the simulation unless
  it is an absolute path; for `dir=nothing`, the directory `auxdir` of the config
- `padding::Union{Nothing,Int}=nothing`: the number of digits of the snapshot IDs in the names of the files; for
  `padding=nothing`, the one of the [`SnapshotManager`](@ref) of the config

# Examples
```jldoctest
julia> manager = GadgetReader.PoorMansTreeManager(; dir="pmtcache");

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
        return new(dir, padding)
    end
end

PoorMansTreeManager(; dir=nothing, padding=nothing) = PoorMansTreeManager(dir, padding)


"""
    LHaloOrPoorMansTreeManager(; lhalotree_manager=LHaloTreeManager(), poormanstree_manager=PoorMansTreeManager())

Manager of both the merger tree of L-HaloTree and the Poor Man's Tree.

This type is not exported; it is accessible as `GadgetReader.LHaloOrPoorMansTreeManager`.

Both [`CosmoReaderBase.has_tree`](@ref) and [`CosmoReaderBase.get_tree`](@ref) take a keyword argument `type`:
`type=nothing` uses the Poor Man's Tree if it exists and else the tree of L-HaloTree, and `type=:poormanstree` or
`type=:lhalotree` uses that tree. This keyword argument can be passed to all the functions that traverse the tree.

# Keyword arguments
- `lhalotree_manager::LHaloTreeManager=LHaloTreeManager()`: the manager of the merger tree of L-HaloTree
- `poormanstree_manager::PoorMansTreeManager=PoorMansTreeManager()`: the manager of the Poor Man's Tree

# Examples
```jldoctest
julia> manager = GadgetReader.LHaloOrPoorMansTreeManager();

julia> get_tree(sim, manager; type=:lhalotree) isa GadgetReader.LHaloMergerTree
true
```
"""
struct LHaloOrPoorMansTreeManager <: AbstractMergerTreeManager
    lhalotree_manager::LHaloTreeManager
    poormanstree_manager::PoorMansTreeManager
end

LHaloOrPoorMansTreeManager(;
    lhalotree_manager=LHaloTreeManager(),
    poormanstree_manager=PoorMansTreeManager(),
) = LHaloOrPoorMansTreeManager(lhalotree_manager, poormanstree_manager)
