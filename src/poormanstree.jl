"""
    struct PoorMansTree{S<:CosmoReaderBase.AbstractCosmoSimulation,D} <: AbstractMergerTree{S}
        simulation::S
        dir::D
        padding::Int
    end

Poor Man's Tree of a simulation: the merger tree of the subhalos in the files created by `PoorMansTrees.jl` in the
directory `dir`, whose names have snapshot IDs with `padding` digits.

Its nodes are [`PoorMansTreeNode`](@ref)s, which have no properties.
"""
struct PoorMansTree{S<:CosmoReaderBase.AbstractCosmoSimulation,D} <: AbstractMergerTree{S}
    simulation::S
    dir::D
    padding::Int
end

"""
    struct PoorMansTreeNode{T<:PoorMansTree} <: AbstractSimulationMergerTreeNode
        snap::Int
        id::Int
        tree::T
    end

Node of a [`PoorMansTree`](@ref): the subhalo with the ID `id` at the snapshot with the ID `snap`.

Two nodes are equal if their trees are identical (`===`) and they have the same snapshot and subhalo ID.
"""
struct PoorMansTreeNode{T<:PoorMansTree} <: AbstractSimulationMergerTreeNode
    snap::Int
    id::Int
    tree::T
end

function Base.show(io::IO, mime::MIME"text/plain", t::PoorMansTree)
    printstyled(io, "Poor Man's Merger Tree"; bold=true)
    sim = get_simulation(t)
    print(io, " of ", CosmoReaderBase.get_name(sim))
end

function Base.show(io::IO, mime::MIME"text/plain", node::PoorMansTreeNode)
    printstyled(io, "Poor Man's Merger Tree Node"; bold=true)
    snapshot = get_snapshot(node)
    sim = get_simulation(snapshot)
    print(io, " at z = ", round(redshift(snapshot); sigdigits=4), " in ", CosmoReaderBase.get_name(sim))
end

Base.:(==)(n1::PoorMansTreeNode, n2::PoorMansTreeNode) =
    n1.tree === n2.tree && n1.snap == n2.snap && n1.id == n2.id
# equal nodes have identical trees, so the hash leaves out the tree
Base.hash(n::PoorMansTreeNode, h::UInt) = hash(n.id, hash(n.snap, hash(:PoorMansTreeNode, h)))

CosmoReaderBase.get_snapshotid(h::PoorMansTreeNode) = h.snap

CosmoReaderBase.get_tree_subhalo_identifiers(h::PoorMansTreeNode) = (; subhaloid=h.id)

CosmoReaderBase.has_prop(::PoorMansTreeNode, prop) = false

_throw_no_props() = throw(ArgumentError("the nodes of a Poor Man's Tree have no properties"))

CosmoReaderBase.read_prop_simunits(::PoorMansTreeNode, prop) = _throw_no_props()

CosmoReaderBase.convert_halonode_prop(val, prop, ::PoorMansTree, snapshotid; units::Symbol, unitful::Bool) =
    _throw_no_props()

function CosmoReaderBase.get_tree_node(tree::PoorMansTree, h::Subhalo)
    snapshot = get_snapshot(h)
    get_simulation(snapshot) == tree.simulation ||
        throw(ArgumentError("the subhalo is not a subhalo of the simulation of the merger tree"))
    return PoorMansTreeNode(Int(get_snapshotid(snapshot)), Int(CosmoReaderBase.get_id(h)), tree)
end


_relation_file(dir, name, snap, padding) = joinpath(dir, "sub_$(name)_$(lpad(snap, padding, '0'))")

# The ID and snapshot ID of the related subhalo of the subhalo `isub` at the snapshot `snap`, which are -1 if there is
# none. The file holds the number of subhalos, their related IDs, and their related snapshot IDs as `Int32`s.
function _read_relation(tree::PoorMansTree, name, snap, isub)
    file = _relation_file(tree.dir, name, snap, tree.padding)
    isfile(file) || error("The file $file of the Poor Man's Tree does not exist")
    return open(file) do f
        nsub = read(f, Int32)
        0 <= isub < nsub || error("The subhalo $isub is not one of the $nsub subhalos in $file")
        skip(f, 4isub)
        id = read(f, Int32)
        skip(f, 4(nsub - 1))
        relsnap = read(f, Int32)
        return Int(id), Int(relsnap)
    end
end

function _related_node(h::PoorMansTreeNode, name)
    id, snap = _read_relation(h.tree, name, h.snap, h.id)
    id == -1 && return nothing
    return PoorMansTreeNode(snap, id, h.tree)
end

CosmoReaderBase.first_progenitor(h::PoorMansTreeNode) = _related_node(h, "firstprog")
CosmoReaderBase.descendant(h::PoorMansTreeNode) = _related_node(h, "desc")
CosmoReaderBase.next_progenitor_sibling(h::PoorMansTreeNode) = _related_node(h, "nextprog")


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
