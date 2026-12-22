"""
    struct PoorMansTree <: AbstractMergerTree{GadgetSimulation}
        simulation::GadgetSimulation
        dir::String
        padding::Int
        lastsnapshotid::Int
    end

Poor Man's Tree of a simulation: the merger tree of the subhalos in the files created by `PoorMansTrees.jl` in the
directory `dir`, whose names have snapshot IDs with `padding` digits. `lastsnapshotid` is the ID of the last snapshot
of the tree, whose subhalos have no descendants.

This type is not exported; it is accessible as `GadgetReader.PoorMansTree`.

Its nodes are [`PoorMansTreeNode`](@ref)s, which have no properties.
"""
struct PoorMansTree <: AbstractMergerTree{GadgetSimulation}
    simulation::GadgetSimulation
    dir::String
    padding::Int
    lastsnapshotid::Int
end

"""
    struct PoorMansTreeNode <: AbstractSimulationMergerTreeNode
        snapshotid::Int
        subhaloid::Int
        tree::PoorMansTree
    end

Node of a [`PoorMansTree`](@ref): the subhalo with the 0-based ID `subhaloid` at the snapshot with the ID
`snapshotid`.

This type is not exported; it is accessible as `GadgetReader.PoorMansTreeNode`.

Two nodes are equal if their trees are identical (`===`) and they have the same snapshot and subhalo ID.
"""
struct PoorMansTreeNode <: AbstractSimulationMergerTreeNode
    snapshotid::Int
    subhaloid::Int
    tree::PoorMansTree
end

# The compact forms, e.g., in collections and error messages, leave out the simulation.
Base.show(io::IO, t::PoorMansTree) =
    print(io, "Poor Man's Merger Tree of ", CosmoReaderBase.get_name(t.simulation))
Base.show(io::IO, node::PoorMansTreeNode) =
    print(io, "PoorMansTreeNode(snapshot ", node.snapshotid, ", subhalo ", node.subhaloid, ")")

function Base.show(io::IO, mime::MIME"text/plain", t::PoorMansTree)
    printstyled(io, "Poor Man's Merger Tree"; bold=true)
    sim = get_simulation(t)
    print(io, " of ", CosmoReaderBase.get_name(sim))
end

function Base.show(io::IO, mime::MIME"text/plain", node::PoorMansTreeNode)
    printstyled(io, "Poor Man's Merger Tree Node"; bold=true)
    snapshot = get_snapshot(node)
    sim = get_simulation(snapshot)
    if CosmoReaderBase.is_cosmological(sim)
        print(io, " at z = ", round(redshift(snapshot); sigdigits=4))
    else
        t = simulation_time(snapshot; unitful=true)
        print(io, " at t = ", round(ustrip(t); sigdigits=4) * unit(t))
    end
    print(io, " in ", CosmoReaderBase.get_name(sim))
end

Base.:(==)(n1::PoorMansTreeNode, n2::PoorMansTreeNode) =
    n1.tree === n2.tree && n1.snapshotid == n2.snapshotid && n1.subhaloid == n2.subhaloid
# equal nodes have identical trees, so the hash leaves out the tree
Base.hash(n::PoorMansTreeNode, h::UInt) = hash(n.subhaloid, hash(n.snapshotid, hash(:PoorMansTreeNode, h)))

CosmoReaderBase.get_snapshotid(h::PoorMansTreeNode) = h.snapshotid

CosmoReaderBase.get_tree_subhalo_identifiers(h::PoorMansTreeNode) = (; subhaloid=h.subhaloid)

CosmoReaderBase.has_prop(::PoorMansTreeNode, prop) = false

_throw_no_props() = throw(ArgumentError("the nodes of a Poor Man's Tree have no properties"))

CosmoReaderBase.read_prop_simunits(::PoorMansTreeNode, prop) = (_check_node_prop(prop); _throw_no_props())

CosmoReaderBase.convert_halonode_prop(val, prop, ::PoorMansTree, snapshotid; units::Symbol, unitful::Bool) =
    _throw_no_props()

function CosmoReaderBase.get_tree_node(tree::PoorMansTree, h::Subhalo)
    snapshot = get_snapshot(h)
    get_simulation(snapshot) == tree.simulation ||
        throw(ArgumentError("the subhalo is not a subhalo of the simulation of the merger tree"))
    return PoorMansTreeNode(Int(get_snapshotid(snapshot)), Int(CosmoReaderBase.get_id(h)), tree)
end


# The relations `name` of the subhalos at the snapshot `snapshotid`: the number of subhalos, followed by the IDs and
# then the snapshot IDs of their related subhalos, which are -1 if there is none, as `Int32`s. The file is mapped into
# memory once and then taken from the cache of the simulation.
function _relations(tree::PoorMansTree, name, snapshotid)
    file = _relation_file(tree, name, snapshotid)
    return _cached!(() -> _map_relation_file(file), _cache(tree.simulation).poormanstreefiles, file)
end

_relation_file(tree::PoorMansTree, name, snapshotid) =
    joinpath(tree.dir, "sub_$(name)_$(lpad(snapshotid, tree.padding, '0'))")

# The ID of the last snapshot of the Poor Man's Tree in `dir`, the largest one of the files of the first progenitors,
# which the tree has for every snapshot.
function _last_tree_snapshotid(dir, padding)
    pattern = Regex("^sub_firstprog_(\\d{$padding,})\$")
    ids =
        [parse(Int, m[1]::AbstractString) for m in (match(pattern, f) for f in readdir(dir)) if !isnothing(m)]
    isempty(ids) &&
        throw(ArgumentError("the Poor Man's Tree in $dir has no files sub_firstprog of first progenitors"))
    return maximum(ids)
end

function _map_relation_file(file)
    isfile(file) || throw(ArgumentError("the file $file of the Poor Man's Tree does not exist"))
    relations = open(io -> Mmap.mmap(io, Vector{Int32}, filesize(file) ÷ 4), file)
    nsub = isempty(relations) ? -1 : Int(first(relations))
    length(relations) == 1 + 2nsub || throw(
        ArgumentError(
            "the file $file of the Poor Man's Tree does not hold the relations of its number of subhalos",
        ),
    )
    return relations
end

function _related_node(h::PoorMansTreeNode, name)
    relations = _relations(h.tree, name, h.snapshotid)
    nsub = Int(first(relations))
    0 <= h.subhaloid < nsub || throw(
        ArgumentError(
            "the subhalo $(h.subhaloid) is not one of the $nsub subhalos of snapshot $(h.snapshotid) in the Poor " *
            "Man's Tree",
        ),
    )
    id = Int(relations[2 + h.subhaloid])
    snapshotid = Int(relations[2 + nsub + h.subhaloid])
    id == -1 && return nothing
    return PoorMansTreeNode(snapshotid, id, h.tree)
end

CosmoReaderBase.first_progenitor(h::PoorMansTreeNode) = _related_node(h, "firstprog")
# Gadget writes no descendants for the last snapshot, so the tree has no file sub_desc for it.
function CosmoReaderBase.descendant(h::PoorMansTreeNode)
    h.snapshotid == h.tree.lastsnapshotid &&
        !isfile(_relation_file(h.tree, "desc", h.snapshotid)) &&
        return nothing
    return _related_node(h, "desc")
end
CosmoReaderBase.next_progenitor_sibling(h::PoorMansTreeNode) = _related_node(h, "nextprog")


# The directory of the Poor Man's Tree, or `nothing` if neither the manager nor the config has one.
function _poormansdir(sim::GadgetSimulation, manager::PoorMansTreeManager)
    isnothing(manager.dir) || return manager.dir
    return _auxdir(sim)
end

function CosmoReaderBase.has_tree(sim::GadgetSimulation, manager::PoorMansTreeManager; type=nothing)
    _tree_type_matches(:poormanstree, type) || return false
    dir = _poormansdir(sim, manager)
    return !isnothing(dir) && isfile(joinpath(dir, "poormanstree"))
end

# `verbose` and `type` are accepted like for the other managers; the tree is not read from files when it is created.
function CosmoReaderBase.get_tree(
    sim::GadgetSimulation,
    manager::PoorMansTreeManager;
    verbose=false,
    type=nothing,
)
    _check_tree_type(manager, :poormanstree, type)
    return _cached_tree(sim, (:poormanstree, manager)) do
        dir = _poormansdir(sim, manager)
        isnothing(dir) && throw(
            ArgumentError(
                "there is no directory of the Poor Man's Tree: neither the manager nor the config, with its auxdir, " *
                "has one",
            ),
        )
        CosmoReaderBase.has_tree(sim, manager) ||
            throw(ArgumentError("there is no Poor Man's Tree, a file poormanstree, in $dir"))
        config = CosmoReaderBase.get_config(sim)
        padding = manager.padding
        isnothing(padding) && (padding = _snapshot_padding(config.snapshot_manager))
        dir = dir::String
        return PoorMansTree(sim, dir, padding, _last_tree_snapshotid(dir, padding))
    end
end

_snapshot_padding(manager::SnapshotManager) = manager.padding
_snapshot_padding(::AbstractSnapshotManager) = throw(
    ArgumentError(
        "the padding of the snapshot IDs of the Poor Man's Tree is the one of the snapshot manager only for a " *
        "SnapshotManager; pass it to the PoorMansTreeManager",
    ),
)
