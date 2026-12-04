module PoorMansTrees

using CosmoReaderBase
using CosmoReaderBase: AbstractMergerTree, AbstractSimulationMergerTreeNode

"""
    struct PoorMansTree{S<:CosmoReaderBase.AbstractCosmoSimulation,D} <: AbstractMergerTree{S}
        simulation::S
        dir::D
        padding::Int32
    end

Tree provider for the poor man's merger tree created by `PoorMansTrees.jl`.
"""
struct PoorMansTree{S<:CosmoReaderBase.AbstractCosmoSimulation,D} <: AbstractMergerTree{S}
    simulation::S
    dir::D
    padding::Int32
end

"""
    struct PoorMansTreeNode{S<:CosmoReaderBase.AbstractCosmoSimulation,D,I1,I2} <: AbstractSimulationMergerTreeNode
        snap::I1
        id::I2
        tree::PoorMansTree{S,D}
    end

Simple representative of a subhalo in a given snapshot (similar to `Subhalo`) to be used in a
[`PoorMansTree`](@ref).
"""
struct PoorMansTreeNode{S<:CosmoReaderBase.AbstractCosmoSimulation,D,I1,I2} <: AbstractSimulationMergerTreeNode
    snap::I1
    id::I2
    tree::PoorMansTree{S,D}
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

function Base.:(==)(n1::PoorMansTreeNode, n2::PoorMansTreeNode)
    n1.snap == n2.snap && n1.id == n2.id #&& n1.tree == n2.tree # not comparing trees as there is no use case of comparing nodes of different trees
end

CosmoReaderBase.get_snapshot(h::PoorMansTreeNode) = get_snapshot(h.tree.simulation, h.snap)

CosmoReaderBase.has_prop(h::PoorMansTreeNode, prop) = false

function CosmoReaderBase.read_prop_simunits(h::PoorMansTreeNode, prop::Symbol)
    error("Properties are not available for Poor Man's Trees (why do you think it's called that?!)")
end

CosmoReaderBase.get_subhalo(h::PoorMansTreeNode) = Subhalo(get_snapshot(h), h.id)

function CosmoReaderBase.get_tree_node(tree::PoorMansTree, h::Subhalo)
    snap = get_snapshotid(get_snapshot(h))
    id = CosmoReaderBase.get_id(h)

    return PoorMansTreeNode(snap, id, tree)
end


function get_descendant_file(dir, snap; padding=3)
    snappad = lpad(snap, padding, '0')
    return joinpath(dir, "sub_desc_$snappad")
end

function get_first_progenitor_file(dir, snap; padding=3)
    snappad = lpad(snap, padding, '0')
    return joinpath(dir, "sub_firstprog_$snappad")
end

function get_next_progenitor_file(dir, snap; padding=3)
    snappad = lpad(snap, padding, '0')
    return joinpath(dir, "sub_nextprog_$snappad")
end

function get_id_and_snap(file, isub)
    isfile(file) || return Int32(-1), Int32(-1)
    f = open(file)
    slenhalos = read(f, Int32)
    skip(f, 4isub)
    id = read(f, Int32)
    skip(f, 4(slenhalos - 1))
    snap = read(f, Int32)
    close(f)
    return id, snap
end

function get_first_progenitor(dir, snap, id, padding)
    file = get_first_progenitor_file(dir, snap; padding)
    return get_id_and_snap(file, id)
end

function get_next_progenitor(dir, snap, id, padding)
    file = get_next_progenitor_file(dir, snap; padding)
    return get_id_and_snap(file, id)
end

function get_descendant(dir, snap, id, padding)
    file = get_descendant_file(dir, snap; padding)
    return get_id_and_snap(file, id)
end

function CosmoReaderBase.first_progenitor(h::PoorMansTreeNode)
    tree = h.tree
    id, snap = get_first_progenitor(tree.dir, h.snap, h.id, tree.padding)
    id == -1 && return nothing
    return PoorMansTreeNode(snap, id, tree)
end

function CosmoReaderBase.descendant(h::PoorMansTreeNode)
    tree = h.tree
    id, snap = get_descendant(tree.dir, h.snap, h.id, tree.padding)
    id == -1 && return nothing
    return PoorMansTreeNode(snap, id, tree)
end

function CosmoReaderBase.next_progenitor_sibling(h::PoorMansTreeNode)
    tree = h.tree
    id, snap = get_next_progenitor(tree.dir, h.snap, h.id, tree.padding)
    id == -1 && return nothing
    return PoorMansTreeNode(snap, id, tree)
end



end # module
