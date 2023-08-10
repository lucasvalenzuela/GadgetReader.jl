module GadgetReaderTrees

using ..GadgetReader

using CosmoReaderBase
using CosmoReaderBase: AbstractMergerTree, AbstractMergerTreeNode

using GadgetTrees
using GadgetTrees: GadgetHaloTree

"""
    struct GadgetMergerTree{H<:GadgetTrees.AbstractHaloNode,D} <: AbstractMergerTree{GadgetSimulation{D}}
        simulation::GadgetSimulation{D}
        gtree::GadgetHaloTree{H}
    end

Wrapper for the merger tree of a simulation.

The tree is an object from `GadgetTrees.jl`.
"""
struct GadgetMergerTree{H<:GadgetTrees.AbstractHaloNode,D} <: AbstractMergerTree{GadgetSimulation{D}}
    simulation::GadgetSimulation{D}
    gtree::GadgetHaloTree{H}
end

"""
    struct GadgetMergerTreeNode{H<:GadgetTrees.AbstractHaloNode,I,D} <: AbstractMergerTreeNode
        node::H
        treeind::I
        tree::GadgetMergerTree{H,D}
    end

Wrapper for a halo node of a merger tree.

Wraps the AbstractHaloNode struct from `GadgetTrees.jl`.
"""
struct GadgetMergerTreeNode{H<:GadgetTrees.AbstractHaloNode,I,D} <: AbstractMergerTreeNode
    node::H
    treeind::I
    tree::GadgetMergerTree{H,D}
end

function Base.show(io::IO, mime::MIME"text/plain", t::GadgetMergerTree)
    printstyled(io, "Merger Tree"; bold=true)
    sim = get_simulation(t)
    println(io, " of ", CosmoReaderBase.get_name(sim))

    print(io, " ", length(t.gtree.halos), " halo nodes")
end

function Base.show(io::IO, mime::MIME"text/plain", node::GadgetMergerTreeNode)
    printstyled(io, "Merger Tree Node"; bold=true)
    snapshot = get_snapshot(node)
    sim = get_simulation(snapshot)
    print(io, " at z = ", round(redshift(snapshot); sigdigits=4), " in ", CosmoReaderBase.get_name(sim))
end

CosmoReaderBase.get_snapshot(h::GadgetMergerTreeNode) = get_snapshot(h.tree.simulation, Int(h.node.snapnum))

CosmoReaderBase.has_prop(h::GadgetMergerTreeNode, prop) = hasproperty(h.node, prop)

function CosmoReaderBase.read_prop_simunits(h::GadgetMergerTreeNode, prop::Symbol)
    propfield = h.tree.simulation.config.mergertree_manager.tree_config[prop]
    return getproperty(h.node, propfield)
end

function CosmoReaderBase.convert_halonode_prop(
    val,
    prop::Symbol,
    h::GadgetMergerTreeNode;
    units=:physical,
    unitful=false,
)
    units === :sim && return val
    config = h.tree |> get_simulation |> CosmoReaderBase.get_config
    s = get_snapshot(h)
    snapparams = GadgetReader._get_snapparams(s)
    tree_config = config.mergertree_manager.tree_config
    propexp = tree_config.dist_exponents
    return CosmoReaderBase.convert_sim_to(
        val,
        prop,
        tree_config.units,
        snapparams;
        propexp,
        units,
        unitful,
    )
end

function CosmoReaderBase.get_subhalo(h::GadgetMergerTreeNode)
    haloid = get_haloid(h.node)
    snapshot = get_snapshot(h)
    return GadgetReader._get_subhalo(haloid, snapshot)
end

function CosmoReaderBase.get_tree_node(::Type{<:GadgetMergerTree}, h::Subhalo{<:GadgetSnapshot})
    tree = get_tree(h)
    snapshot = get_snapshot(h)

    node, treeind = get_halonode(tree.gtree, snapshot.id, GadgetReader.get_haloid(h))
    return GadgetMergerTreeNode(node, treeind, tree)
end

for (func1, func2) in [
    (:first_progenitor, :first_progenitor),
    (:descendant, :descendant),
    (:next_progenitor_sibling, :next_sibling),
    (:prev_progenitor_sibling, :prev_sibling),
    (:first_progenitor_sibling, :first_sibling),
]
    quote
        function CosmoReaderBase.$func1(h::GadgetMergerTreeNode)
            node = GadgetTrees.$func2(h.node, h.treeind, h.tree.gtree)
            isnothing(node) && return nothing
            return GadgetMergerTreeNode(node, h.treeind, h.tree)
        end
    end |> eval
end

for func in [
    :first_progenitors,
    :first_progenitors_and_self,
    :descendants,
    :descendants_and_self,
    :direct_progenitors,
    :progenitor_siblings,
]
    quote
        function CosmoReaderBase.$func(h::GadgetMergerTreeNode)
            f = let treeind = h.treeind, tree = h.tree
                node -> GadgetMergerTreeNode(node, treeind, tree)
            end
            return Iterators.map(f, GadgetTrees.$func(h.node, h.treeind, h.tree.gtree))
        end
    end |> eval
end


# more performant snapshot ID search
function CosmoReaderBase.first_progenitor_at(halo::GadgetMergerTreeNode; id)
    for prog in CosmoReaderBase.first_progenitors(halo)
        current_id = prog.node.snapnum 
        current_id < id && return nothing
        current_id == id && return prog
    end
    return nothing
end

# more performant snapshot ID search
function CosmoReaderBase.descendant_at(halo::GadgetMergerTreeNode; id)
    for desc in CosmoReaderBase.descendants(halo)
        current_id = desc.node.snapnum 
        current_id > id && return nothing
        current_id == id && return desc
    end
    return nothing
end



end # module
