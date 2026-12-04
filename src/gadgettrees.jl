module GadgetReaderTrees

using ..GadgetReader:
    GadgetSimulation, GadgetSnapshot, get_haloid, _get_subhalo, _get_subhalo_id, _get_snapparams

using CosmoReaderBase:
    CosmoReaderBase, AbstractMergerTree, AbstractSimulationMergerTreeNode, SimulationMergerTreeNode
using CosmoReaderBase: Subhalo, get_simulation, get_snapshot, get_snapshotid
using CosmoReaderBase.ConfigManager: PropertyConfig
using GadgetIO: HaloID, read_subfind_header
using LHaloTreeReader: LHaloTreeReader, LHaloTree

"""
    struct GadgetMergerTree{T<:LHaloTree,D} <: AbstractMergerTree{GadgetSimulation{D}}
        simulation::GadgetSimulation{D}
        lhalotree::T
        tree_config::PropertyConfig{Symbol}
    end

Merger tree of a simulation, read from the output of `L-HaloTree` with
[LHaloTreeReader](https://github.com/lucasvalenzuela/LHaloTreeReader.jl).

Its nodes are [`GadgetMergerTreeNode`](@ref)s. `tree_config` names the fields of the halo data of the nodes (see
`LHaloTreeReader.LHaloNodeData`) and gives their units.
"""
struct GadgetMergerTree{T<:LHaloTree,D} <: AbstractMergerTree{GadgetSimulation{D}}
    simulation::GadgetSimulation{D}
    lhalotree::T
    tree_config::PropertyConfig{Symbol}
end

"""
    GadgetMergerTreeNode

Node of a [`GadgetMergerTree`](@ref): a `CosmoReaderBase.SimulationMergerTreeNode` that wraps an
`LHaloTreeReader.LHaloNode` of the tree.

The node identifies its subhalo by the number of the file of the subfind output and the 0-based index of the
subhalo in that file, `filenr` and `subhalo_index`.
"""
const GadgetMergerTreeNode = SimulationMergerTreeNode{<:GadgetMergerTree}

function Base.show(io::IO, ::MIME"text/plain", t::GadgetMergerTree)
    printstyled(io, "Merger Tree"; bold=true)
    sim = get_simulation(t)
    println(io, " of ", CosmoReaderBase.get_name(sim))

    print(io, " ", length(t.lhalotree), " halo nodes")
end

# The halo data of the wrapped node, whose fields are the properties of the node.
_data(h::GadgetMergerTreeNode) = getfield(h.node, :tree).halos[getfield(h.node, :index)]

CosmoReaderBase.get_snapshotid(h::GadgetMergerTreeNode) = Int(_data(h).snapnum)

CosmoReaderBase.tree_subhalo_identifier_columns(::GadgetMergerTree) = (:filenr, :subhalo_index)

function CosmoReaderBase.get_tree_subhalo_identifiers(h::GadgetMergerTreeNode)
    data = _data(h)
    return (; filenr=Int(data.filenr), subhalo_index=Int(data.subhalo_index))
end

function CosmoReaderBase.get_tree_subhalo_identifiers(
    tree::GadgetMergerTree,
    subhalo::Subhalo{<:GadgetSnapshot},
)
    _check_simulation(tree, get_snapshot(subhalo))
    haloid = get_haloid(subhalo)
    return (; filenr=haloid.file, subhalo_index=haloid.id - 1)
end

function CosmoReaderBase.get_subhalo(
    tree::GadgetMergerTree,
    snapshot::GadgetSnapshot,
    identifiers::NamedTuple,
)
    _check_simulation(tree, snapshot)
    filenr = identifiers.filenr
    index = identifiers.subhalo_index
    h = read_subfind_header(snapshot)
    0 <= filenr < h.num_files || throw(
        ArgumentError(
            "file number $filenr is outside of the $(h.num_files) subfind files of snapshot $(snapshot.id)",
        ),
    )
    index >= 0 || throw(ArgumentError("subhalo index $index in file $filenr is negative"))
    haloid = HaloID(filenr, index + 1)
    subhalo = _get_subhalo(haloid, snapshot)
    # the 0-based ID of the first subhalo of the next file, or the number of subhalos for the last file
    nextstart = filenr == h.num_files - 1 ? h.totsubhalos : _get_subhalo_id(HaloID(filenr + 1, 1), snapshot)
    CosmoReaderBase.get_id(subhalo) < nextstart || throw(
        ArgumentError(
            "subhalo index $index is beyond the subhalos of subfind file $filenr of snapshot $(snapshot.id)",
        ),
    )
    return subhalo
end

function _check_simulation(tree::GadgetMergerTree, snapshot::GadgetSnapshot)
    get_simulation(snapshot) == get_simulation(tree) ||
        throw(ArgumentError("the snapshot is not a snapshot of the simulation of the merger tree"))
    return nothing
end

function CosmoReaderBase.get_tree_node(tree::GadgetMergerTree, subhalo::Subhalo{<:GadgetSnapshot})
    snapshot = get_snapshot(subhalo)
    _check_simulation(tree, snapshot)
    node = LHaloTreeReader.get_halonode(tree.lhalotree, get_snapshotid(snapshot), get_haloid(subhalo))
    return SimulationMergerTreeNode(tree, node)
end

# The field of the halo data of the nodes that holds the property, or `nothing` if there is none.
function _field(tree::GadgetMergerTree{LHaloTree{H}}, prop::Symbol) where {H}
    field = get(tree.tree_config, prop, nothing)
    return isnothing(field) || !hasfield(H, field) ? nothing : field
end

function _checked_field(tree::GadgetMergerTree, prop::Symbol)
    field = _field(tree, prop)
    isnothing(field) && throw(ArgumentError("the nodes of the merger tree have no property :$prop"))
    return field
end

CosmoReaderBase.has_prop(h::GadgetMergerTreeNode, prop::Symbol) = !isnothing(_field(h.tree, prop))

CosmoReaderBase.read_prop_simunits(h::GadgetMergerTreeNode, prop::Symbol) =
    getfield(_data(h), _checked_field(h.tree, prop))

function CosmoReaderBase.read_prop_simunits(halonodes::AbstractVector{<:GadgetMergerTreeNode}, prop::Symbol)
    isempty(halonodes) &&
        throw(ArgumentError("the values of no nodes cannot be read, since their type depends on the nodes"))
    tree = first(halonodes).tree
    # nodes of different merger trees can name their properties differently
    all(h -> h.tree === tree, halonodes) || return invoke(
        CosmoReaderBase.read_prop_simunits,
        Tuple{AbstractVector{<:AbstractSimulationMergerTreeNode},Any},
        halonodes,
        prop,
    )
    return _read_field(halonodes, Val(_checked_field(tree, prop)))
end

function _read_field(halonodes, ::Val{F}) where {F}
    vals = map(h -> getfield(_data(h), F), halonodes)
    # vector properties are stored as `SVector`s
    return eltype(vals) <: AbstractVector ? stack(vals) : vals
end

function CosmoReaderBase.convert_halonode_prop(
    val,
    prop,
    tree::GadgetMergerTree,
    snapshotid;
    units::Symbol,
    unitful::Bool,
)
    units === :sim && return val
    snapparams = _get_snapparams(get_simulation(tree), snapshotid)
    tree_config = tree.tree_config
    propexp = tree_config.dist_exponents
    return CosmoReaderBase.convert_sim_to(val, prop, tree_config.units, snapparams; propexp, units, unitful)
end

end # module
