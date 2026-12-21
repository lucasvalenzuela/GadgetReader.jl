"""
    struct LHaloMergerTree{T<:LHaloTree} <: AbstractMergerTree{GadgetSimulation}
        simulation::GadgetSimulation
        lhalotree::T
        tree_config::PropertyConfig{Symbol}
    end

Merger tree of a simulation, read from the output of L-HaloTree with
[LHaloTreeReader](https://github.com/lucasvalenzuela/LHaloTreeReader.jl).

This type is not exported; it is accessible as `GadgetReader.LHaloMergerTree`.

Its nodes are [`LHaloMergerTreeNode`](@ref)s. `tree_config` names the fields of the halo data of the nodes (see
`LHaloTreeReader.LHaloNodeData`) and gives their units, see [`default_tree_config`](@ref).
"""
struct LHaloMergerTree{T<:LHaloTree} <: AbstractMergerTree{GadgetSimulation}
    simulation::GadgetSimulation
    lhalotree::T
    tree_config::PropertyConfig{Symbol}
end

"""
    LHaloMergerTreeNode

Node of an [`LHaloMergerTree`](@ref): a `CosmoReaderBase.SimulationMergerTreeNode` that wraps an
`LHaloTreeReader.LHaloNode` of the tree.

This type is not exported; it is accessible as `GadgetReader.LHaloMergerTreeNode`.

The node identifies its subhalo by the number of the file of the subfind output and the 0-based index of the
subhalo in that file, `filenr` and `subhalo_index`, unlike `GadgetIO.HaloID`, whose index is 1-based.
"""
const LHaloMergerTreeNode = SimulationMergerTreeNode{<:LHaloMergerTree}

# The compact form, e.g., in collections and error messages, leaves out the simulation and the tree.
Base.show(io::IO, t::LHaloMergerTree) = print(io, "Merger Tree of ", CosmoReaderBase.get_name(t.simulation))

function Base.show(io::IO, ::MIME"text/plain", t::LHaloMergerTree)
    printstyled(io, "Merger Tree"; bold=true)
    sim = get_simulation(t)
    println(io, " of ", CosmoReaderBase.get_name(sim))

    print(io, " ", length(t.lhalotree), " halo nodes")
end

# The halo data of the wrapped node, whose fields are the properties of the node.
_data(h::LHaloMergerTreeNode) = getfield(h.node, :tree).halos[getfield(h.node, :index)]

CosmoReaderBase.get_snapshotid(h::LHaloMergerTreeNode) = Int(_data(h).snapnum)

CosmoReaderBase.tree_subhalo_identifier_columns(::LHaloMergerTree) = (:filenr, :subhalo_index)

function CosmoReaderBase.get_tree_subhalo_identifiers(h::LHaloMergerTreeNode)
    data = _data(h)
    return (; filenr=Int(data.filenr), subhalo_index=Int(data.subhalo_index))
end

function CosmoReaderBase.get_tree_subhalo_identifiers(
    tree::LHaloMergerTree,
    subhalo::Subhalo{<:GadgetSnapshot},
)
    _check_simulation(tree, get_snapshot(subhalo))
    haloid = get_haloid(subhalo)
    return (; filenr=haloid.file, subhalo_index=haloid.id - 1)
end

function CosmoReaderBase.get_subhalo(tree::LHaloMergerTree, snapshot::GadgetSnapshot, identifiers::NamedTuple)
    _check_simulation(tree, snapshot)
    return _get_subhalo(HaloID(identifiers.filenr, identifiers.subhalo_index + 1), snapshot)
end

function _check_simulation(tree::LHaloMergerTree, snapshot::GadgetSnapshot)
    get_simulation(snapshot) == get_simulation(tree) ||
        throw(ArgumentError("the snapshot is not a snapshot of the simulation of the merger tree"))
    return nothing
end

function CosmoReaderBase.get_tree_node(tree::LHaloMergerTree, subhalo::Subhalo{<:GadgetSnapshot})
    snapshot = get_snapshot(subhalo)
    _check_simulation(tree, snapshot)
    node = LHaloTreeReader.get_halonode(tree.lhalotree, get_snapshotid(snapshot), get_haloid(subhalo))
    return SimulationMergerTreeNode(tree, node)
end

# The field of the halo data of the nodes that holds the property, or `nothing` if there is none.
function _field(tree::LHaloMergerTree{LHaloTree{H}}, prop::Symbol) where {H}
    field = get(tree.tree_config, prop, nothing)
    return isnothing(field) || !hasfield(H, field) ? nothing : field
end

function _checked_field(tree::LHaloMergerTree, prop::Symbol)
    field = _field(tree, prop)
    isnothing(field) && throw(ArgumentError("the nodes of the merger tree have no property :$prop"))
    return field
end

# The properties are Symbols, so other values are no properties of the nodes.
CosmoReaderBase.has_prop(h::LHaloMergerTreeNode, prop) = prop isa Symbol && !isnothing(_field(h.tree, prop))

CosmoReaderBase.read_prop_simunits(h::LHaloMergerTreeNode, prop) =
    (_check_node_prop(prop); getfield(_data(h), _checked_field(h.tree, prop)))

function CosmoReaderBase.read_prop_simunits(halonodes::AbstractVector{<:LHaloMergerTreeNode}, prop)
    _check_node_prop(prop)
    isempty(halonodes) &&
        throw(ArgumentError("the values of no nodes cannot be read, since their type depends on the nodes"))
    tree = first(halonodes).tree
    all(h -> h.tree === tree, halonodes) ||
        throw(ArgumentError("the nodes have to be nodes of the same merger tree"))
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
    tree::LHaloMergerTree,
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


# The directory of the merger tree files of the simulation, or `nothing` if there is none.
function _treedir(sim::GadgetSimulation, manager::LHaloTreeManager)
    if isnothing(manager.dir)
        for name in ("treedata", "treedata.orig")
            dir = joinpath(sim.dir, name)
            isdir(dir) && return dir
        end
        return nothing
    end
    return isdir(manager.dir) ? manager.dir : nothing
end

_tree_files(dir) = filter(contains(r"^trees_\d+\.\d+$"), readdir(dir)::Vector{String})

function CosmoReaderBase.has_tree(sim::GadgetSimulation, manager::LHaloTreeManager; type=nothing)
    _tree_type_matches(:lhalotree, type) || return false
    dir = _treedir(sim, manager)
    return !isnothing(dir) && !isempty(_tree_files(dir))
end


# The LHaloTree is cached for its directory, so that managers with other tree configs or with the same directory
# given differently share it. The directory of the field `dir` of a manager and the default tree config are cached
# too, so that the tree is found without accessing the file system.
function CosmoReaderBase.get_tree(
    sim::GadgetSimulation,
    manager::LHaloTreeManager;
    verbose=false,
    type=nothing,
)
    _check_tree_type(manager, :lhalotree, type)
    # a directory that is not found throws, so that it is looked for again the next time
    dir = _cached_tree(sim, (:lhalotreedir, manager.dir)) do
        treedir = _treedir(sim, manager)
        _check_treedir(treedir, sim, manager)
        return treedir
    end
    lhalotree = _cached_tree(() -> _read_lhalotree(dir::String; verbose), sim, (:lhalotree, dir))
    tree_config = manager.tree_config
    if isnothing(tree_config)
        halo_config = CosmoReaderBase.get_config(sim).halo_config
        tree_config = _cached_tree(() -> _manager_tree_config(halo_config), sim, (:treeconfig, nothing))
    end
    return LHaloMergerTree(sim, lhalotree::LHaloTree, tree_config::PropertyConfig{Symbol})
end

function _check_treedir(dir, sim::GadgetSimulation, manager::LHaloTreeManager)
    isnothing(dir) && throw(
        ArgumentError(
            "there is no merger tree directory " *
            (isnothing(manager.dir) ? "treedata or treedata.orig in $(sim.dir)" : manager.dir),
        ),
    )
    return nothing
end

function _read_lhalotree(dir::String; verbose)
    files = _tree_files(dir)
    isempty(files) && throw(ArgumentError("there are no merger tree files trees_<snapnum>.<filenr> in $dir"))
    length(files) == 1 || throw(
        ArgumentError(
            "the merger tree in $dir is split over the files $(join(files, ", ")), " *
            "but only merger trees in a single file are supported",
        ),
    )
    return read_tree(LHaloTree, joinpath(dir, only(files)); verbose)
end
