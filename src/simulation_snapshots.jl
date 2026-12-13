_snapshot_manager(sim::GadgetSimulation) = CosmoReaderBase.get_config(sim).snapshot_manager

# The snapshot `id` with the files that the snapshot manager finds for it.
function _find_snapshot(sim::GadgetSimulation{P}, id::Int) where {P}
    manager = _snapshot_manager(sim)
    dir = CosmoReaderBase.get_dir(sim)
    return GadgetSnapshot{P}(sim, id, snapbase(manager, dir, id), subbase(manager, dir, id))
end

# The snapshot `id` if it has particle or subfind files, and both of them if `forcesnap` or `forcesub` require them,
# or else `nothing`.
function _snapshot_with_files(sim::GadgetSimulation, id::Int, forcesnap::Bool, forcesub::Bool)
    s = _find_snapshot(sim, id)
    (forcesnap && !has_snapdata(s) || forcesub && !has_subdata(s)) && return nothing
    (has_snapdata(s) || has_subdata(s)) || return nothing
    return s
end

_snapshot_ids(sim::GadgetSimulation) =
    snapshot_ids(_snapshot_manager(sim), CosmoReaderBase.get_dir(sim))::Vector{Int}

# The first snapshot with the requested files among the snapshots `ids`, in their order.
function _first_snapshot_with_files(sim::GadgetSimulation, ids, forcesnap, forcesub)
    for id in ids
        s = _snapshot_with_files(sim, id, forcesnap, forcesub)
        isnothing(s) || return s
    end
    return nothing
end

# The snapshots of integer IDs are cached, since merger tree nodes construct the snapshot from its ID.
function CosmoReaderBase.get_snapshot(sim::GadgetSimulation{P}, snapid::Integer) where {P}
    id = Int(snapid)
    return _cached!(() -> _find_snapshot(sim, id), _cache(sim).snapshots, id)::GadgetSnapshot{P}
end

function CosmoReaderBase.get_first_snapshot(
    sim::GadgetSimulation;
    forcesnap::Bool=false,
    forcesub::Bool=false,
)
    s = _first_snapshot_with_files(sim, _snapshot_ids(sim), forcesnap, forcesub)
    isnothing(s) && _throw_no_snapshots(forcesnap, forcesub)
    return s
end

function CosmoReaderBase.get_last_snapshot(sim::GadgetSimulation; forcesnap::Bool=false, forcesub::Bool=false)
    s = _first_snapshot_with_files(sim, Iterators.reverse(_snapshot_ids(sim)), forcesnap, forcesub)
    isnothing(s) && _throw_no_snapshots(forcesnap, forcesub)
    return s
end

function _throw_no_snapshots(forcesnap, forcesub)
    kind = if forcesnap && forcesub
        "with both particle and subfind files"
    elseif forcesnap
        "with particle files"
    elseif forcesub
        "with subfind files"
    else
        "with particle or subfind files"
    end
    throw(ArgumentError("the simulation has no snapshots $kind"))
end

function CosmoReaderBase.snapshots(
    sim::GadgetSimulation{P};
    rev::Bool=false,
    forcesnap::Bool=false,
    forcesub::Bool=false,
) where {P}
    snaps = GadgetSnapshot{P}[]
    for id in _snapshot_ids(sim)
        s = _snapshot_with_files(sim, id, forcesnap, forcesub)
        isnothing(s) || push!(snaps, s)
    end
    rev && reverse!(snaps)
    return snaps
end

function CosmoReaderBase.prev_snapshot(s::GadgetSnapshot; forcesnap::Bool=false, forcesub::Bool=false)
    sim = get_simulation(s)
    ids = _snapshot_ids(sim)
    before = view(ids, firstindex(ids):(searchsortedfirst(ids, s.id) - 1))
    return _first_snapshot_with_files(sim, Iterators.reverse(before), forcesnap, forcesub)
end

function CosmoReaderBase.next_snapshot(s::GadgetSnapshot; forcesnap::Bool=false, forcesub::Bool=false)
    sim = get_simulation(s)
    ids = _snapshot_ids(sim)
    after = view(ids, (searchsortedlast(ids, s.id) + 1):lastindex(ids))
    return _first_snapshot_with_files(sim, after, forcesnap, forcesub)
end
