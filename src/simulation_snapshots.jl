_snapshot_manager(sim::GadgetSimulation) = CosmoReaderBase.get_config(sim).snapshot_manager

# The snapshot `id` with the files that the snapshot manager finds for it.
function _find_snapshot(sim::GadgetSimulation, id::Int)
    manager = _snapshot_manager(sim)
    dir = CosmoReaderBase.get_dir(sim)
    # the paths are absolute, also if the snapshot manager returns relative ones
    snap = _abspath(snapbase(manager, dir, id), "the path of the particle files")
    sub = _abspath(subbase(manager, dir, id), "the path of the subfind files")
    return GadgetSnapshot(sim, id, snap, sub, _FoundFiles())
end

_has_files(s::GadgetSnapshot) = has_snapdata(s) || has_subdata(s)

# The snapshot `id` from the cache of the simulation, or the snapshot with the files that the snapshot manager finds
# for it, which is cached if it has files. Snapshots without files are not cached, so that they are found once their
# files are written.
function _snapshot(sim::GadgetSimulation, id::Int)
    snapshots = _cache(sim).snapshots
    s = _cached_value(snapshots, id)
    isnothing(s) || return s::GadgetSnapshot
    s = _find_snapshot(sim, id)
    _has_files(s) || return s
    return _cached!(() -> s, snapshots, id)::GadgetSnapshot
end

# The snapshot `id` if it has particle or subfind files, and both of them if `forcesnap` or `forcesub` require them,
# or else `nothing`.
function _snapshot_with_files(sim::GadgetSimulation, id::Int, forcesnap::Bool, forcesub::Bool)
    s = _snapshot(sim, id)
    (forcesnap && !has_snapdata(s) || forcesub && !has_subdata(s)) && return nothing
    _has_files(s) || return nothing
    return s
end

# The IDs of the snapshot manager, which have to be a sorted `Vector{Int}` without repeated IDs.
function _snapshot_ids(sim::GadgetSimulation)
    manager = _snapshot_manager(sim)
    ids = snapshot_ids(manager, CosmoReaderBase.get_dir(sim))
    ids isa Vector{Int} || throw(
        ArgumentError(
            "the snapshot IDs of the snapshot manager have to be a Vector{Int}, but are $(repr(ids))",
        ),
    )
    # strictly increasing IDs are sorted without repeated IDs
    issorted(ids; lt=(<=)) || throw(
        ArgumentError(
            "the snapshot IDs of the snapshot manager have to be sorted without repeated IDs, but are $(repr(ids))",
        ),
    )
    return ids
end

# The first snapshot with the requested files among the snapshots `ids`, in their order.
function _first_snapshot_with_files(sim::GadgetSimulation, ids, forcesnap, forcesub)
    for id in ids
        s = _snapshot_with_files(sim, id, forcesnap, forcesub)
        isnothing(s) || return s
    end
    return nothing
end

function CosmoReaderBase.get_snapshot(sim::GadgetSimulation, snapshotid::Integer)
    s = _snapshot(sim, Int(snapshotid))
    _has_files(s) || throw(
        ArgumentError(
            "snapshot $snapshotid of $(CosmoReaderBase.get_name(sim)) has no particle or subfind files",
        ),
    )
    return s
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
    sim::GadgetSimulation;
    rev::Bool=false,
    forcesnap::Bool=false,
    forcesub::Bool=false,
)
    snaps = GadgetSnapshot[]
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
