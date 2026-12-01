module DefaultSnapshotManager

import CosmoReaderBase
using ..GadgetReader:
    GadgetSimulation,
    GadgetSnapshot,
    GadgetSnapshotManager,
    redshift,
    get_simulation,
    get_snapshotid,
    simulation_time,
    is_cosmological
using MappedArrays


function get_snapbase(dir, padded::String; snapdirprefix="snapdir_", snapprefix="snap_", kwargs...)
    snapbase = joinpath(dir, "$snapdirprefix$padded/$snapprefix$padded")
    (isfile(snapbase) || isfile(snapbase * ".0")) && return snapbase

    snapfile = joinpath(dir, "$snapprefix$padded")
    isfile(snapfile) && return snapfile

    return nothing
end

function get_snapbase(dir, snapid::Integer; padding=3, kwargs...)
    padded = lpad(snapid, padding, '0')
    return get_snapbase(dir, padded; kwargs...)
end


function get_subbase(dir, padded::String; subdirprefix="groups_", subprefix="sub_", kwargs...)
    subbase = joinpath(dir, "$subdirprefix$padded/$subprefix$padded")
    (isfile(subbase) || isfile(subbase * ".0")) && return subbase

    return nothing
end

function get_subbase(dir, snapid::Integer; padding=3, kwargs...)
    padded = lpad(snapid, padding, '0')
    return get_subbase(dir, padded; kwargs...)
end


function get_snapshot(sim::GadgetSimulation, snapid::Integer; kwargs...)
    dir = CosmoReaderBase.get_dir(sim)
    snapbase = get_snapbase(dir, snapid; kwargs...)
    subbase = get_subbase(dir, snapid; kwargs...)
    return GadgetSnapshot(sim, snapid, snapbase, subbase)
end

function get_next_relevant_snapshot(
    sim::GadgetSimulation,
    snapid::Integer;
    forcesnap=false,
    forcesub=false,
    rev=false,
    kwargs...,
)
    dir = CosmoReaderBase.get_dir(sim)

    i = 0
    lastid = Inf
    snapbase = nothing
    subbase = nothing
    foundsnapshot = false
    while !foundsnapshot
        if rev
            snapid -= 1
            snapid < 0 && return nothing
        else
            snapid += 1
            # if running too long, check if already past last snapshot
            if i > 10 && isinf(lastid)
                lastid = get_relevant_snapids(sim, forcesnap, forcesub; kwargs...)[end]
            end
            snapid > lastid && return nothing
        end

        snapbase = get_snapbase(dir, snapid; kwargs...)
        subbase = get_subbase(dir, snapid; kwargs...)

        # check if found snapshot is sufficient
        if !isnothing(snapbase) || !isnothing(subbase)
            foundsnapshot = true
        end
        if (forcesnap && isnothing(snapbase)) || (forcesub && isnothing(subbase))
            foundsnapshot = false
        end
        i += 1
    end

    return GadgetSnapshot(sim, snapid, snapbase, subbase)
end

function get_first_snapshot(sim::GadgetSimulation; kwargs...)
    get_next_relevant_snapshot(sim, -1; kwargs...)
end

get_id_from_filename(name) = parse(Int, split(name, "_")[end])

function get_snapnames(files; snapdirprefix="snapdir_", snapprefix="snap_", kwargs...)
    filter(file -> matches_prefix(file, snapdirprefix) || matches_prefix(file, snapprefix), files)
end

get_subnames(files; subdirprefix="groups_", kwargs...) = filter(matches_prefix(subdirprefix), files)

matches_prefix(str, prefix) =
    startswith(str, prefix) && !isnothing(tryparse(Int, @view str[(length(prefix) + 1):end]))
matches_prefix(prefix) = str -> matches_prefix(str, prefix)

function get_snapbaseids(files; kwargs...)
    snapnames = get_snapnames(files; kwargs...)
    return get_id_from_filename.(snapnames) |> sort!
end

function get_subbaseids(files; kwargs...)
    subnames = get_subnames(files; kwargs...)
    return get_id_from_filename.(subnames) |> sort!
end

function get_last_snapshot(sim::GadgetSimulation; forcesnap=false, forcesub=false, kwargs...)
    dir = CosmoReaderBase.get_dir(sim)
    files = readdir(dir; sort=false)

    # get the last snapshot id depending on what files are needed to exist
    snapid = -1
    if forcesnap && forcesub
        snapids = get_snapbaseids(files; kwargs...)
        subids = get_subbaseids(files; kwargs...)
        allids = intersect(snapids, subids) |> sort!
        isempty(allids) && error("No snapshots with both particle and subfind outputs available!")
        snapid = allids[end]
    elseif forcesnap
        snapnames = get_snapnames(files; kwargs...) |> sort!
        isempty(snapnames) && error("No particle outputs available!")
        snapid = get_id_from_filename(snapnames[end])
    elseif forcesub
        subnames = get_subnames(files; kwargs...) |> sort!
        isempty(subnames) && error("No subfind outputs available!")
        snapid = get_id_from_filename(subnames[end])
    else
        snapnames = get_snapnames(files; kwargs...) |> sort!
        subnames = get_subnames(files; kwargs...) |> sort!
        if isempty(snapnames)
            snapbaseid = -1
        else
            snapbaseid = get_id_from_filename(snapnames[end])
        end
        if isempty(subnames)
            subbaseid = -1
        else
            subbaseid = get_id_from_filename(subnames[end])
        end
        snapid = max(snapbaseid, subbaseid)
        snapid == -1 && error("No snapshots available!")
    end

    return get_snapshot(sim, snapid; kwargs...)
end

function get_relevant_snapids(sim, forcesnap, forcesub; kwargs...)
    dir = CosmoReaderBase.get_dir(sim)
    files = readdir(dir; sort=false)

    # get the snapshot ids depending on what files are needed to exist
    if forcesnap && forcesub
        snapids = get_snapbaseids(files; kwargs...)
        subids = get_subbaseids(files; kwargs...)
        return intersect(snapids, subids) |> sort!
    elseif forcesnap
        return get_snapbaseids(files; kwargs...)
    elseif forcesub
        return get_subbaseids(files; kwargs...)
    else
        snapids = get_snapbaseids(files; kwargs...)
        subids = get_subbaseids(files; kwargs...)
        return union(snapids, subids) |> sort!
    end
end

function snapshots(sim::GadgetSimulation; rev=false, forcesnap=false, forcesub=false, kwargs...)
    snapids = get_relevant_snapids(sim, forcesnap, forcesub; kwargs...)
    rev && reverse!(snapids)
    return Iterators.map(id -> get_snapshot(sim, id; kwargs...), snapids)
end

function get_nearest_snapshot(sim::GadgetSimulation, val::Number; kwargs...)
    if is_cosmological(sim)
        _get_nearest_snapshot_redshift(sim, val; kwargs...)
    else
        _get_nearest_snapshot_time(sim, val; kwargs...)
    end
end

function _get_nearest_snapshot_redshift(
    sim::GadgetSimulation,
    z::Real;
    forcesnap=false,
    forcesub=false,
    kwargs...,
)
    snapids = get_relevant_snapids(sim, forcesnap, forcesub; kwargs...)
    snap_zs = mappedarray(id -> redshift(get_snapshot(sim, id; kwargs...)), snapids)
    i = searchsortedlast(snap_zs, z; rev=true)

    # cover border cases
    i == 0 && return get_snapshot(sim, snapids[1]; kwargs...)
    i == length(snapids) && return get_snapshot(sim, snapids[end]; kwargs...)

    a1 = 1 / (1 + snap_zs[i])
    a2 = 1 / (1 + snap_zs[i + 1])
    a = 1 / (1 + z)
    if abs(a1 - a) < abs(a2 - a)
        return get_snapshot(sim, snapids[i]; kwargs...)
    else
        return get_snapshot(sim, snapids[i + 1]; kwargs...)
    end
end

function _get_nearest_snapshot_time(
    sim::GadgetSimulation,
    time::Number;
    units=:physical,
    forcesnap=false,
    forcesub=false,
    kwargs...,
)
    unitful = !(time isa Real)

    snapids = get_relevant_snapids(sim, forcesnap, forcesub; kwargs...)
    snap_times = mappedarray(id -> simulation_time(get_snapshot(sim, id; kwargs...); units, unitful), snapids)
    i = searchsortedlast(snap_times, time)

    # cover border cases
    i == 0 && return get_snapshot(sim, snapids[1]; kwargs...)
    i == length(snapids) && return get_snapshot(sim, snapids[end]; kwargs...)

    t1 = snap_times[i]
    t2 = snap_times[i + 1]
    if abs(t1 - time) < abs(t2 - time)
        return get_snapshot(sim, snapids[i]; kwargs...)
    else
        return get_snapshot(sim, snapids[i + 1]; kwargs...)
    end
end

function prev_snapshot(s::GadgetSnapshot; kwargs...)
    sim = get_simulation(s)
    snapid = get_snapshotid(s)
    return get_next_relevant_snapshot(sim, snapid; rev=true, kwargs...)
end

function next_snapshot(s::GadgetSnapshot; kwargs...)
    sim = get_simulation(s)
    snapid = get_snapshotid(s)
    return get_next_relevant_snapshot(sim, snapid; rev=false, kwargs...)
end

"""
    get_snapshot_manager(; snapdirprefix="snapdir_", snapprefix="snap_", subdirprefix="groups_", subprefix="sub_")

Returns a snapshot manager made for the standard Gadget output directory structure.

The prefixes of the directories and files can be set via keyword parameters. The default structure looks as
follows:

```
├── snapdir_000
│   ├── snap_000.0
│   ├── snap_000.1
⋮   ⋮       ⋮
├── snapdir_144
│   ├── snap_144.0
│   ├── snap_144.1
│   ⋮       ⋮
├── groups_000
│   ├── sub_000.0
│   ├── sub_000.1
⋮   ⋮       ⋮
└── groups_144
    ├── sub_144.0
    ├── sub_144.1
    ⋮       ⋮
```

And, alternatively, the snapshots can be saved without overarching directories for smaller simulations:
```
├── snap_000
⋮       ⋮
├── snap_144
├── groups_000
│   ├── sub_000.0
│   ├── sub_000.1
⋮   ⋮       ⋮
└── groups_144
    ├── sub_144.0
    ├── sub_144.1
    ⋮       ⋮
```
"""
function get_snapshot_manager(; kwargs...)
    return GadgetSnapshotManager(
        (args...; kw...) -> get_snapshot(args...; kw..., kwargs...),
        (args...; kw...) -> get_nearest_snapshot(args...; kw..., kwargs...),
        (args...; kw...) -> get_first_snapshot(args...; kw..., kwargs...),
        (args...; kw...) -> get_last_snapshot(args...; kw..., kwargs...),
        (args...; kw...) -> snapshots(args...; kw..., kwargs...),
        (args...; kw...) -> prev_snapshot(args...; kw..., kwargs...),
        (args...; kw...) -> next_snapshot(args...; kw..., kwargs...),
    )
end

const snapshot_manager = GadgetSnapshotManager(
    get_snapshot,
    get_nearest_snapshot,
    get_first_snapshot,
    get_last_snapshot,
    snapshots,
    prev_snapshot,
    next_snapshot,
)

end # module
