module DefaultSnapshotManager

import CosmoReaderBase
using ..GadgetReader:
    GadgetSimulation,
    GadgetSnapshot,
    GadgetSnapshotManager,
    redshift,
    get_simulation,
    get_snapshotid,
    is_cosmological
using MappedArrays


function get_snapbase(dir, padded::String; snapdirprefix="snapdir_", snapprefix="snap_", kwargs...)
    snapbase = joinpath(dir, "$snapdirprefix$padded", "$snapprefix$padded")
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
    subbase = joinpath(dir, "$subdirprefix$padded", "$subprefix$padded")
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
                snaps = _relevant_snapshots(sim, forcesnap, forcesub; kwargs...)
                lastid = isempty(snaps) ? -1 : get_snapshotid(last(snaps))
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

function get_first_snapshot(sim::GadgetSimulation; forcesnap=false, forcesub=false, kwargs...)
    s = get_next_relevant_snapshot(sim, -1; forcesnap, forcesub, kwargs...)
    isnothing(s) && _throw_no_snapshots(forcesnap, forcesub)
    return s
end

function _throw_no_snapshots(forcesnap, forcesub)
    forcesnap && forcesub && error("No snapshots with both particle and subfind outputs available!")
    forcesnap && error("No particle outputs available!")
    forcesub && error("No subfind outputs available!")
    error("No snapshots available!")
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

# The IDs in the names of the particle and subfind outputs in the directory, which need not have files.
function _named_snapids(dir; kwargs...)
    files = readdir(dir; sort=false)::Vector{String}
    return sort!(union(get_snapbaseids(files; kwargs...), get_subbaseids(files; kwargs...)))
end

# The snapshot `snapid` if it has particle or subfind files, and both of them if `forcesnap` or `forcesub` require
# them, or else `nothing`.
function _snapshot_with_outputs(sim, dir, snapid, forcesnap, forcesub; kwargs...)
    snapbase = get_snapbase(dir, snapid; kwargs...)
    subbase = get_subbase(dir, snapid; kwargs...)
    (forcesnap && isnothing(snapbase) || forcesub && isnothing(subbase)) && return nothing
    isnothing(snapbase) && isnothing(subbase) && return nothing
    return GadgetSnapshot(sim, snapid, snapbase, subbase)
end

# The last snapshot with the requested outputs; the snapshots are checked from the last one on.
function get_last_snapshot(sim::GadgetSimulation; forcesnap=false, forcesub=false, kwargs...)
    dir = CosmoReaderBase.get_dir(sim)
    for snapid in Iterators.reverse(_named_snapids(dir; kwargs...))
        s = _snapshot_with_outputs(sim, dir, snapid, forcesnap, forcesub; kwargs...)
        isnothing(s) || return s
    end
    _throw_no_snapshots(forcesnap, forcesub)
end

# The snapshots with the requested outputs, in increasing order of their IDs.
function _relevant_snapshots(sim::GadgetSimulation{P}, forcesnap, forcesub; kwargs...) where {P}
    dir = CosmoReaderBase.get_dir(sim)
    snaps = GadgetSnapshot{P,Int}[]
    for snapid in _named_snapids(dir; kwargs...)
        s = _snapshot_with_outputs(sim, dir, snapid, forcesnap, forcesub; kwargs...)
        isnothing(s) || push!(snaps, s)
    end
    return snaps
end

function snapshots(sim::GadgetSimulation; rev=false, forcesnap=false, forcesub=false, kwargs...)
    snaps = _relevant_snapshots(sim, forcesnap, forcesub; kwargs...)
    rev && reverse!(snaps)
    return snaps
end

function get_nearest_snapshot(sim::GadgetSimulation, z::Real; kwargs...)
    is_cosmological(sim) || throw(
        ArgumentError(
            "a non-cosmological simulation has no redshifts; use get_nearest_snapshot(sim; time) for the simulation time",
        ),
    )
    return _get_nearest_snapshot_redshift(sim, z; kwargs...)
end

function _get_nearest_snapshot_redshift(
    sim::GadgetSimulation,
    z::Real;
    forcesnap=false,
    forcesub=false,
    kwargs...,
)
    snaps = _relevant_snapshots(sim, forcesnap, forcesub; kwargs...)
    isempty(snaps) && _throw_no_snapshots(forcesnap, forcesub)
    snap_zs = mappedarray(redshift, snaps)
    i = searchsortedlast(snap_zs, z; rev=true)

    # cover border cases
    i == 0 && return snaps[1]
    i == length(snaps) && return snaps[end]

    a1 = 1 / (1 + snap_zs[i])
    a2 = 1 / (1 + snap_zs[i + 1])
    a = 1 / (1 + z)
    if abs(a1 - a) < abs(a2 - a)
        return snaps[i]
    else
        return snaps[i + 1]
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
