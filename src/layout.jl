"""
    abstract type AbstractSnapshotLayout end

Abstract type of the layouts of the files of the snapshots in the directory of a simulation.

Subtypes implement:
- [`snapshot_ids(layout, dir)`](@ref snapshot_ids): the sorted IDs of the snapshots whose names are in the directory
  `dir`, which do not need to have files;
- [`snapbase(layout, dir, id)`](@ref snapbase): the path of the particle files of the snapshot without the file
  numbers `.0`, `.1`, …, or `nothing` if it has none;
- [`subbase(layout, dir, id)`](@ref subbase): the same for the subfind files.

The snapshots of a [`GadgetSimulation`](@ref) are found from these three functions with the layout of its config,
which is [`SnapshotLayout`](@ref) by default.

# Examples
```jldoctest
julia> GadgetReader.SnapshotLayout() isa GadgetReader.AbstractSnapshotLayout
true
```
"""
abstract type AbstractSnapshotLayout end

"""
    snapshot_ids(layout::AbstractSnapshotLayout, dir) -> Vector{Int}

Returns the sorted IDs of the snapshots whose names are in the directory `dir`, which do not need to have files.

# Examples
```jldoctest
julia> dir = mktempdir();

julia> mkdir.(joinpath.(dir, ["snapdir_000", "snapdir_002", "groups_002", "groups_003"]));

julia> GadgetReader.snapshot_ids(GadgetReader.SnapshotLayout(), dir)
3-element Vector{Int64}:
 0
 2
 3
```
"""
function snapshot_ids end

"""
    snapbase(layout::AbstractSnapshotLayout, dir, id::Integer) -> Union{String,Nothing}

Returns the path of the particle files of the snapshot `id` in the directory `dir` without the file numbers `.0`,
`.1`, …, or `nothing` if the snapshot has no particle files.

# Examples
```jldoctest
julia> base = GadgetReader.snapbase(GadgetReader.SnapshotLayout(), MOCK.dir, 2);

julia> relpath(base, MOCK.dir)
"snapdir_002/snap_002"
```
"""
function snapbase end

"""
    subbase(layout::AbstractSnapshotLayout, dir, id::Integer) -> Union{String,Nothing}

Returns the path of the subfind files of the snapshot `id` in the directory `dir` without the file numbers `.0`,
`.1`, …, or `nothing` if the snapshot has no subfind files.

# Examples
```jldoctest
julia> base = GadgetReader.subbase(GadgetReader.SnapshotLayout(), MOCK.dir, 2);

julia> relpath(base, MOCK.dir)
"groups_002/sub_002"

julia> GadgetReader.subbase(GadgetReader.SnapshotLayout(), MOCK.dir, 4) === nothing
true
```
"""
function subbase end


"""
    SnapshotLayout(; snapdirprefix="snapdir_", snapprefix="snap_", subdirprefix="groups_", subprefix="sub_", padding=3)

The standard layout of the files of the snapshots of Gadget, with the prefixes of their names and the number of
digits of the snapshot IDs, which are padded with zeros.

The files of snapshot 144 are either in directories,
```
├── snapdir_144
│   ├── snap_144.0
│   ├── snap_144.1
│   ⋮
└── groups_144
    ├── sub_144.0
    ├── sub_144.1
    ⋮
```
or in the single files `snapdir_144/snap_144` and `groups_144/sub_144`. The particle data can also be in the single
file `snap_144` without a directory.

# Examples
```jldoctest
julia> GadgetReader.SnapshotLayout(; snapprefix="snapshot_", padding=4)
GadgetReader.SnapshotLayout("snapdir_", "snapshot_", "groups_", "sub_", 4)
```
"""
struct SnapshotLayout <: AbstractSnapshotLayout
    snapdirprefix::String
    snapprefix::String
    subdirprefix::String
    subprefix::String
    padding::Int

    function SnapshotLayout(snapdirprefix, snapprefix, subdirprefix, subprefix, padding)
        for prefix in (snapdirprefix, snapprefix, subdirprefix, subprefix)
            isempty(prefix) && throw(ArgumentError("the prefixes of the snapshot layout cannot be empty"))
        end
        padding >= 1 ||
            throw(ArgumentError("the padding of the snapshot IDs has to be positive, but is $padding"))
        return new(snapdirprefix, snapprefix, subdirprefix, subprefix, padding)
    end
end

SnapshotLayout(;
    snapdirprefix="snapdir_",
    snapprefix="snap_",
    subdirprefix="groups_",
    subprefix="sub_",
    padding=3,
) = SnapshotLayout(snapdirprefix, snapprefix, subdirprefix, subprefix, padding)

function snapshot_ids(layout::SnapshotLayout, dir)
    ids = Int[]
    for name in readdir(dir; sort=false)::Vector{String}
        for prefix in (layout.snapdirprefix, layout.snapprefix, layout.subdirprefix)
            id = _id_after_prefix(name, prefix)
            if !isnothing(id)
                push!(ids, id)
                break
            end
        end
    end
    return unique!(sort!(ids))
end

# The snapshot ID that follows the prefix in the name, or `nothing` if the name is not the prefix followed by an ID.
function _id_after_prefix(name, prefix)
    startswith(name, prefix) || return nothing
    rest = chopprefix(name, prefix)
    all(isdigit, rest) || return nothing
    return tryparse(Int, rest)
end

_padded(layout::SnapshotLayout, id) = lpad(id, layout.padding, '0')

function snapbase(layout::SnapshotLayout, dir, id::Integer)
    padded = _padded(layout, id)
    base = joinpath(dir, layout.snapdirprefix * padded, layout.snapprefix * padded)
    (isfile(base) || isfile(base * ".0")) && return base
    file = joinpath(dir, layout.snapprefix * padded)
    isfile(file) && return file
    return nothing
end

function subbase(layout::SnapshotLayout, dir, id::Integer)
    padded = _padded(layout, id)
    base = joinpath(dir, layout.subdirprefix * padded, layout.subprefix * padded)
    (isfile(base) || isfile(base * ".0")) && return base
    return nothing
end
