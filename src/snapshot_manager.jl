"""
    abstract type AbstractSnapshotManager end

Abstract type of the managers that find the files of the snapshots in the directory of a simulation.

This type is not exported; it is accessible as `GadgetReader.AbstractSnapshotManager`.

Subtypes implement:
- [`snapshot_ids(manager, dir)`](@ref snapshot_ids): the sorted IDs of the snapshots whose names are in the directory
  `dir`, which do not need to have files;
- [`snapbase(manager, dir, id)`](@ref snapbase): the path of the particle files of the snapshot without the file
  numbers `.0`, `.1`, …, the path of the file for a snapshot in a single file, or `nothing` if it has none;
- [`subbase(manager, dir, id)`](@ref subbase): the same for the subfind files.

The snapshots of a [`GadgetSimulation`](@ref) are found from these three functions with the snapshot manager of its
config, which is [`SnapshotManager`](@ref) by default.

# Examples
A snapshot manager for particle files `snapshot_XXX.0`, `snapshot_XXX.1`, … in the directory of the simulation,
without subfind files:
```jldoctest
julia> struct RootSnapshotManager <: GadgetReader.AbstractSnapshotManager end

julia> function GadgetReader.snapshot_ids(::RootSnapshotManager, dir)
           names = filter(name -> startswith(name, "snapshot_") && endswith(name, ".0"), readdir(dir))
           return sort!([parse(Int, chopsuffix(chopprefix(name, "snapshot_"), ".0")) for name in names])
       end

julia> function GadgetReader.snapbase(::RootSnapshotManager, dir, id::Integer)
           base = joinpath(dir, "snapshot_" * lpad(id, 3, '0'))
           return isfile(base * ".0") ? base : nothing
       end

julia> GadgetReader.subbase(::RootSnapshotManager, dir, id::Integer) = nothing

julia> dir = mktempdir();

julia> for i in 0:1
           file = joinpath(CosmoReaderBase.get_dir(sim), "snapdir_002", "snap_002.\$i")
           cp(file, joinpath(dir, "snapshot_002.\$i"))
       end

julia> rootsim = GadgetSimulation(dir; snapshot_manager=RootSnapshotManager());

julia> get_snapshotid.(snapshots(rootsim))
1-element Vector{Int64}:
 2
```
"""
abstract type AbstractSnapshotManager end

"""
    GadgetReader.snapshot_ids(manager::AbstractSnapshotManager, dir) -> Vector{Int}

Returns the sorted IDs of the snapshots whose names are in the directory `dir`, which do not need to have files.

# Examples
```jldoctest
julia> dir = mktempdir();

julia> mkdir.(joinpath.(dir, ["snapdir_000", "snapdir_002", "groups_002", "groups_003"]));

julia> GadgetReader.snapshot_ids(GadgetReader.SnapshotManager(), dir)
3-element Vector{Int64}:
 0
 2
 3
```
"""
function snapshot_ids end

"""
    GadgetReader.snapbase(manager::AbstractSnapshotManager, dir, id::Integer) -> Union{String,Nothing}

Returns the path of the particle files of the snapshot `id` in the directory `dir` without the file numbers `.0`,
`.1`, …, the path of the file for a snapshot in a single file, or `nothing` if the snapshot has no particle files. A
relative path that is returned is taken relative to the current working directory, not to `dir`.

# Examples
```jldoctest
julia> dir = CosmoReaderBase.get_dir(sim);

julia> base = GadgetReader.snapbase(GadgetReader.SnapshotManager(), dir, 2);

julia> relpath(base, dir)
"snapdir_002/snap_002"
```
"""
function snapbase end

"""
    GadgetReader.subbase(manager::AbstractSnapshotManager, dir, id::Integer) -> Union{String,Nothing}

Returns the path of the subfind files of the snapshot `id` in the directory `dir` without the file numbers `.0`,
`.1`, …, the path of the file for subfind output in a single file, or `nothing` if the snapshot has no subfind files.
A relative path that is returned is taken relative to the current working directory, not to `dir`.

# Examples
```jldoctest
julia> dir = CosmoReaderBase.get_dir(sim);

julia> base = GadgetReader.subbase(GadgetReader.SnapshotManager(), dir, 2);

julia> relpath(base, dir)
"groups_002/sub_002"

julia> GadgetReader.subbase(GadgetReader.SnapshotManager(), dir, 4) === nothing
true
```
"""
function subbase end


"""
    SnapshotManager(; snapdirprefix="snapdir_", snapprefix="snap_", subdirprefix="groups_", subprefix="sub_", padding=3)

Manager of the files of the snapshots in the standard layout of Gadget, with the prefixes of their names and the
number of digits of the snapshot IDs, which are padded with zeros.

This type is not exported; it is accessible as `GadgetReader.SnapshotManager`.

With the default keyword arguments, the files of snapshot 144 are either in directories,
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

# Keyword arguments
- `snapdirprefix::String="snapdir_"`: the prefix of the directories of the particle files
- `snapprefix::String="snap_"`: the prefix of the particle files
- `subdirprefix::String="groups_"`: the prefix of the directories of the subfind files
- `subprefix::String="sub_"`: the prefix of the subfind files
- `padding::Int=3`: the number of digits of the snapshot IDs

# Examples
```jldoctest
julia> GadgetReader.SnapshotManager(; snapprefix="snapshot_", padding=4)
GadgetReader.SnapshotManager("snapdir_", "snapshot_", "groups_", "sub_", 4)
```
"""
struct SnapshotManager <: AbstractSnapshotManager
    snapdirprefix::String
    snapprefix::String
    subdirprefix::String
    subprefix::String
    padding::Int

    function SnapshotManager(snapdirprefix, snapprefix, subdirprefix, subprefix, padding)
        prefixes = (snapdirprefix, snapprefix, subdirprefix, subprefix)
        for prefix in prefixes
            prefix isa AbstractString || throw(
                ArgumentError(
                    "the prefixes of the snapshot manager have to be strings, but one is $(repr(prefix))",
                ),
            )
            isempty(prefix) && throw(ArgumentError("the prefixes of the snapshot manager cannot be empty"))
        end
        padding >= 1 ||
            throw(ArgumentError("the padding of the snapshot IDs has to be positive, but is $padding"))
        return new(String.(prefixes)..., padding)
    end
end

SnapshotManager(;
    snapdirprefix="snapdir_",
    snapprefix="snap_",
    subdirprefix="groups_",
    subprefix="sub_",
    padding=3,
) = SnapshotManager(snapdirprefix, snapprefix, subdirprefix, subprefix, padding)

function snapshot_ids(manager::SnapshotManager, dir)
    ids = Int[]
    for name in readdir(dir; sort=false)::Vector{String}
        for prefix in (manager.snapdirprefix, manager.snapprefix, manager.subdirprefix)
            id = _id_after_prefix(name, prefix, manager.padding)
            if !isnothing(id)
                push!(ids, id)
                break
            end
        end
    end
    return unique!(sort!(ids))
end

# The snapshot ID that follows the prefix in the name, or `nothing` if the name is not the prefix followed by an ID
# with the padding, as `_padded` writes it.
function _id_after_prefix(name, prefix, padding)
    startswith(name, prefix) || return nothing
    rest = chopprefix(name, prefix)
    all(isdigit, rest) || return nothing
    id = tryparse(Int, rest)
    return !isnothing(id) && rest == lpad(id, padding, '0') ? id : nothing
end

_padded(manager::SnapshotManager, id) = lpad(id, manager.padding, '0')

function snapbase(manager::SnapshotManager, dir, id::Integer)
    padded = _padded(manager, id)
    base = joinpath(dir, manager.snapdirprefix * padded, manager.snapprefix * padded)
    (isfile(base) || isfile(base * ".0")) && return base
    file = joinpath(dir, manager.snapprefix * padded)
    isfile(file) && return file
    return nothing
end

function subbase(manager::SnapshotManager, dir, id::Integer)
    padded = _padded(manager, id)
    base = joinpath(dir, manager.subdirprefix * padded, manager.subprefix * padded)
    (isfile(base) || isfile(base * ".0")) && return base
    return nothing
end
