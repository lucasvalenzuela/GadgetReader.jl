"""
    GadgetReader.get_haloid(halo::AbstractHalo{<:GadgetSnapshot})

Returns the `GadgetIO.HaloID` of the halo.

The `HaloID` is found from the first indices of the halos or subhalos in the subfind files, which are kept in the cache
of the simulation.

# Examples
```jldoctest
julia> GadgetReader.get_haloid(Halo(get_snapshot(sim, 2), 1))
GadgetIO.HaloID(0, 2)
```
"""
get_haloid(halo::AbstractHalo{<:GadgetSnapshot}) = _get_haloid(halo)


# The first indices of the halos and subhalos in the subfind files of the snapshot, which are kept in the cache of the
# simulation for each snapshot ID.
function _first_indices(s::GadgetSnapshot)
    sim = get_simulation(s)
    return _cached!(() -> _new_first_indices(s, sim), _cache(sim).firstindices, s.id)
end

function _new_first_indices(s::GadgetSnapshot, sim::GadgetSimulation)
    halo_inds = _first_index_file(sim, "first_indices_halos")
    isnothing(halo_inds) && return FirstIndices()
    subhalo_inds = _first_index_file(sim, "first_indices_subhalos")
    isnothing(subhalo_inds) && return FirstIndices()
    header = _subfind_header(s)
    nfiles = Int(header.num_files)
    halo_starts = _first_indices_row(halo_inds, s.id, nfiles, header.nhalos)
    subhalo_starts = _first_indices_row(subhalo_inds, s.id, nfiles, header.nsubhalos)
    isnothing(halo_starts) && return FirstIndices()
    isnothing(subhalo_starts) && return FirstIndices()
    return FirstIndices(halo_starts, subhalo_starts)
end

# The first indices of the snapshot with the ID `id` and `nfiles` subfind files in the matrix written by
# `write_first_indices`, or `nothing` if the matrix does not hold them. The row of a snapshot has its first indices in
# the first `nfiles` columns and -1 in the further columns. The first index of the second file has to be the number
# `nfirst` of halos or subhalos in the first file, which its header gives.
function _first_indices_row(inds::AbstractMatrix, id, nfiles, nfirst)
    row = id + 1
    (row in axes(inds, 1) && inds[row, 1] != -1) || return nothing
    starts = view(inds, row, :)
    nstored = count(!=(-1), starts)
    (nstored == nfiles && all(!=(-1), view(starts, 1:nfiles))) || throw(
        ArgumentError(
            "the first index files in the directory auxdir hold $nstored subfind files for snapshot $id, which has " *
            "$nfiles subfind files; write them again with write_first_indices",
        ),
    )
    (nfiles == 1 || starts[2] == nfirst) || throw(
        ArgumentError(
            "the first index files in the directory auxdir do not match the subfind output of snapshot $id, whose " *
            "first file has $nfirst halos or subhalos; write them again with write_first_indices",
        ),
    )
    return Vector{Int}(view(starts, 1:nfiles))
end

# Makes the first indices of the subfind files `0:file` known. The headers of the files that are not known yet are read
# in parallel.
function _read_first_indices!(si::FirstIndices, s::GadgetSnapshot, file)
    file < @atomic(:acquire, si.nknown) && return nothing
    @lock si.lock begin
        nknown = @atomic :monotonic si.nknown
        file < nknown && return nothing
        nknown == 0 && (nknown = _init_first_indices!(si, s))
        halos = si.halos
        subhalos = si.subhalos
        nfiles = length(halos)
        file < nfiles || throw(
            ArgumentError(
                "the file number $file is outside of the $nfiles subfind files of snapshot $(s.id)",
            ),
        )
        if file >= nknown
            _read_numbers_of_halos!(halos, subhalos, string(s.subbase)::String, (nknown - 1):(file - 1))
            for i in (nknown + 1):(file + 1)
                halos[i] += halos[i - 1]
                subhalos[i] += subhalos[i - 1]
            end
            @atomic :release si.nknown = file + 1
        end
    end
    return nothing
end

# Sets the vectors of the first indices from the header of the snapshot, which is the header of the first file, and
# returns the number of files whose first indices are known.
function _init_first_indices!(si::FirstIndices, s::GadgetSnapshot)
    header = _subfind_header(s)
    nfiles = Int(header.num_files)
    halos = zeros(Int, nfiles)
    subhalos = zeros(Int, nfiles)
    if nfiles > 1
        halos[2] = header.nhalos
        subhalos[2] = header.nsubhalos
    end
    si.halos = halos
    si.subhalos = subhalos
    nknown = min(2, nfiles)
    @atomic :release si.nknown = nknown
    return nknown
end

# Stores the numbers of halos and subhalos of each subfind file `ifile` in `files` at the index `ifile + 2`, where
# they are added up to the first indices of the next files.
function _read_numbers_of_halos!(halos, subhalos, subbase, files)
    Threads.@threads for ifile in files
        header = read_subfind_header(string(subbase, ".", ifile))
        halos[ifile + 2] = header.nhalos
        subhalos[ifile + 2] = header.nsubhalos
    end
    return nothing
end

# The 0-based ID of the first halo (`F = :halos`) or subhalo (`F = :subhalos`) in the subfind file `file`.
function _first_id(s::GadgetSnapshot, file, ::Val{F}) where {F}
    _check_subdata(s)
    file == 0 && return 0
    si = _first_indices(s)
    _read_first_indices!(si, s, file)
    return getfield(si, F)[file + 1]
end

# The HaloID of the halo (`F = :halos`) or subhalo (`F = :subhalos`) with the 0-based ID `id`, which has to be smaller
# than the number of halos or subhalos of the snapshot. The headers of the files are read in batches of one file per
# thread until the first ID of a file exceeds `id`.
_haloid_from_id(s::GadgetSnapshot, id, f::Val) = _haloid_from_id(s, _first_indices(s), id, f)

function _haloid_from_id(s::GadgetSnapshot, si::FirstIndices, id, f::Val{F}) where {F}
    batch = Threads.nthreads()
    while true
        nknown = @atomic :acquire si.nknown
        if nknown == 0
            _read_first_indices!(si, s, 0)
            continue
        end
        starts = getfield(si, F)::Vector{Int}
        nfiles = length(starts)
        if nknown == nfiles || starts[nknown] > id
            return _haloid_from_first_indices(id, view(starts, 1:nknown))
        end
        _read_first_indices!(si, s, min(nknown - 1 + batch, nfiles - 1))
    end
end

# The HaloIDs of the halos or subhalos with the 0-based IDs `ids`, which have to be smaller than the number of halos
# or subhalos of the snapshot, from the first indices `si` of the snapshot. The headers are read up to the file of the
# largest ID.
function _haloids_from_ids(s::GadgetSnapshot, si::FirstIndices, ids, f::Val{F}) where {F}
    isempty(ids) && return HaloID[]
    _haloid_from_id(s, si, maximum(ids), f)
    starts = view(getfield(si, F)::Vector{Int}, 1:@atomic(:acquire, si.nknown))
    return HaloID[_haloid_from_first_indices(id, starts) for id in ids]
end

# The HaloIDs of all `total` halos or subhalos of the snapshot in the order of their IDs, from the first indices `si`
# of all its subfind files, which are filled file by file.
function _all_haloids(si::FirstIndices, total, ::Val{F}) where {F}
    starts = getfield(si, F)::Vector{Int}
    @atomic(:acquire, si.nknown) == length(starts) ||
        throw(ArgumentError("the first indices of all subfind files have to be known"))
    haloids = Vector{HaloID}(undef, total)
    for (i, start) in pairs(starts)
        stop = i == lastindex(starts) ? total - 1 : starts[i + 1] - 1
        for id in start:stop
            haloids[id + 1] = HaloID(i - 1, id - start + 1)
        end
    end
    return haloids
end

# The HaloID of the halo with the 0-based ID `id`, given the first indices of the halos in the subfind files up to the
# file of the halo.
function _haloid_from_first_indices(id, starts)
    ind = searchsortedlast(starts, id)
    return HaloID(ind - 1, id - starts[ind] + 1)
end

function _check_id(id, total, what, s::GadgetSnapshot)
    0 <= id < total ||
        throw(ArgumentError("the $what ID $id is outside of the IDs 0:$(total - 1) of snapshot $(s.id)"))
    return nothing
end

function _get_haloid(halo::Halo{<:GadgetSnapshot})
    s = get_snapshot(halo)
    _check_id(halo.id, _subfind_header(s).tothalos, "halo", s)
    return _haloid_from_id(s, halo.id, Val(:halos))
end
function _get_haloid(halo::Subhalo{<:GadgetSnapshot})
    s = get_snapshot(halo)
    _check_id(halo.id, _subfind_header(s).totsubhalos, "subhalo", s)
    return _haloid_from_id(s, halo.id, Val(:subhalos))
end

# The 0-based ID of the halo or subhalo with the HaloID, which has to be one of the snapshot.
_get_halo_id(haloid::HaloID, s::GadgetSnapshot) = _first_id(s, haloid.file, Val(:halos)) + haloid.id - 1
_get_subhalo_id(haloid::HaloID, s::GadgetSnapshot) = _first_id(s, haloid.file, Val(:subhalos)) + haloid.id - 1


# The matrix of the first indices of the halos or subhalos in the file `filename` in the directory `auxdir` of the
# config, which `write_first_indices` writes, or `nothing` if there is none. The matrix is loaded once, and that there
# is no file is also cached until the cache is cleared.
_first_index_file(sim::GadgetSimulation, filename) =
    _cached!(() -> _load_first_indices(_auxdir(sim), filename), _cache(sim).firstindexfiles, Symbol(filename))

_load_first_indices(::Nothing, _) = nothing
function _load_first_indices(dir::AbstractString, filename)
    file = joinpath(dir, filename)
    isfile(file) || return nothing
    return open(file) do io
        nsnapshots = read(io, Int32)
        nsubfiles = read(io, Int32)
        return read!(io, Matrix{Int32}(undef, nsnapshots, nsubfiles))
    end
end

# The `Halo` of the `GadgetIO.HaloID` in the snapshot. The halo ID has to be one of the snapshot: it is not checked
# against the subfind output.
function _get_halo(haloid::HaloID, s::GadgetSnapshot)
    Halo(s, _get_halo_id(haloid, s))
end

# The `Subhalo` of the `GadgetIO.HaloID` in the snapshot. The subhalo ID has to be one of the snapshot: it is not
# checked against the subfind output.
function _get_subhalo(haloid::HaloID, s::GadgetSnapshot)
    Subhalo(s, _get_subhalo_id(haloid, s))
end


"""
    GadgetReader.write_first_indices(sim::GadgetSimulation; verbose::Bool=true)
    GadgetReader.write_first_indices(sim::GadgetSimulation, dir; verbose::Bool=true)

Writes the first indices of the subfind files of all snapshots of the simulation, the 0-based IDs of the first halo
and subhalo in each subfind file, into the files `first_indices_halos` and `first_indices_subhalos` in the directory
`dir`, by default the directory `auxdir` of the config, which is created if it does not exist.

The first indices give the subfind file of a halo or subhalo from its ID. Without these files, they are found from the
headers of the subfind files, which are read when a halo or subhalo of a snapshot is first looked up, as far as needed
for its file: this takes long for snapshots with many subfind files. With the files in `auxdir`, only the header of the
first subfind file is read, to check that the files match the subfind output, for the snapshots that the files hold;
for other snapshots, the headers are read as without the files. Writing the files clears the first indices
in the cache of the simulation, so that it uses the new files if `dir` is its `auxdir`.

The first indices are saved as an `nsnapshots×nsubfiles` `Matrix{Int32}`, where `nsnapshots` is the largest
snapshot ID with subfind output plus one and `nsubfiles` is the largest number of subfind files of a snapshot. The
row of a snapshot holds the first indices of its subfind files, followed by -1 for the columns beyond its number of
files; rows of snapshots without subfind output are -1. The matrix can be read as:
```julia
io = open(filename, "r")
nsnapshots = read(io, Int32)
nsubfiles = read(io, Int32)
fi_halos = read!(io, Matrix{Int32}(undef, nsnapshots, nsubfiles))
close(io)

# the first index of snapshot 10 in subfile 4, with 1-based indices of the matrix
snap, subfile = 10, 4
fi_halos[snap + 1, subfile + 1]
```

# Keyword arguments
- `verbose::Bool=true`: whether the snapshots are logged as they are read

# Examples
```jldoctest
julia> dir = mktempdir();

julia> GadgetReader.write_first_indices(sim, dir)
[ Info: Reading snapshot 0
[ Info: Reading snapshot 1
[ Info: Reading snapshot 2

julia> readdir(dir)
2-element Vector{String}:
 "first_indices_halos"
 "first_indices_subhalos"
```
"""
function write_first_indices(sim::GadgetSimulation, dir; verbose::Bool=true)
    dir = _abspath(dir, "the directory of the first indices")::String
    snaps = snapshots(sim; forcesub=true)
    isempty(snaps) && throw(ArgumentError("the simulation has no subfind output"))
    nfiles = [Int(read_subfind_header(snapshot).num_files) for snapshot in snaps]
    nsnaps = get_snapshotid(last(snaps)) + 1

    halo_starts = fill(Int32(-1), nsnaps, maximum(nfiles))
    subhalo_starts = fill(Int32(-1), nsnaps, maximum(nfiles))
    for (snapshot, n) in zip(snaps, nfiles)
        verbose && @info "Reading snapshot $(get_snapshotid(snapshot))"
        halos = zeros(Int, n)
        subhalos = zeros(Int, n)
        _read_numbers_of_halos!(halos, subhalos, string(snapshot.subbase)::String, 0:(n - 2))
        row = get_snapshotid(snapshot) + 1
        halo_starts[row, 1:n] = cumsum(halos)
        subhalo_starts[row, 1:n] = cumsum(subhalos)
    end

    mkpath(dir)
    _write_first_index_file(joinpath(dir, "first_indices_halos"), halo_starts)
    _write_first_index_file(joinpath(dir, "first_indices_subhalos"), subhalo_starts)

    # the cache loads the new files when it next needs the matrices, also for the snapshots it has looked up
    cache = _cache(sim)
    empty!(cache.firstindexfiles)
    empty!(cache.firstindices)
    return nothing
end

function _write_first_index_file(file, starts::Matrix{Int32})
    open(file, "w") do io
        write(io, Int32(size(starts, 1)))
        write(io, Int32(size(starts, 2)))
        write(io, starts)
    end
    return nothing
end

function write_first_indices(sim::GadgetSimulation; verbose::Bool=true)
    dir = CosmoReaderBase.get_config(sim).auxdir
    isnothing(dir) && throw(
        ArgumentError(
            "the config of the simulation has no directory auxdir; pass the directory for the files as the second " *
            "argument",
        ),
    )
    mkpath(dir)
    return write_first_indices(sim, dir; verbose)
end
