"""
    get_haloid(halo::AbstractHalo{<:GadgetSnapshot})

Returns the `GadgetIO.HaloID` of the halo.

The `HaloID` is taken from the halo if it was created with it, and otherwise found from the first IDs of the halos in
the subfind files, which are kept in the cache of the simulation.

# Examples
```jldoctest
julia> GadgetReader.get_haloid(Halo(get_snapshot(sim, 2), 1))
GadgetIO.HaloID(0, 2)
```
"""
get_haloid(halo::AbstractHalo{<:GadgetSnapshot}) =
    haskey(halo.props, :haloid) ? halo.props[:haloid]::HaloID : _get_haloid(halo)


# The first IDs of the halos and subhalos in the subfind files of the snapshot, which are kept in the cache of the
# simulation for each snapshot ID.
function _start_indices(s::GadgetSnapshot)
    sim = get_simulation(s)
    return _cached!(() -> _new_start_indices(s, sim), _cache(sim).startindices, s.id)
end

function _new_start_indices(s::GadgetSnapshot, sim::GadgetSimulation)
    halo_inds = _start_index_file(sim, "first_indices_halos")
    isnothing(halo_inds) && return StartIndices()
    subhalo_inds = _start_index_file(sim, "first_indices_subhalos")
    isnothing(subhalo_inds) && return StartIndices()
    nfiles = Int(_subfind_header(s).num_files)
    halo_starts = _start_indices_row(halo_inds, s.id, nfiles)
    subhalo_starts = _start_indices_row(subhalo_inds, s.id, nfiles)
    isnothing(halo_starts) && return StartIndices()
    isnothing(subhalo_starts) && return StartIndices()
    return StartIndices(halo_starts, subhalo_starts)
end

# The first indices of the snapshot with the ID `id` and `nfiles` subfind files in the matrix created by
# `create_halo_subhalo_start_indices`, or `nothing` if the matrix does not hold them. The row of a snapshot has its
# first indices in the first `nfiles` columns and -1 in the further columns.
function _start_indices_row(inds::AbstractMatrix, id, nfiles)
    row = id + 1
    (row in axes(inds, 1) && inds[row, 1] != -1) || return nothing
    starts = view(inds, row, :)
    nstored = count(!=(-1), starts)
    (nstored == nfiles && all(!=(-1), view(starts, 1:nfiles))) || throw(
        ArgumentError(
            "the start index files in the directory auxdir hold $nstored subfind files for snapshot $id, which has " *
            "$nfiles subfind files; create them again with create_halo_subhalo_start_indices",
        ),
    )
    return Vector{Int}(view(starts, 1:nfiles))
end

# Makes the first IDs of the subfind files `0:file` known. The headers of the files that are not known yet are read
# in parallel.
function _read_start_indices!(si::StartIndices, s::GadgetSnapshot, file)
    file < @atomic(:acquire, si.nknown) && return nothing
    @lock si.lock begin
        nknown = @atomic :monotonic si.nknown
        file < nknown && return nothing
        nknown == 0 && (nknown = _init_start_indices!(si, s))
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

# Sets the vectors of the first IDs from the header of the snapshot, which is the header of the first file, and
# returns the number of files whose first IDs are known.
function _init_start_indices!(si::StartIndices, s::GadgetSnapshot)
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
# they are added up to the first IDs of the next files.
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
    si = _start_indices(s)
    _read_start_indices!(si, s, file)
    return getfield(si, F)[file + 1]
end

# The HaloID of the halo (`F = :halos`) or subhalo (`F = :subhalos`) with the 0-based ID `id`, which has to be smaller
# than the number of halos or subhalos of the snapshot. The headers of the files are read in batches of one file per
# thread until the first ID of a file exceeds `id`.
_haloid_from_id(s::GadgetSnapshot, id, f::Val) = _haloid_from_id(s, _start_indices(s), id, f)

function _haloid_from_id(s::GadgetSnapshot, si::StartIndices, id, f::Val{F}) where {F}
    batch = Threads.nthreads()
    while true
        nknown = @atomic :acquire si.nknown
        if nknown == 0
            _read_start_indices!(si, s, 0)
            continue
        end
        starts = getfield(si, F)::Vector{Int}
        nfiles = length(starts)
        if nknown == nfiles || starts[nknown] > id
            return _haloid_from_start_indices(id, view(starts, 1:nknown))
        end
        _read_start_indices!(si, s, min(nknown - 1 + batch, nfiles - 1))
    end
end

# The HaloIDs of the halos or subhalos with the 0-based IDs `ids`, which have to be smaller than the number of halos
# or subhalos of the snapshot, from the first IDs `si` of the snapshot. The headers are read up to the file of the
# largest ID.
function _haloids_from_ids(s::GadgetSnapshot, si::StartIndices, ids, f::Val{F}) where {F}
    isempty(ids) && return HaloID[]
    _haloid_from_id(s, si, maximum(ids), f)
    starts = view(getfield(si, F)::Vector{Int}, 1:@atomic(:acquire, si.nknown))
    return HaloID[_haloid_from_start_indices(id, starts) for id in ids]
end

# The HaloID of the halo with the 0-based ID `id`, given the first IDs of the halos in the subfind files up to the
# file of the halo.
function _haloid_from_start_indices(id, starts)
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
# config, which `create_halo_subhalo_start_indices` creates, or `nothing` if there is none. The matrix is loaded once,
# and that there is no file is also cached until the cache is cleared.
_start_index_file(sim::GadgetSimulation, filename) = _cached!(
    () -> _load_start_indices(CosmoReaderBase.get_config(sim).auxdir, filename),
    _cache(sim).startindexfiles,
    Symbol(filename),
)

_load_start_indices(::Nothing, _) = nothing
function _load_start_indices(dir::AbstractString, filename)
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
    Halo(s, _get_halo_id(haloid, s), Dict{Symbol,Any}(:haloid => haloid))
end

# The `Subhalo` of the `GadgetIO.HaloID` in the snapshot. The subhalo ID has to be one of the snapshot: it is not
# checked against the subfind output.
function _get_subhalo(haloid::HaloID, s::GadgetSnapshot)
    Subhalo(s, _get_subhalo_id(haloid, s), Dict{Symbol,Any}(:haloid => haloid))
end


"""
    create_halo_subhalo_start_indices(sim::GadgetSimulation)
    create_halo_subhalo_start_indices(sim::GadgetSimulation, destdir)

Creates the files `first_indices_halos` and `first_indices_subhalos` in the directory `destdir`, which hold the
0-based IDs of the first halo and subhalo in each subfind file of each snapshot of the simulation. With these files
in the directory `auxdir` of the config, the IDs of halos and subhalos are found without reading the headers of the
subfind files.

If only the simulation is passed, the files are created in the directory `auxdir` of the config, which is created if
it does not exist. The cache of the simulation then uses the new files, also if it has looked for them before.

The values are saved as an `nsnapshots×nsubfiles` `Matrix{Int32}`, where `nsnapshots` is the largest snapshot ID
with subfind output plus one and `nsubfiles` is the largest number of subfind files of a snapshot. The row of a
snapshot holds the first indices of its subfind files, followed by -1 for the columns beyond its number of files;
rows of snapshots without subfind output are -1. The matrix can be read as:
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

# Examples
```jldoctest
julia> dir = mktempdir();

julia> GadgetReader.create_halo_subhalo_start_indices(sim, dir)
[ Info: Reading snapshot 0
[ Info: Reading snapshot 1
[ Info: Reading snapshot 2

julia> readdir(dir)
2-element Vector{String}:
 "first_indices_halos"
 "first_indices_subhalos"
```
"""
function create_halo_subhalo_start_indices(sim::GadgetSimulation, destdir)
    snaps = collect(snapshots(sim; forcesub=true))
    isempty(snaps) && throw(ArgumentError("the simulation has no subfind output"))
    nfiles = [Int(read_subfind_header(snapshot).num_files) for snapshot in snaps]
    nsnaps = get_snapshotid(last(snaps)) + 1

    halo_starts = fill(Int32(-1), nsnaps, maximum(nfiles))
    subhalo_starts = fill(Int32(-1), nsnaps, maximum(nfiles))
    for (snapshot, n) in zip(snaps, nfiles)
        @info "Reading snapshot $(get_snapshotid(snapshot))"
        halos = zeros(Int, n)
        subhalos = zeros(Int, n)
        _read_numbers_of_halos!(halos, subhalos, string(snapshot.subbase)::String, 0:(n - 2))
        row = get_snapshotid(snapshot) + 1
        halo_starts[row, 1:n] = cumsum(halos)
        subhalo_starts[row, 1:n] = cumsum(subhalos)
    end

    mkpath(destdir)
    _write_start_indices(joinpath(destdir, "first_indices_halos"), halo_starts)
    _write_start_indices(joinpath(destdir, "first_indices_subhalos"), subhalo_starts)

    # the cache loads the new files when it next needs the matrices, also for the snapshots it has looked up
    cache = _cache(sim)
    empty!(cache.startindexfiles)
    empty!(cache.startindices)
    return nothing
end

function _write_start_indices(file, starts::Matrix{Int32})
    open(file, "w") do io
        write(io, Int32(size(starts, 1)))
        write(io, Int32(size(starts, 2)))
        write(io, starts)
    end
    return nothing
end

function create_halo_subhalo_start_indices(sim::GadgetSimulation)
    dir = CosmoReaderBase.get_config(sim).auxdir
    isnothing(dir) && throw(
        ArgumentError(
            "the config of the simulation has no directory auxdir; pass the directory for the files as the second " *
            "argument",
        ),
    )
    return create_halo_subhalo_start_indices(sim, dir)
end
