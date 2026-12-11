# function get_haloid(halo::AbstractHalo{<:GadgetSnapshot}, prop; verbose=false)
# if haskey(halo.props, :haloid)
# id = halo.props[:haloid]
# else
# s = get_snapshot(halo)
# subbase = string(s.subbase)
# h = read_subfind_header(subbase)
# _, id = read_halo_prop_and_id(subbase, prop, CosmoReaderBase.get_id(halo); verbose)
# halo.props[:haloid] = id
# end
# 
# return id
# end

# get_haloid(halo::Halo{<:GadgetSnapshot}; verbose=false) = get_haloid(halo, "FSUB"; verbose)
# get_haloid(halo::Subhalo{<:GadgetSnapshot}; verbose=false) = get_haloid(halo, "GRNR"; verbose)


"""
    get_haloid(halo::AbstractHalo{<:GadgetSnapshot})

Returns the `GadgetIO.HaloID` of the halo.

The `HaloID` is taken from the halo if it was created with it, and otherwise found from the first IDs of the halos in
the subfind files, which are kept in the cache of the simulation.

This is not exported.
"""
get_haloid(halo::AbstractHalo{<:GadgetSnapshot}) =
    haskey(halo.props, :haloid) ? halo.props[:haloid]::HaloID : _get_haloid(halo)

# The header of the subfind output of the snapshot, which is read the first time it is needed for a snapshot ID and
# then taken from the cache of the simulation. Snapshots of the same ID have the same subfind output.
function _subfind_header(s::GadgetSnapshot)
    _check_subdata(s)
    s.id isa Integer || return _read_subfind_header(s)
    cache = CosmoReaderBase.get_config(get_simulation(s)).cache
    return _cached!(() -> _read_subfind_header(s), cache, Val(:subfindheaders), Int(s.id))
end

_read_subfind_header(s::GadgetSnapshot) = read_subfind_header(string(s.subbase)::String)

# The info block of the subfind output of the snapshot, which lists its blocks and whether they are blocks of halos or
# of subhalos, from the cache of the simulation like the header.
function _subfind_info(s::GadgetSnapshot)
    _check_subdata(s)
    s.id isa Integer || return _read_subfind_info(s)
    cache = CosmoReaderBase.get_config(get_simulation(s)).cache
    return _cached!(() -> _read_subfind_info(s), cache, Val(:subfindinfos), Int(s.id))
end

function _read_subfind_info(s::GadgetSnapshot)
    subbase = string(s.subbase)::String
    return read_info(isfile(subbase) ? subbase : string(subbase, ".0"))
end

# The type under which the blocks of halos (0) and subhalos (1) are stored in the subfind files.
_subfind_type(::Union{Halo,Halos}) = 0
_subfind_type(::Union{Subhalo,Subhalos}) = 1
_subfind_kind(::Union{Halo,Halos}) = "halos"
_subfind_kind(::Union{Subhalo,Subhalos}) = "subhalos"

# Checks that the blocks are in the subfind output of the snapshot as blocks of the halos or subhalos of `halos`.
function _check_subfind_blocks(halos, s::GadgetSnapshot, propstrings)
    info = _subfind_info(s)
    type = _subfind_type(halos)
    for propstring in propstrings
        i = findfirst(line -> line.block_name == propstring, info)
        isnothing(i) &&
            throw(ArgumentError("the block $propstring is not in the subfind output of snapshot $(s.id)"))
        info[i].is_present[type + 1] == 1 || throw(
            ArgumentError(
                "the block $propstring of the subfind output of snapshot $(s.id) is not a block of " *
                _subfind_kind(halos),
            ),
        )
    end
    return nothing
end

function _check_subdata(s::GadgetSnapshot)
    has_subdata(s) || throw(ArgumentError("snapshot $(s.id) has no subfind output"))
    return nothing
end

# The first IDs of the halos and subhalos in the subfind files of the snapshot, which are kept in the cache of the
# simulation for each snapshot ID.
function _start_indices(s::GadgetSnapshot)
    cache = CosmoReaderBase.get_config(get_simulation(s)).cache
    s.id isa Integer || return _new_start_indices(s, cache)
    return _cached!(() -> _new_start_indices(s, cache), cache, Val(:startindices), Int(s.id))
end

function _new_start_indices(s::GadgetSnapshot, cache::GadgetCache)
    s.id isa Integer || return StartIndices()
    halo_inds = _cached_halo_start_indices(cache)
    isnothing(halo_inds) && return StartIndices()
    subhalo_inds = _cached_subhalo_start_indices(cache)
    isnothing(subhalo_inds) && return StartIndices()
    nfiles = Int(_subfind_header(s).num_files)
    halo_starts = _start_indices_row(halo_inds, s.id, nfiles)
    subhalo_starts = _start_indices_row(subhalo_inds, s.id, nfiles)
    (isnothing(halo_starts) || isnothing(subhalo_starts)) && return StartIndices()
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
            "the start index files in the cache directory hold $nstored subfind files for snapshot $id, which has " *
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


# The matrix of the first indices of the halos or subhalos in the cache, which is loaded from the file in the cache
# directory created by `create_halo_subhalo_start_indices` if it is not loaded yet, or `nothing` if there is none.
# That there is no file is stored as `NO_START_INDICES`, so that the file is looked for once until `clear_cache!`.
_cached_halo_start_indices(cache::GadgetCache) =
    _cached_start_indices(cache, :halo_start_indices, "first_indices_halos")
_cached_subhalo_start_indices(cache::GadgetCache) =
    _cached_start_indices(cache, :subhalo_start_indices, "first_indices_subhalos")

const NO_START_INDICES = Matrix{Int32}(undef, 0, 0)

function _cached_start_indices(cache::GadgetCache, field::Symbol, filename)
    inds = @lock cache.lock begin
        inds = getfield(cache, field)::Union{Nothing,Matrix{Int32}}
        if isnothing(inds)
            inds = something(_load_start_indices(cache.dir, filename), NO_START_INDICES)
            setfield!(cache, field, inds)
        end
        inds
    end
    return inds === NO_START_INDICES ? nothing : inds
end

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

"""
    _get_halo(haloid::GadgetIO.HaloID, s::GadgetSnapshot)

Returns the `Halo` of a given halo ID and a snapshot. The halo ID has to be one of the snapshot: it is not checked
against the subfind output.

This is not exported.
"""
function _get_halo(haloid::HaloID, s::GadgetSnapshot)
    Halo(s, _get_halo_id(haloid, s), Dict{Symbol,Any}(:haloid => haloid))
end

"""
    _get_subhalo(haloid::GadgetIO.HaloID, s::GadgetSnapshot)

Returns the `Subhalo` of a given subhalo ID and a snapshot. The subhalo ID has to be one of the snapshot: it is not
checked against the subfind output.

This is not exported.
"""
function _get_subhalo(haloid::HaloID, s::GadgetSnapshot)
    Subhalo(s, _get_subhalo_id(haloid, s), Dict{Symbol,Any}(:haloid => haloid))
end


"""
    create_halo_subhalo_start_indices(sim::GadgetSimulation)
    create_halo_subhalo_start_indices(sim::GadgetSimulation, destdir)

Creates two files `first_indices_halos` and `first_indices_subhalos` at the destination directory containing the first
index of halos and subhalos in each snapshot and subfile of the simulation.

If only the simulation is passed, `sim.config.cache.dir` is used as the directory and the path
is created if it does not exist. The cache of the simulation then uses the new files, also if it has looked for
them before.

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
    cache = CosmoReaderBase.get_config(sim).cache
    @lock cache.lock begin
        cache.halo_start_indices = nothing
        cache.subhalo_start_indices = nothing
        @atomic cache.startindices = empty(cache.startindices)
    end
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
    dir = CosmoReaderBase.get_config(sim).cache.dir
    isnothing(dir) && throw(
        ArgumentError(
            "the simulation has no cache directory; pass the directory for the files as the second argument",
        ),
    )
    return create_halo_subhalo_start_indices(sim, dir)
end


function CosmoReaderBase.read_particle_ids(halo::Halo{<:GadgetSnapshot}; verbose=false)
    id = get_haloid(halo)
    read_ids_in_halo(get_snapshot(halo).subbase |> string, id; halo_type=1, verbose)
end

function CosmoReaderBase.read_particle_ids(halo::Subhalo{<:GadgetSnapshot}; verbose=false)
    id = get_haloid(halo)
    read_ids_in_halo(get_snapshot(halo).subbase |> string, id; halo_type=2, verbose)
end

"""
    CosmoReaderBase.read_prop(halo::AbstractHalo{<:GadgetSnapshot}, block::AbstractString; units=:sim, unitful=false)

Returns the value of the block of the subfind output of the halo in simulation units.

The block has no entry in the configuration of the halo properties that gives its units, so `units` has to be `:sim`
and `unitful` has to be `false`. The value is not cached.

# Keyword arguments
- `verbose::Bool=false`: whether the output should be verbose or not
"""
function CosmoReaderBase.read_prop(
    halo::AbstractHalo{<:GadgetSnapshot},
    propstring::AbstractString;
    units::Symbol=:sim,
    unitful::Bool=false,
    verbose::Bool=false,
)
    units === :sim || throw(
        ArgumentError("the block $propstring can only be read in simulation units, not with units=:$units"),
    )
    unitful &&
        throw(ArgumentError("the block $propstring can only be read without units, not with unitful=true"))
    return CosmoReaderBase.read_prop_simunits(halo, propstring; verbose)
end

function get_propstring(halo::Halo{<:GadgetSnapshot}, prop::Symbol)
    config = halo |> get_snapshot |> get_simulation |> CosmoReaderBase.get_config
    return config.halo_config[prop]
end

function get_propstring(halo::Subhalo{<:GadgetSnapshot}, prop::Symbol)
    config = halo |> get_snapshot |> get_simulation |> CosmoReaderBase.get_config
    return config.subhalo_config[prop]
end

function CosmoReaderBase.read_prop_simunits(halo::AbstractHalo{<:GadgetSnapshot}, prop::Symbol; kwargs...)
    propstring = get_propstring(halo, prop)
    val = CosmoReaderBase.read_prop_simunits(halo, propstring; kwargs...)

    halo_config = _get_halo_config(halo)
    rownames = get(halo_config.rownames, prop, nothing)
    return isnothing(rownames) ? val : NamedRowArray(val, rownames)
end

function CosmoReaderBase.read_prop_simunits(
    halo::AbstractHalo{<:GadgetSnapshot},
    propstring::AbstractString;
    verbose=false,
)
    s = get_snapshot(halo)
    _check_subfind_blocks(halo, s, (propstring,))
    return read_halo_prop(string(s.subbase), propstring, get_haloid(halo); verbose)
end

function CosmoReaderBase.convert_halo_prop(
    val,
    prop::Symbol,
    halo::AbstractHalo{<:GadgetSnapshot};
    units::Symbol,
    unitful::Bool,
)
    s = get_snapshot(halo)
    snapparams = _get_snapparams(s)
    halo_config = _get_halo_config(halo)
    propexp = halo_config.dist_exponents
    return CosmoReaderBase.convert_sim_to(val, prop, halo_config.units, snapparams; propexp, units, unitful)
end

CosmoReaderBase.has_prop(halo::AbstractHalo{<:GadgetSnapshot}, prop::Symbol) =
    haskey(_get_halo_config(halo), prop)


function CosmoReaderBase.get_subhalos(halo::Halo{<:GadgetSnapshot})
    fsub = read_prop(halo, "FSUB")
    nsub = read_prop(halo, "NSUB")

    snapshot = get_snapshot(halo)
    return Subhalo.((snapshot,), fsub:(fsub + nsub - 1))
end

function CosmoReaderBase.get_halo(subhalo::Subhalo{<:GadgetSnapshot})
    grnr = read_prop(subhalo, "GRNR")
    snapshot = get_snapshot(subhalo)
    return Halo(snapshot, grnr)
end

# SSUB is the index of the parent subhalo among the subhalos of the halo, and the main subhalo is its own parent.
function CosmoReaderBase.get_parent_subhalo(subhalo::Subhalo{<:GadgetSnapshot})
    ssub = read_prop(subhalo, "SSUB")
    fsub = read_prop(get_halo(subhalo), "FSUB")
    parentid = fsub + ssub
    parentid == subhalo.id && return nothing
    return Subhalo(get_snapshot(subhalo), parentid)
end

function CosmoReaderBase.get_main_subhalo(halo::Halo{<:GadgetSnapshot})
    iszero(read_prop(halo, "NSUB")) && return nothing
    fsub = read_prop(halo, "FSUB")
    return Subhalo(get_snapshot(halo), fsub)
end

function _get_halo_config(
    halo::Union{Halo{<:GadgetSnapshot},Halos{<:GadgetSnapshot}},
    c=CosmoReaderBase.get_config(get_simulation(get_snapshot(halo))),
)
    return c.halo_config
end

function _get_halo_config(
    halo::Union{Subhalo{<:GadgetSnapshot},Subhalos{<:GadgetSnapshot}},
    c=CosmoReaderBase.get_config(get_simulation(get_snapshot(halo))),
)
    return c.subhalo_config
end

# Reads the properties of all halos or subhalos (`ids === nothing`) or of those with the IDs `ids`, in their order.
# The IDs can be unsorted and repeated.
# The halos hold their IDs as `:id` and their `GadgetIO.HaloID`s as `:haloid`.
function _read_halos!(
    halos::AbstractHalos,
    s::GadgetSnapshot,
    props::AbstractVector{Symbol},
    ids::Union{Nothing,AbstractVector},
    config;
    units::Symbol=:physical,
    unitful::Bool=false,
    verbose::Bool=false,
)
    subbase = string(s.subbase)::String

    params = _get_snapparams(s)
    halo_config = _get_halo_config(halos, config)
    simunits = halo_config.units
    propexp = halo_config.dist_exponents

    h = _subfind_header(s)
    total = halos isa Halos ? h.tothalos : h.totsubhalos
    what = halos isa Halos ? "halo" : "subhalo"
    field = halos isa Halos ? Val(:halos) : Val(:subhalos)
    readprops = filter(prop -> prop !== :id && prop !== :haloid, props)
    propstrings = String[halo_config[prop] for prop in readprops]
    _check_subfind_blocks(halos, s, propstrings)

    si = _start_indices(s)
    if isnothing(ids)
        idvals = 0:(total - 1)
        # all headers are needed, so they are read in one parallel pass
        _read_start_indices!(si, s, Int(h.num_files) - 1)
        haloids = _haloids_from_ids(s, si, idvals, field)
        vals = _read_subfind_all(subbase, propstrings)
    else
        # the values are stored in vectors with the order of the IDs
        idvals = _vector(ids)
        foreach(id -> _check_id(id, total, what, s), idvals)
        haloids, vals =
            _read_subfind_ids(subbase, propstrings, idvals, s, si, field, _subfind_type(halos); verbose)
    end

    # the IDs are the 0-based indices of the (sub)halos in the snapshot
    halos[:id] = collect(idvals)
    halos[:haloid] = haloids
    for (prop, val) in zip(readprops, vals)
        val = CosmoReaderBase.convert_sim_to!(val, prop, simunits, params; units, unitful, propexp)
        rownames = get(halo_config.rownames, prop, nothing)
        halos[prop] = isnothing(rownames) ? val : NamedRowArray(val, rownames)
    end

    return halos
end

function CosmoReaderBase.read_halos(snapshot::GadgetSnapshot, props::AbstractVector{Symbol}; kwargs...)
    halos = Halos(snapshot)
    config = snapshot |> get_simulation |> CosmoReaderBase.get_config
    return _read_halos!(halos, snapshot, props, nothing, config; kwargs...)
end

function CosmoReaderBase.read_subhalos(snapshot::GadgetSnapshot, props::AbstractVector{Symbol}; kwargs...)
    subhalos = Subhalos(snapshot)
    config = snapshot |> get_simulation |> CosmoReaderBase.get_config
    return _read_halos!(subhalos, snapshot, props, nothing, config; kwargs...)
end

function CosmoReaderBase.read_halos(
    snapshot::GadgetSnapshot,
    props::AbstractVector{Symbol},
    ids::AbstractVector;
    kwargs...,
)
    halos = Halos(snapshot)
    config = snapshot |> get_simulation |> CosmoReaderBase.get_config
    return _read_halos!(halos, snapshot, props, ids, config; kwargs...)
end

function CosmoReaderBase.read_subhalos(
    snapshot::GadgetSnapshot,
    props::AbstractVector{Symbol},
    ids::AbstractVector;
    kwargs...,
)
    subhalos = Subhalos(snapshot)
    config = snapshot |> get_simulation |> CosmoReaderBase.get_config
    return _read_halos!(subhalos, snapshot, props, ids, config; kwargs...)
end

# The values of the blocks `propstrings` of all halos or subhalos.
function _read_subfind_all(subbase, propstrings)
    # each task writes the values of one block into its own slot
    vals = Vector{Any}(undef, length(propstrings))
    Threads.@threads for i in eachindex(propstrings, vals)
        vals[i] = read_subfind(subbase, propstrings[i])
    end
    return vals
end

# The HaloIDs of the halos or subhalos with the 0-based IDs `ids` and the values of the blocks `propstrings` of them,
# in the order of `ids`. All blocks are read at once at the positions in the files that the HaloIDs give.
function _read_subfind_ids(
    subbase,
    propstrings,
    ids,
    s::GadgetSnapshot,
    si::StartIndices,
    field::Val,
    parttype;
    verbose,
)
    # strictly increasing IDs are read as they are
    sortedids = issorted(ids; lt=(<=)) ? ids : sort!(unique(ids))
    sortedhaloids = _haloids_from_ids(s, si, sortedids, field)
    read_positions = _read_positions(sortedhaloids)
    data =
        isempty(propstrings) ? Dict{String,Any}() :
        read_blocks_filtered(subbase, copy(propstrings); read_positions, parttype, verbose)
    vals = Any[data[propstring] for propstring in propstrings]
    sortedids === ids && return sortedhaloids, vals
    inds = [searchsortedfirst(sortedids, id) for id in ids]
    return sortedhaloids[inds], Any[ndims(val) == 1 ? val[inds] : val[:, inds] for val in vals]
end


# The positions to read in each subfind file in the format of `GadgetIO.read_blocks_filtered`, i.e., the 0-based
# indices at which runs of consecutive halos start and the lengths of the runs, for the HaloIDs sorted by file and
# index.
function _read_positions(haloids::AbstractVector{HaloID})
    read_positions = Dict{Any,Any}("N_part" => length(haloids))
    for haloid in haloids
        positions = get!(() -> Dict("index" => Int[], "n_to_read" => Int[]), read_positions, haloid.file)
        index = positions["index"]
        n_to_read = positions["n_to_read"]
        if !isempty(index) && last(index) + last(n_to_read) == haloid.id - 1
            n_to_read[end] += 1
        else
            push!(index, haloid.id - 1)
            push!(n_to_read, 1)
        end
    end
    return read_positions
end
