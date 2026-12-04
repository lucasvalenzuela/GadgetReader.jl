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
_get_haloid(halo::Halo{<:GadgetSnapshot}) = _get_halo_haloid(halo.id, get_snapshot(halo))
_get_haloid(halo::Subhalo{<:GadgetSnapshot}) = _get_subhalo_haloid(halo.id, get_snapshot(halo))


"""
    get_haloid(halo::AbstractHalo{<:GadgetSnapshot})

Returns the `GadgetIO.HaloID` of the halo.

This function makes use of the cache if available or otherwise reads the individual subfiles.
The `HaloID` is also cached in the `halo` object itself.

This is not exported.
"""
function get_haloid(halo::AbstractHalo{<:GadgetSnapshot})
    if haskey(halo.props, :haloid)
        haloid = halo.props[:haloid]
    else
        haloid = _get_haloid(halo)
        halo.props[:haloid] = haloid
    end

    return haloid
end

# The subfind information of the snapshot, which is read the first time it is needed for a snapshot ID and then taken
# from the cache of the simulation. Snapshots of the same ID have the same subfind output.
function _subfind_info(s::GadgetSnapshot)
    cache = CosmoReaderBase.get_config(get_simulation(s)).cache
    s.id isa Integer || return _read_subfind_info(s, cache)
    return _cached!(() -> _read_subfind_info(s, cache), cache, Val(:subfind), Int(s.id))
end

function _read_subfind_info(s::GadgetSnapshot, cache::GadgetCache)
    has_subdata(s) || throw(ArgumentError("snapshot $(s.id) has no subfind output"))
    subbase = string(s.subbase)::String
    h = read_subfind_header(subbase)
    nfiles = Int(h.num_files)
    halo_starts = _start_indices_row(_cached_halo_start_indices(cache), s.id, nfiles)
    subhalo_starts = _start_indices_row(_cached_subhalo_start_indices(cache), s.id, nfiles)
    if isnothing(halo_starts) || isnothing(subhalo_starts)
        halo_starts, subhalo_starts = _read_start_indices(subbase, nfiles)
    end
    return SubfindInfo(h, nfiles, h.tothalos, h.totsubhalos, halo_starts, subhalo_starts)
end

# The first indices of the snapshot in the matrix created by `create_halo_subhalo_start_indices`, or `nothing` if the
# matrix does not hold them.
_start_indices_row(::Nothing, _, _) = nothing
function _start_indices_row(inds::AbstractMatrix, id, nfiles)
    row = id + 1
    (row in axes(inds, 1) && size(inds, 2) == nfiles && inds[row, 1] != -1) || return nothing
    return Vector{Int}(inds[row, :])
end

# The first indices of the halos and subhalos in each subfind file, read from the headers of the files.
function _read_start_indices(subbase::String, nfiles::Int)
    nhalos = zeros(Int, nfiles)
    nsubhalos = zeros(Int, nfiles)
    # the halos of the last file are not needed for the first indices
    Threads.@threads for ifile in 0:(nfiles - 2)
        h = read_subfind_header(string(subbase, ".", ifile))
        nhalos[ifile + 2] = h.nhalos
        nsubhalos[ifile + 2] = h.nsubhalos
    end
    return cumsum!(nhalos, nhalos), cumsum!(nsubhalos, nsubhalos)
end

function _check_id(id, total, what, s::GadgetSnapshot)
    0 <= id < total ||
        throw(ArgumentError("the $what ID $id is outside of the IDs 0:$(total - 1) of snapshot $(s.id)"))
    return nothing
end

# The HaloID of the halo with the 0-based ID `id`, given the first IDs of the halos in each subfind file.
function _haloid_from_start_indices(id, starts)
    ind = searchsortedlast(starts, id)
    return HaloID(ind - 1, id - starts[ind] + 1)
end

# The 0-based ID of the halo with the HaloID, given the first IDs of the halos in each subfind file and their number.
function _id_from_haloid(haloid::HaloID, starts, total, what, s::GadgetSnapshot)
    file = haloid.file
    nfiles = length(starts)
    0 <= file < nfiles || throw(
        ArgumentError("the file number $file is outside of the $nfiles subfind files of snapshot $(s.id)"),
    )
    haloid.id >= 1 || throw(
        ArgumentError("the 1-based index $(haloid.id) of the $what in subfind file $file is not positive"),
    )
    id = starts[file + 1] + haloid.id - 1
    nextstart = file == nfiles - 1 ? total : starts[file + 2]
    id < nextstart || throw(
        ArgumentError(
            "the 1-based index $(haloid.id) is beyond the $(what)s of subfind file $file of snapshot $(s.id)",
        ),
    )
    return id
end

function _get_halo_haloid(id, s::GadgetSnapshot)
    info = _subfind_info(s)
    _check_id(id, info.tothalos, "halo", s)
    return _haloid_from_start_indices(id, info.halo_starts)
end
function _get_subhalo_haloid(id, s::GadgetSnapshot)
    info = _subfind_info(s)
    _check_id(id, info.totsubhalos, "subhalo", s)
    return _haloid_from_start_indices(id, info.subhalo_starts)
end

function _get_halo_id(haloid::HaloID, s::GadgetSnapshot)
    info = _subfind_info(s)
    return _id_from_haloid(haloid, info.halo_starts, info.tothalos, "halo", s)
end
function _get_subhalo_id(haloid::HaloID, s::GadgetSnapshot)
    info = _subfind_info(s)
    return _id_from_haloid(haloid, info.subhalo_starts, info.totsubhalos, "subhalo", s)
end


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

Returns the `Halo` of a given halo ID and a snapshot.

This is not exported.
"""
function _get_halo(haloid::HaloID, s::GadgetSnapshot)
    Halo(s, _get_halo_id(haloid, s), Dict{Symbol,Any}(:haloid => haloid))
end

"""
    _get_subhalo(haloid::GadgetIO.HaloID, s::GadgetSnapshot)

Returns the `Subhalo` of a given subhalo ID and a snapshot.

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

The values are saved as an `nsnapshots×nsubfiles` `Matrix{Int32}` and can be read as:
```julia
io = open(filename, "r")
nsnapshots = read(io, Int32)
nsubfiles = read(io, Int32)
fi_halos = read!(io, Matrix{Int32}(undef, nsnapshots, nsubfiles))
close(io)

# get first index of snapshot 10, subfile 4
snap = 10, subfile = 4
fi_halos[snap + 1, subfile + 1] # convert to 1-index based
```

Note that the number of snapshots is determined as `max_snapshot_id + 1`.
"""
function create_halo_subhalo_start_indices(sim::GadgetSimulation, destdir)
    lastsnap = get_last_snapshot(sim; forcesub=true)
    nsnaps = lastsnap.id + 1
    h = read_subfind_header(lastsnap.subbase)

    nhalos = fill(Int32(-1), nsnaps, h.num_files)
    nsubhalos = fill(Int32(-1), nsnaps, h.num_files)

    for snapshot in snapshots(sim; forcesub=true)
        snapshotid = snapshot.id
        imatrix = snapshotid + 1
        @info "Reading snapshot $snapshotid"

        h = read_subfind_header(snapshot.subbase)
        nfiles = h.num_files

        nhalos[imatrix, 1] = 0
        nsubhalos[imatrix, 1] = 0
        for ifile in 0:(nfiles - 2)
            iarr = ifile + 2
            h = read_subfind_header(string(snapshot.subbase, ".", ifile))
            nhalos[imatrix, iarr] = nhalos[imatrix, iarr - 1] + h.nhalos
            nsubhalos[imatrix, iarr] = nsubhalos[imatrix, iarr - 1] + h.nsubhalos
        end
    end

    mkpath(destdir)
    destfile_halos = joinpath(destdir, "first_indices_halos")
    destfile_subhalos = joinpath(destdir, "first_indices_subhalos")

    io_halos = open(destfile_halos, "w")
    write(io_halos, Int32(nsnaps))
    write(io_halos, Int32(h.num_files))
    write(io_halos, nhalos)
    close(io_halos)

    io_subhalos = open(destfile_subhalos, "w")
    write(io_subhalos, Int32(nsnaps))
    write(io_subhalos, Int32(h.num_files))
    write(io_subhalos, nsubhalos)
    close(io_subhalos)

    # the cache loads the new files when it next needs the matrices
    cache = CosmoReaderBase.get_config(sim).cache
    @lock cache.lock begin
        cache.halo_start_indices = nothing
        cache.subhalo_start_indices = nothing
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
    CosmoReaderBase.read_prop(halo::AbstractHalo{<:GadgetSnapshot}, prop::AbstractString)

Returns the halo property without unit conversion.

This function does not cache the value.

# Keyword arguments
- `verbose::Bool=false`: whether the output should be verbose or not
"""
function CosmoReaderBase.read_prop(
    halo::AbstractHalo{<:GadgetSnapshot},
    propstring::AbstractString;
    units::Symbol=:physical, # leave this here so they don't get passed on to called methods
    unitful::Bool=false,
    kwargs...,
)
    CosmoReaderBase.read_prop_simunits(halo, propstring; kwargs...)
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
    subbase = string(s.subbase)

    haloid = get_haloid(halo)
    val = read_halo_prop(subbase, propstring, haloid; verbose)

    return val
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

function CosmoReaderBase.get_parent_subhalo(subhalo::Subhalo{<:GadgetSnapshot})
    ssub = read_prop(subhalo, "SSUB")
    halo = get_halo(subhalo)
    fsub = read_prop(halo, "FSUB")

    snapshot = get_snapshot(subhalo)
    return Subhalo(snapshot, fsub + ssub)
end

function CosmoReaderBase.get_main_subhalo(halo::Halo{<:GadgetSnapshot})
    fsub = read_prop(halo, "FSUB")
    snapshot = get_snapshot(halo)
    return Subhalo(snapshot, fsub)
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

    info = _subfind_info(s)
    total = halos isa Halos ? info.tothalos : info.totsubhalos
    starts = halos isa Halos ? info.halo_starts : info.subhalo_starts
    what = halos isa Halos ? "halo" : "subhalo"
    if isnothing(ids)
        haloids_of = 0:(total - 1)
    else
        foreach(id -> _check_id(id, total, what, s), ids)
        haloids_of = ids
    end
    haloids = HaloID[_haloid_from_start_indices(id, starts) for id in haloids_of]

    # each task writes the values of one property into its own slot
    readprops = filter(!=(:id), props)
    vals = Vector{Any}(undef, length(readprops))
    Threads.@threads for i in eachindex(readprops, vals)
        prop = readprops[i]
        propstring = halo_config[prop]
        val =
            isnothing(ids) ? read_subfind(subbase, propstring) :
            read_subfind(subbase, propstring, ids; verbose)
        val = CosmoReaderBase.convert_sim_to!(val, prop, simunits, params; units, unitful, propexp)
        rownames = get(halo_config.rownames, prop, nothing)
        vals[i] = isnothing(rownames) ? val : NamedRowArray(val, rownames)
    end

    # the IDs are the 0-based indices of the (sub)halos in the snapshot
    halos[:id] = collect(haloids_of)
    halos[:haloid] = haloids
    for (prop, val) in zip(readprops, vals)
        halos[prop] = val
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
