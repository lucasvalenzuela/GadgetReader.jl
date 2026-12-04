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

function _get_halo_id(haloid::HaloID, s::GadgetSnapshot)
    inds = _cached_halo_start_indices(CosmoReaderBase.get_config(get_simulation(s)).cache)
    return _get_halo_id(haloid, s, isnothing(inds) ? _read_halo_start_indices(s, haloid.file) : inds)
end
function _get_subhalo_id(haloid::HaloID, s::GadgetSnapshot)
    inds = _cached_subhalo_start_indices(CosmoReaderBase.get_config(get_simulation(s)).cache)
    return _get_halo_id(haloid, s, isnothing(inds) ? _read_subhalo_start_indices(s, haloid.file) : inds)
end

function _get_halo_id(haloid::HaloID, s::GadgetSnapshot, arr::AbstractVector)
    arr[haloid.file + 1] + haloid.id - 1
end

function _get_halo_id(haloid::HaloID, s::GadgetSnapshot, arr::AbstractMatrix)
    arr[s.id + 1, haloid.file + 1] + haloid.id - 1
end

function _get_halo_haloid(id, s::GadgetSnapshot)
    _check_id(id, read_subfind_header(s).tothalos, "halo", s)
    inds = _cached_halo_start_indices(CosmoReaderBase.get_config(get_simulation(s)).cache)
    return _get_haloid(id, s, isnothing(inds) ? _read_halo_subhalo_start_indices_for_halo_id(s, id) : inds)
end
function _get_subhalo_haloid(id, s::GadgetSnapshot)
    _check_id(id, read_subfind_header(s).totsubhalos, "subhalo", s)
    inds = _cached_subhalo_start_indices(CosmoReaderBase.get_config(get_simulation(s)).cache)
    return _get_haloid(id, s, isnothing(inds) ? _read_halo_subhalo_start_indices_for_subhalo_id(s, id) : inds)
end

function _check_id(id, total, what, s::GadgetSnapshot)
    0 <= id < total ||
        throw(ArgumentError("the $what ID $id is outside of the IDs 0:$(total - 1) of snapshot $(s.id)"))
    return nothing
end

function _get_haloid(id, s::GadgetSnapshot, nhalos::AbstractVector)
    ind = findfirst(>(id), nhalos)
    ind = isnothing(ind) ? length(nhalos) : ind - 1 # for halos in the last subfile
    ind_in_file = id - nhalos[ind] + 1
    return HaloID(ind - 1, ind_in_file)
end
function _get_haloid(id, s::GadgetSnapshot, nhalos::AbstractMatrix)
    ind = searchsortedlast(@view(nhalos[s.id + 1, :]), id)
    ind_in_file = id - nhalos[s.id + 1, ind] + 1
    return HaloID(ind - 1, ind_in_file)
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
    _read_halo_subhalo_start_indices(s::GadgetSnapshot) -> Tuple

Returns two arrays with the first halo/subhalo index in every subfind file of the given snapshot.
"""
function _read_halo_subhalo_start_indices(s::GadgetSnapshot, nfile::Integer)
    nhalos, nsubhalos, nfilecurrent = _read_halo_subhalo_start_indices_arrays(s)

    if nfile > nfilecurrent[1]
        _read_halo_subhalo_start_indices!(
            nhalos,
            nsubhalos,
            nfilecurrent[1],
            s::GadgetSnapshot,
            nfile::Integer,
        )
        nfilecurrent[1] = nfile
    end

    return nhalos, nsubhalos
end

function _read_halo_subhalo_start_indices(s::GadgetSnapshot)
    h1 = read_subfind_header(s.subbase)
    nfile = h1.num_files - 1
    _read_halo_subhalo_start_indices(s::GadgetSnapshot, nfile)
end

function _read_halo_subhalo_start_indices!(nhalos, nsubhalos, nfilecurrent, s::GadgetSnapshot, nfile::Integer)
    n = nfile - nfilecurrent
    tmp_nhalos = Vector{Int32}(undef, n)
    tmp_nsubhalos = Vector{Int32}(undef, n)
    Threads.@threads for i in eachindex(tmp_nhalos, tmp_nsubhalos)
        ifile = nfilecurrent + i - 1
        h = read_subfind_header(string(s.subbase, ".", ifile))
        tmp_nhalos[i] = h.nhalos
        tmp_nsubhalos[i] = h.nsubhalos
    end

    for i in eachindex(tmp_nhalos, tmp_nsubhalos)
        ifile = nfilecurrent + i
        nhalos[ifile + 1] = nhalos[ifile] + tmp_nhalos[i]
        nsubhalos[ifile + 1] = nsubhalos[ifile] + tmp_nsubhalos[i]
    end
end

_read_halo_start_indices(s::GadgetSnapshot) = _read_halo_subhalo_start_indices(s)[1]
_read_subhalo_start_indices(s::GadgetSnapshot) = _read_halo_subhalo_start_indices(s)[2]
_read_halo_start_indices(s::GadgetSnapshot, nfile::Integer) = _read_halo_subhalo_start_indices(s, nfile)[1]
_read_subhalo_start_indices(s::GadgetSnapshot, nfile::Integer) = _read_halo_subhalo_start_indices(s, nfile)[2]

function _read_halo_subhalo_start_indices_for_halo_id(s::GadgetSnapshot, id::Integer)
    nhalos, nsubhalos, nfilecurrent = _read_halo_subhalo_start_indices_arrays(s)

    if nhalos[nfilecurrent[1] + 1] < id + 1 && nfilecurrent[1] + 1 < length(nhalos)
        ifile = nfilecurrent[1]
        while nhalos[ifile + 1] < id + 1 && ifile + 1 < length(nhalos)
            h = read_subfind_header(string(s.subbase, ".", ifile))
            nhalos[ifile + 2] = nhalos[ifile + 1] + h.nhalos
            nsubhalos[ifile + 2] = nsubhalos[ifile + 1] + h.nsubhalos
            ifile += 1
        end
        nfilecurrent[1] = ifile
    end

    return nhalos
end
function _read_halo_subhalo_start_indices_for_subhalo_id(s::GadgetSnapshot, id::Integer)
    nhalos, nsubhalos, nfilecurrent = _read_halo_subhalo_start_indices_arrays(s)

    if nsubhalos[nfilecurrent[1] + 1] < id + 1 && nfilecurrent[1] + 1 < length(nsubhalos)
        ifile = nfilecurrent[1]
        while nsubhalos[ifile + 1] < id + 1 && ifile + 1 < length(nsubhalos)
            h = read_subfind_header(string(s.subbase, ".", ifile))
            nhalos[ifile + 2] = nhalos[ifile + 1] + h.nhalos
            nsubhalos[ifile + 2] = nsubhalos[ifile + 1] + h.nsubhalos
            ifile += 1
        end
        nfilecurrent[1] = ifile
    end

    return nsubhalos
end

_read_halo_subhalo_start_indices_arrays(s::GadgetSnapshot) =
    @lock MEMOIZE_LOCK _memoized_halo_subhalo_start_indices_arrays(s)

@memoize function _memoized_halo_subhalo_start_indices_arrays(s::GadgetSnapshot)
    h1 = read_subfind_header(s.subbase)
    nfiles = h1.num_files
    nfiles == 1 && return Int64[0], Int64[0], [0]

    nhalos = Vector{Int64}(undef, nfiles)
    nsubhalos = Vector{Int64}(undef, nfiles)
    nhalos[1] = 0
    nhalos[2] = h1.nhalos
    nsubhalos[1] = 0
    nsubhalos[2] = h1.nsubhalos
    nfilecurrent = [1] # highest file number that has known IDs
    return nhalos, nsubhalos, nfilecurrent
end


"""
    create_halo_subhalo_start_indices(sim::GadgetSimulation)
    create_halo_subhalo_start_indices(sim::GadgetSimulation, destdir)

Creates two files `first_indices_halos` and `first_indices_subhalos` at the destination directory containing the first
index of halos and subhalos in each snapshot and subfile of the simulation.

If only the simulation is passed, `sim.config.cache.dir` is used as the directory and the path
is created if it does not exist.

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
end

create_halo_subhalo_start_indices(sim::GadgetSimulation) =
    create_halo_subhalo_start_indices(sim, sim.config.cache.dir)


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
    val = read_halo_prop(subbase, propstring, haloid; verbose=false)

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

# The first indices of the halos or subhalos in each subfind file of the snapshot, from the cache of the simulation if
# it holds them, else read from the headers of all subfind files.
function _all_start_indices(halos::AbstractHalos, s::GadgetSnapshot, config)
    inds =
        halos isa Halos ? _cached_halo_start_indices(config.cache) :
        _cached_subhalo_start_indices(config.cache)
    isnothing(inds) || return view(inds, s.id + 1, :)
    nhalos, nsubhalos = _read_halo_subhalo_start_indices(s)
    return halos isa Halos ? nhalos : nsubhalos
end

# The HaloID of the halo with the 0-based ID `id`, given the first indices of the halos in each subfind file.
function _haloid_from_start_indices(id, starts)
    ind = searchsortedlast(starts, id)
    return HaloID(ind - 1, id - starts[ind] + 1)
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

    h = read_subfind_header(s)
    total = halos isa Halos ? h.tothalos : h.totsubhalos
    what = halos isa Halos ? "halo" : "subhalo"
    if isnothing(ids)
        haloids_of = 0:(total - 1)
    else
        foreach(id -> _check_id(id, total, what, s), ids)
        haloids_of = ids
    end
    starts = _all_start_indices(halos, s, config)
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
