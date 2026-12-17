# The header of the subfind output of the snapshot, which is read the first time it is needed for a snapshot ID and
# then taken from the cache of the simulation. Snapshots of the same ID have the same subfind output.
function _subfind_header(s::GadgetSnapshot)
    _check_subdata(s)
    return _cached!(() -> _read_subfind_header(s), _cache(get_simulation(s)).subfindheaders, s.id)
end

_read_subfind_header(s::GadgetSnapshot) = read_subfind_header(string(s.subbase)::String)

# The info block of the subfind output of the snapshot, which lists its blocks and whether they are blocks of halos or
# of subhalos, from the cache of the simulation like the header.
function _subfind_info(s::GadgetSnapshot)
    _check_subdata(s)
    return _cached!(() -> _read_subfind_info(s), _cache(get_simulation(s)).subfindinfos, s.id)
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

# The names of the blocks in the subfind output of the snapshot, as blocks of the halos or subhalos of `halos`. A
# block that the output does not have is replaced by the first of its alternatives in the config that it has.
function _subfind_blocks(halos, s::GadgetSnapshot, propstrings)
    info = _subfind_info(s)
    type = _subfind_type(halos)
    alternatives = CosmoReaderBase.get_config(get_simulation(s)).subfind_block_alternatives
    return map(propstrings) do propstring
        _has_subfind_block(info, propstring, type) && return String(propstring)
        for alternative in get(alternatives, propstring, String[])
            _has_subfind_block(info, alternative, type) && return alternative
        end
        candidates = [propstring; get(alternatives, propstring, String[])]
        names = join(candidates, " or ")
        any(line -> line.block_name in candidates, info) && throw(
            ArgumentError(
                "the block $names of the subfind output of snapshot $(s.id) is not a block of " *
                _subfind_kind(halos),
            ),
        )
        throw(ArgumentError("the block $names is not in the subfind output of snapshot $(s.id)"))
    end
end

_has_subfind_block(info, block, type) =
    any(line -> line.block_name == block && line.is_present[type + 1] == 1, info)

function _check_subdata(s::GadgetSnapshot)
    has_subdata(s) || throw(ArgumentError("snapshot $(s.id) has no subfind output"))
    return nothing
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
    CosmoReaderBase.read_prop(halo::AbstractHalo{<:GadgetSnapshot}, block::AbstractString; kwargs...)

Returns the value of the block of the subfind output of the halo in simulation units, also for blocks that the
config of the halos or subhalos does not have. A block that the subfind output does not have is read under the first
of its alternatives in the config that the output has, see the keyword argument `subfind_block_alternatives` of
[`GadgetReaderConfig`](@ref), and `has_prop(halo, block)` returns whether the halo has the block or one of these
alternatives. The value is not cached.

# Keyword arguments
- `units::Symbol=:sim`: has to be `:sim`, since the units of the block are not known
- `unitful::Bool=false`: has to be `false`
- `verbose::Bool=false`: whether GadgetIO prints what it reads

# Examples
```jldoctest
julia> read_prop(Halo(get_snapshot(sim, 2), 1), "MCRI")
2.2f0
```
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

function _propstring(halo::Halo{<:GadgetSnapshot}, prop::Symbol)
    config = halo |> get_snapshot |> get_simulation |> CosmoReaderBase.get_config
    _assert_prop_available(config.halo_config, prop)
    return config.halo_config[prop]
end

function _propstring(halo::Subhalo{<:GadgetSnapshot}, prop::Symbol)
    config = halo |> get_snapshot |> get_simulation |> CosmoReaderBase.get_config
    _assert_prop_available(config.subhalo_config, prop)
    return config.subhalo_config[prop]
end

function CosmoReaderBase.read_prop_simunits(halo::AbstractHalo{<:GadgetSnapshot}, prop::Symbol; kwargs...)
    propstring = _propstring(halo, prop)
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
    block = only(_subfind_blocks(halo, s, (propstring,)))
    return read_halo_prop(string(s.subbase), block, get_haloid(halo); verbose)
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

# The property has to be in the config, and its block or one of its alternatives in the subfind output. The halo has
# to be one of the snapshot, as for `read_prop`.
function CosmoReaderBase.has_prop(halo::AbstractHalo{<:GadgetSnapshot}, prop::Symbol)
    s = _checked_halo_snapshot(halo)
    halo_config = _get_halo_config(halo)
    haskey(halo_config, prop) || return false
    return _has_block_or_alternative(halo, s, halo_config[prop])
end

# A block of the subfind output is read by its name or one of its alternatives, as by `read_prop(halo, block)`.
CosmoReaderBase.has_prop(halo::AbstractHalo{<:GadgetSnapshot}, block::AbstractString) =
    _has_block_or_alternative(halo, _checked_halo_snapshot(halo), block)

function _has_block_or_alternative(halo, s::GadgetSnapshot, block)
    info = _subfind_info(s)
    type = _subfind_type(halo)
    _has_subfind_block(info, block, type) && return true
    alternatives = CosmoReaderBase.get_config(get_simulation(s)).subfind_block_alternatives
    return any(alternative -> _has_subfind_block(info, alternative, type), get(alternatives, block, String[]))
end

# The snapshot of the halo, which has to have subfind output that has the halo.
function _checked_halo_snapshot(halo::AbstractHalo{<:GadgetSnapshot})
    s = get_snapshot(halo)
    _check_subdata(s)
    h = _subfind_header(s)
    if halo isa Halo
        _check_id(halo.id, h.tothalos, "halo", s)
    else
        _check_id(halo.id, h.totsubhalos, "subhalo", s)
    end
    return s
end


# The value of an integer block of the halo, e.g. an index or a number of subhalos, which GadgetIO reads as an unsigned
# integer, as an `Int`, so that the IDs of the related halos are `Int`s and differences do not wrap around.
_read_int(halo, block) = Int(read_prop(halo, block))

function CosmoReaderBase.get_subhalos(halo::Halo{<:GadgetSnapshot})
    fsub = _read_int(halo, "FSUB")
    nsub = _read_int(halo, "NSUB")
    snapshot = get_snapshot(halo)
    return Subhalo.((snapshot,), fsub:(fsub + nsub - 1))
end

CosmoReaderBase.get_halo(subhalo::Subhalo{<:GadgetSnapshot}) =
    Halo(get_snapshot(subhalo), _read_int(subhalo, "GRNR"))

# SSUB is the index of the parent subhalo among the subhalos of the halo, and the main subhalo is its own parent.
function CosmoReaderBase.get_parent_subhalo(subhalo::Subhalo{<:GadgetSnapshot})
    parentid = _read_int(get_halo(subhalo), "FSUB") + _read_int(subhalo, "SSUB")
    parentid == subhalo.id && return nothing
    return Subhalo(get_snapshot(subhalo), parentid)
end

function CosmoReaderBase.get_main_subhalo(halo::Halo{<:GadgetSnapshot})
    iszero(_read_int(halo, "NSUB")) && return nothing
    return Subhalo(get_snapshot(halo), _read_int(halo, "FSUB"))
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
    foreach(prop -> _assert_prop_available(halo_config, prop), readprops)
    propstrings = _subfind_blocks(halos, s, String[halo_config[prop] for prop in readprops])
    # a block that is requested under several identifiers is read once
    blocks = unique(propstrings)

    if isnothing(ids)
        idvals = 0:(total - 1)
    else
        # the values are stored in vectors with the order of the IDs, which are `Int`s like the IDs of all halos
        all(id -> id isa Integer && !(id isa Bool), ids) ||
            throw(ArgumentError("the IDs of the $(what)s have to be integers, but are $(repr(ids))"))
        idvals = copyto!(Vector{Int}(undef, length(ids)), ids)
        foreach(id -> _check_id(id, total, what, s), idvals)
    end

    if isempty(idvals)
        # GadgetIO reads no blocks without halos, so the values are empty arrays of the types of the blocks
        haloids = HaloID[]
        vals = [_empty_block(_subfind_info(s), block) for block in blocks]
    elseif isnothing(ids)
        si = _first_indices(s)
        # all headers are needed, so they are read in one parallel pass
        _read_first_indices!(si, s, Int(h.num_files) - 1)
        haloids = _all_haloids(si, total, field)
        vals = _read_subfind_all(subbase, blocks)
    else
        haloids, vals = _read_subfind_ids(
            subbase,
            blocks,
            idvals,
            s,
            _first_indices(s),
            field,
            _subfind_type(halos);
            verbose,
        )
    end

    # the IDs are the 0-based indices of the (sub)halos in the snapshot
    halos[:id] = collect(idvals)
    halos[:haloid] = haloids
    # the values of a block are converted once, and the identifiers of the block share them
    blockvals = Dict{String,Any}(zip(blocks, vals))
    converted = Dict{String,Any}()
    for (prop, block) in zip(readprops, propstrings)
        halos[prop] = get!(converted, block) do
            val = CosmoReaderBase.convert_sim_to!(
                blockvals[block],
                prop,
                simunits,
                params;
                units,
                unitful,
                propexp,
            )
            rownames = get(halo_config.rownames, prop, nothing)
            return isnothing(rownames) ? val : NamedRowArray(val, rownames)
        end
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
    si::FirstIndices,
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
