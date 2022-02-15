function get_haloid(halo::AbstractHalo{<:GadgetSnapshot}, prop; verbose=false)
    if haskey(halo.props, :haloid)
        id = halo.props[:haloid]
    else
        s = get_snapshot(halo)
        subbase = string(s.subbase)
        h = read_header(subbase)
        _, id = read_halo_prop_and_id(subbase, CosmoReaderBase.get_id(halo), prop, h.num_files; verbose)
        halo.props[:haloid] = id
    end

    return id
end

get_haloid(halo::Halo{<:GadgetSnapshot}; verbose=false) = get_haloid(halo, "FSUB"; verbose)
get_haloid(halo::Subhalo{<:GadgetSnapshot}; verbose=false) = get_haloid(halo, "GRNR"; verbose)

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
    return config.halo_props[prop]
end

function get_propstring(halo::Subhalo{<:GadgetSnapshot}, prop::Symbol)
    config = halo |> get_snapshot |> get_simulation |> CosmoReaderBase.get_config
    return config.subhalo_props[prop]
end

function CosmoReaderBase.read_prop_simunits(halo::AbstractHalo{<:GadgetSnapshot}, prop::Symbol; kwargs...)
    propstring = get_propstring(halo, prop)
    val = CosmoReaderBase.read_prop_simunits(halo, propstring; kwargs...)

    # does not have to save copy since conversion copies the value later
    halo.props[prop] = val
    return val
end

function CosmoReaderBase.read_prop_simunits(
    halo::AbstractHalo{<:GadgetSnapshot},
    propstring::AbstractString;
    verbose=false,
)
    s = get_snapshot(halo)
    subbase = string(s.subbase)

    if haskey(halo.props, :haloid)
        id = halo.props[:haloid]
        val = read_halo_prop(subbase, id, propstring; verbose=false)
    else
        h = read_header(subbase)
        val, id = read_halo_prop_and_id(
            subbase,
            CosmoReaderBase.get_id(halo),
            propstring,
            h.num_files;
            verbose=false,
        )
        halo.props[:haloid] = id
    end

    return val
end

function CosmoReaderBase.convert_halo_prop(val, prop::Symbol, s::GadgetSnapshot; kwargs...)
    config = s |> get_simulation |> CosmoReaderBase.get_config
    snapparams = _get_snapparams(s)
    propexp = config.propexp
    return CosmoReaderBase.convert_sim_to(val, prop, config.subfind_units, snapparams; propexp, kwargs...)
end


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
    ssub == 0 && return nothing

    snapshot = get_snapshot(subhalo)
    return Subhalo(snapshot, ssub)
end

function CosmoReaderBase.get_main_subhalo(halo::Halo{<:GadgetSnapshot})
    fsub = read_prop(halo, "FSUB")
    snapshot = get_snapshot(halo)
    return Subhalo(snapshot, fsub)
end

function _read_halos!(
    halos::AbstractHalos,
    s::GadgetSnapshot,
    props::AbstractVector{Symbol},
    simprops::Bijection,
    config;
    units::Symbol=:physical,
    unitful::Bool=false,
    verbose::Bool=false,
)
    subbase = s.subbase |> string

    params = _get_snapparams(s)
    simunits = config.subfind_units
    propexp = config.propexp

    addid = false
    if :id in props
        addid = true
        deleteat!(props, findfirst(==(:id), props))
    end

    for prop in props
        propstring = _get_propstring(prop, simprops)

        if haskey(halos, :haloid) || !addid
            val = read_subfind(subbase, propstring)
        else
            val, halos[:haloid] = read_subfind(subbase, propstring; return_haloid=true)
        end

        prop = _get_propsymbol(propstring, simprops)
        halos[prop] = CosmoReaderBase.convert_sim_to!(val, prop, simunits, params; units, unitful, propexp)
    end

    if addid
        halos[:id] = collect(0:(CosmoParticles.particle_number(halos) - 1))
    end

    return halos
end

function CosmoReaderBase.read_halos(snapshot::GadgetSnapshot, props::AbstractVector{Symbol}; kwargs...)
    halos = Halos(snapshot)
    config = snapshot |> get_simulation |> CosmoReaderBase.get_config
    return _read_halos!(halos, snapshot, props, config.halo_props, config; kwargs...)
end

function CosmoReaderBase.read_subhalos(snapshot::GadgetSnapshot, props::AbstractVector{Symbol}; kwargs...)
    subhalos = Subhalos(snapshot)
    config = snapshot |> get_simulation |> CosmoReaderBase.get_config
    return _read_halos!(subhalos, snapshot, props, config.subhalo_props, config; kwargs...)
end

function _read_halos!(
    halos::AbstractHalos,
    s::GadgetSnapshot,
    props::AbstractVector{Symbol},
    ids::AbstractVector,
    simprops::Bijection,
    config;
    units::Symbol=:physical,
    unitful::Bool=false,
    verbose::Bool=false,
)
    subbase = s.subbase |> string

    params = _get_snapparams(s)
    simunits = config.subfind_units
    propexp = config.propexp

    addid = false
    if :id in props
        addid = true
        deleteat!(props, findfirst(==(:id), props))
    end

    for prop in props
        propstring = _get_propstring(prop, simprops)

        if haskey(halos, :haloid) || !addid
            val = read_subfind(subbase, propstring, ids)
        else
            val, halos[:haloid] = read_subfind(subbase, propstring, ids; return_haloid=true)
        end

        prop = _get_propsymbol(propstring, simprops)
        halos[prop] = CosmoReaderBase.convert_sim_to!(val, prop, simunits, params; units, unitful, propexp)
    end

    if addid
        halos[:id] = collect(ids)
    end

    return halos
end

function CosmoReaderBase.read_halos(snapshot::GadgetSnapshot, props::AbstractVector{Symbol}, ids::AbstractVector; kwargs...)
    halos = Halos(snapshot)
    config = snapshot |> get_simulation |> CosmoReaderBase.get_config
    return _read_halos!(halos, snapshot, props, ids, config.halo_props, config; kwargs...)
end

function CosmoReaderBase.read_subhalos(snapshot::GadgetSnapshot, props::AbstractVector{Symbol}, ids::AbstractVector; kwargs...)
    subhalos = Subhalos(snapshot)
    config = snapshot |> get_simulation |> CosmoReaderBase.get_config
    return _read_halos!(subhalos, snapshot, props, ids, config.subhalo_props, config; kwargs...)
end
