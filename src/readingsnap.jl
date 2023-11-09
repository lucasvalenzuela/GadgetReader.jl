function CosmoReaderBase.read_particles_in_cuboid(
    s::GadgetSnapshot,
    typeprops::AbstractVector{<:Union{Tuple,Pair}},
    lowerleft::AbstractArray,
    upperright::AbstractArray;
    units::Symbol=:physical,
    unitful::Bool=false,
    verbose::Bool=false,
    shift_to_center::Bool=false,
    use_keys=true,
)
    CosmoReaderBase.assert_pos_of_unit_type(lowerleft, units, unitful)
    CosmoReaderBase.assert_pos_of_unit_type(upperright, units, unitful)

    isnothing(s.snapbase) && error("There is no particle data available for snapshot $(s.id).")
    snapbase = s.snapbase |> string

    sim = s |> get_simulation
    config = sim |> CosmoReaderBase.get_config
    params = _get_snapparams(s)
    simunits = config.particle_config.units
    propexp = config.particle_config.dist_exponents
    lowerleftsim = CosmoReaderBase.convert_to_sim(lowerleft, :pos, simunits, params; units, propexp)
    upperrightsim = CosmoReaderBase.convert_to_sim(upperright, :pos, simunits, params; units, propexp)

    # don't use keys if keys don't exist
    if use_keys
        if !isfile(snapbase * ".key") && !isfile(snapbase * ".0.key")
            @warn "Keys do not exist for this snapshot, reading particles in without keys"
            use_keys = false
        end
    end

    # copy values to not overwrite anything
    lowerleftsim_ph = collect(lowerleftsim)
    upperrightsim_ph= collect(upperrightsim)

    # shift positions for Peano Hilbert key read-in
    if use_keys && config.iszoom
        simlengths = boxlengths(s; units=:sim)
        simlengths .*= 1 // 2
        lowerleftsim_ph.+= simlengths
        upperrightsim_ph .+= simlengths
    end

    pc = SimulationParticleCollection(s)
    for typeprop in typeprops
        (ptype, props) = typeprop
        p = Particles(ptype)

        # get file internal properties: particle type number and property names
        ptypeint = config.particle_types[ptype]
        for prop in props
            _assert_prop_available(config.particle_config, prop)
        end
        propstrings = getindex.((config.particle_config,), props)

        massprop = _take_care_of_mass!(s, p, ptype, props, propstrings, config, params, units, unitful)

        pdict = read_particles_in_box(
            snapbase,
            propstrings,
            lowerleftsim_ph,
            upperrightsim_ph;
            parttype=ptypeint,
            verbose=verbose,
            use_keys=use_keys,
        )

        for (propstring, val) in pairs(pdict) |> collect
            # shift to center if necessary
            if propstring == "POS"
                center = @. 1 // 2 * (lowerleftsim + upperrightsim)
                if isperiodic(sim)
                    period = boxlengths(sim; units=:sim)
                    if shift_to_center
                        @. val = CosmoParticles._translate_periodic(val, center, period, 0.5period) - center
                    else
                        @. val = CosmoParticles._translate_periodic(val, center, period, 0.5period)
                    end
                elseif shift_to_center
                    val .-= center
                end
            end

            ind = findfirst(==(propstring), propstrings)
            prop = isnothing(ind) ? config.particle_config[propstring] : props[ind]
            vals = CosmoReaderBase.convert_sim_to!(
                val,
                prop,
                simunits,
                params;
                units,
                unitful,
                propexp,
            )
            rownames = get(config.particle_config.rownames, prop, nothing)
            p[prop] = isnothing(rownames) ? vals : NamedRowArray(vals, rownames)
        end

        # convert scalar mass to FillVector
        if !isnothing(massprop)
            p[massprop] = Fill(p[massprop], CosmoParticles.particle_number(p))
        end

        pc[ptype] = p
    end

    return pc
end

function _assert_prop_available(c::PropertyConfig, prop)
    if !haskey(c, prop)
        error(
            "The property `:$prop` is not available in the simulation configuration. If this property exists in the simulation, add it with `CosmoReaderBase.ConfigManager.add_property!` or `CosmoReaderBase.ConfigManager.add_identifier!`.",
        )
    end
    return true
end

# If the mass array `massarr` is non-zero for the passed particle type, there is no mass array in the particle
# data file and only the one value from `massarr` is read.
function _take_care_of_mass!(s, p, ptype, props, propstrings, config, params, units, unitful)
    simunits = config.particle_config.units
    propexp = config.particle_config.dist_exponents

    # check and remove mass if in massarr
    if "MASS" in propstrings
        h = read_header(s)
        ptype_ind = particleindex(config.particle_types, ptype)
        m = h.massarr[ptype_ind]
        if m > 0
            ind = findfirst(==("MASS"), propstrings)
            prop = props[ind]
            p[prop] = CosmoReaderBase.convert_sim_to(m, prop, simunits, params; units, unitful, propexp)
            deleteat!(props, ind)
            deleteat!(propstrings, ind)
            return prop
        end
    end

    return nothing
end

function CosmoReaderBase.read_particles(
    s::GadgetSnapshot,
    typeprops::AbstractVector{<:Union{Tuple,Pair}};
    units::Symbol=:physical,
    unitful::Bool=false,
    verbose::Bool=false,
)
    isnothing(s.snapbase) && error("There is no particle data available for snapshot $(s.id).")
    snapbase = s.snapbase |> string

    config = s |> get_simulation |> CosmoReaderBase.get_config
    params = _get_snapparams(s)
    simunits = config.particle_config.units
    propexp = config.particle_config.dist_exponents

    pc = SimulationParticleCollection(s)
    for (ptype, props) in typeprops
        p = Particles(ptype)

        # get file internal properties: particle type number and property names
        ptypeint = config.particle_types[ptype]
        for prop in props
            _assert_prop_available(config.particle_config, prop)
        end
        propstrings = getindex.((config.particle_config,), props)

        massprop = _take_care_of_mass!(s, p, ptype, props, propstrings, config, params, units, unitful)

        for propstring in propstrings
            val = read_snap(snapbase, propstring, ptypeint)

            ind = findfirst(==(propstring), propstrings)
            prop = isnothing(ind) ? config.particle_config[propstring] : props[ind]
            vals = CosmoReaderBase.convert_sim_to!(val, prop, simunits, params; units, unitful, propexp)
            rownames = get(config.particle_config.rownames, prop, nothing)
            p[prop] = isnothing(rownames) ? vals : NamedRowArray(vals, rownames)
        end

        # convert scalar mass to FillVector
        if !isnothing(massprop)
            p[massprop] = Fill(p[massprop], CosmoParticles.particle_number(p))
        end

        pc[ptype] = p
    end

    return pc
end

function CosmoReaderBase.read_particles(
    s::GadgetSnapshot,
    typeprops::AbstractVector{<:Union{Tuple,Pair}},
    ids::AbstractVector;
    units::Symbol=:physical,
    unitful::Bool=false,
    verbose::Bool=false,
)
    isnothing(s.snapbase) && error("There is no particle data available for snapshot $(s.id).")
    snapbase = s.snapbase |> string

    config = s |> get_simulation |> CosmoReaderBase.get_config
    params = _get_snapparams(s)
    simunits = config.particle_config.units
    propexp = config.particle_config.dist_exponents

    pc = SimulationParticleCollection(s)
    for (ptype, props) in typeprops
        p = Particles(ptype)

        # get file internal properties: particle type number and property names
        ptypeint = config.particle_types[ptype]
        propstrings = getindex.((config.particle_config,), props)

        massprop = _take_care_of_mass!(s, p, ptype, props, propstrings, config, params, units, unitful)

        pdict = read_particles_by_id(snapbase, ids, propstrings; parttype=ptypeint, verbose)

        for (propstring, val) in pairs(pdict)
            ind = findfirst(==(propstring), propstrings)
            prop = isnothing(ind) ? config.particle_config[propstring] : props[ind]
            vals = CosmoReaderBase.convert_sim_to!(val, prop, simunits, params; units, unitful, propexp)
            rownames = get(config.particle_config.rownames, prop, nothing)
            p[prop] = isnothing(rownames) ? vals : NamedRowArray(vals, rownames)
        end

        # convert scalar mass to FillVector
        if !isnothing(massprop)
            p[massprop] = Fill(p[massprop], CosmoParticles.particle_number(p))
        end

        pc[ptype] = p
    end

    return pc
end

function CosmoReaderBase.read_particles(snapshot::GadgetSnapshot, type::Symbol=:type)
    error("This method is not implemented yet.")
end
