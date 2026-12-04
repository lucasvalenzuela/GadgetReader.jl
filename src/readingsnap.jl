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
    snapbase = string(s.snapbase)::String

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
    upperrightsim_ph = collect(upperrightsim)

    # shift positions for Peano Hilbert key read-in
    if use_keys && config.iszoom
        simlengths = boxlengths(s; units=:sim)
        simlengths .*= 1 // 2
        lowerleftsim_ph .+= simlengths
        upperrightsim_ph .+= simlengths
    end

    pc = SimulationParticleCollection(s)
    for typeprop in typeprops
        (ptype, props_tmp) = typeprop

        # prevent duplicate typeprops from interfering with each other, like the following causing problems for mass:
        # props = [:id, :pos, :vel, :mass]
        # [:gas => props, :stars => props]
        props = copy(props_tmp)

        p = Particles(ptype)

        # get file internal properties: particle type number and property names
        ptypeint = config.particle_types[ptype]
        for prop in props
            _assert_prop_available(config.particle_config, prop)
        end
        propstrings = getindex.((config.particle_config,), props)

        massprop = _take_care_of_mass!(s, p, ptype, props, propstrings, config, params, units, unitful)

        if config.format isa GadgetFormat1
            infolines = _set_infolines_format1(snapbase, config.format)
            propints = _get_infoline_index.(propstrings, (infolines,))
            pdict = Dict([
                propstring => read_block.(snapbase, propint; parttype=ptypeint, info=infolines[propint])
                for (propstring, propint) in zip(propstrings, propints)
            ])
        else
            pdict = read_particles_in_box(
                snapbase,
                propstrings,
                lowerleftsim_ph,
                upperrightsim_ph;
                parttype=ptypeint,
                verbose,
                use_keys,
            )
        end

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
            prop = isnothing(ind) ? propertyidentifier(config.particle_config, propstring) : props[ind]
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

    return CosmoReaderBase.record_units!(pc, units, unitful)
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

"""
    function CosmoReaderBase.read_particles(
        s::GadgetSnapshot,
        typeprops::AbstractVector{<:Union{Tuple,Pair}};
        files=nothing,
        units::Symbol=:physical,
        unitful::Bool=false,
        verbose::Bool=false,
    )

Reads in all the particles in the snapshot, with the additional option of only reading in certain subfiles.

This method implements the API defined by CosmoReaderBase.jl, but additionally makes it possible to restrict the
reading to only a fraction of the simulation, given by the (effectively arbitrary) subfiles.

Note that this currently is much less performant than reading the full simulation when most of the subfiles are read.

# Keyword arguments
- `files=nothing`: if an integer, the first `n=files` subfiles are read, i.e. `0:(files-1)`. If an iterator of
  integers, those subfiles are read

# Examples
```julia
snapshot::GadgetSnapshot
typeprops = [:stars => [:id, :pos, :vel, :mass]]
read_particles(snapshot, typeprops; files=4) # only reads the particles in the first four subfiles
read_particles(snapshot, typeprops; files=0:2:15) # only reads the particles in the evenly numbered subfiles until 14
```
"""
function CosmoReaderBase.read_particles(
    s::GadgetSnapshot,
    typeprops::AbstractVector{<:Union{Tuple,Pair}};
    files=nothing,
    units::Symbol=:physical,
    unitful::Bool=false,
    verbose::Bool=false,
)
    !isnothing(files) && return _read_particles_from_files(s, typeprops, files; units, unitful, verbose)

    isnothing(s.snapbase) && error("There is no particle data available for snapshot $(s.id).")
    snapbase = string(s.snapbase)::String

    config = s |> get_simulation |> CosmoReaderBase.get_config
    params = _get_snapparams(s)
    simunits = config.particle_config.units
    propexp = config.particle_config.dist_exponents

    pc = SimulationParticleCollection(s)
    for (ptype, props_tmp) in typeprops
        p = Particles(ptype)

        # prevent duplicate typeprops from interfering with each other, like the following causing problems for mass:
        # props = [:id, :pos, :vel, :mass]
        # [:gas => props, :stars => props]
        props = copy(props_tmp)

        # get file internal properties: particle type number and property names
        ptypeint = config.particle_types[ptype]
        for prop in props
            _assert_prop_available(config.particle_config, prop)
        end
        propstrings = getindex.((config.particle_config,), props)

        massprop = _take_care_of_mass!(s, p, ptype, props, propstrings, config, params, units, unitful)

        for propstring in propstrings
            if config.format isa GadgetFormat1
                infolines = _set_infolines_format1(snapbase, config.format)
                propint = _get_infoline_index(propstring, infolines)
                val = read_block(snapbase, propint; parttype=ptypeint, info=infolines[propint])
            else
                val = read_snap(snapbase, propstring, ptypeint)
            end

            ind = findfirst(==(propstring), propstrings)
            prop = isnothing(ind) ? propertyidentifier(config.particle_config, propstring) : props[ind]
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

    return CosmoReaderBase.record_units!(pc, units, unitful)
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
    snapbase = string(s.snapbase)::String

    config = s |> get_simulation |> CosmoReaderBase.get_config
    params = _get_snapparams(s)
    simunits = config.particle_config.units
    propexp = config.particle_config.dist_exponents

    config.format isa GadgetFormat1 &&
        throw(ArgumentError("reading particles by their IDs is not supported for Gadget format 1"))

    pc = SimulationParticleCollection(s)
    for (ptype, props_tmp) in typeprops
        # prevent duplicate typeprops from interfering with each other, like the following causing problems for mass:
        # props = [:id, :pos, :vel, :mass]
        # [:gas => props, :stars => props]
        props = copy(props_tmp)

        p = Particles(ptype)

        # get file internal properties: particle type number and property names
        ptypeint = config.particle_types[ptype]
        propstrings = getindex.((config.particle_config,), props)

        massprop = _take_care_of_mass!(s, p, ptype, props, propstrings, config, params, units, unitful)

        pdict = read_particles_by_id(snapbase, ids, propstrings; parttype=ptypeint, verbose)

        for (propstring, val) in pairs(pdict)
            ind = findfirst(==(propstring), propstrings)
            prop = isnothing(ind) ? propertyidentifier(config.particle_config, propstring) : props[ind]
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

    return CosmoReaderBase.record_units!(pc, units, unitful)
end

function CosmoReaderBase.read_particles(snapshot::GadgetSnapshot, type::Symbol=:type)
    error("This method is not implemented yet.")
end


function _read_particles_from_files(s::GadgetSnapshot, typeprops, nfiles::Integer; kwargs...)
    nfilesmax = read_header(s).num_files
    return _read_particles_from_files(s, typeprops, 0:(min(nfiles, nfilesmax) - 1); kwargs...)
end

function _read_particles_from_files(s::GadgetSnapshot, typeprops, files; units, unitful, verbose)
    pcs = SimulationParticleCollection[]
    for i in files
        snapfile = has_snapdata(s) ? string(s.snapbase, ".", i) : nothing
        subfile = has_subdata(s) ? string(s.subbase, ".", i) : nothing
        sfile = GadgetSnapshot(s.sim, s.id, snapfile, subfile)
        push!(pcs, read_particles(sfile, typeprops; units, unitful, verbose))
    end

    pc = SimulationParticleCollection(s)
    for ptype in keys(first(pcs))
        pc[ptype] = p = Particles(ptype)

        pfile_first = first(pcs)[ptype]
        for prop in keys(pfile_first)
            func = pfile_first[prop] isa AbstractVector ? vcat : hcat
            vals = reduce(func, pcfile[ptype][prop] for pcfile in pcs)
            p[prop] = _convert_namedrowarray(vals, pfile_first[prop])
        end
    end

    return CosmoReaderBase.record_units!(pc, units, unitful)
end

_convert_namedrowarray(a, _) = a
_convert_namedrowarray(a, an::NamedRowArray) = NamedRowArray(a, an.rownames)



function _set_infolines_format1(snapbase, format::GadgetFormat1)
    infolines = format.infolines
    isnothing(infolines) || return infolines

    infolines =
        format.infolines = _get_default_infolines_format1(
            read_header(snapbase),
            format.is_inifile,
            format.has_chem,
            format.has_bh,
        )

    return infolines
end

function _get_default_infolines_format1(h, is_inifile, has_chem, has_bh)
    @assert iszero(h.flag_doubleprecision) "GadgetIO is currently not able to read format 1 with double precision output. Please pass your own infolines as a keyword argument."

    d = GadgetIO.default_info_lines
    infolines = GadgetIO.get_info.((d,), ["POS", "VEL", "ID"])

    if any(iszero, h.massarr)
        push!(infolines, GadgetIO.get_info(d, "MASS"))
    end

    if h.nall[1] > 0
        push!(infolines, GadgetIO.get_info(d, "U"))

        if !is_inifile
            push!(infolines, GadgetIO.get_info(d, "RHO"))

            if has_chem
                push!(infolines, GadgetIO.get_info(d, "NE"))
                push!(infolines, GadgetIO.get_info(d, "NH"))
            end

            push!(infolines, GadgetIO.get_info(d, "HSML"))

            if h.flag_sfr == 1
                push!(infolines, GadgetIO.get_info(d, "SFR"))
            end

            if h.flag_stellarage == 1
                push!(infolines, GadgetIO.get_info(d, "AGE"))
            end

            if has_bh
                push!(infolines, GadgetIO.get_info(d, "BHMA"))
                push!(infolines, GadgetIO.get_info(d, "BHMD"))
            end
        end
    end

    return infolines
end

function _get_infoline_index(prop::AbstractString, infos)
    ind = findfirst(info -> info.block_name == prop, infos)
    isnothing(ind) &&
        throw(ArgumentError("the block $prop is not in the info lines of the Gadget format 1 snapshot"))
    return ind
end
