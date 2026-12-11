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

    period = isperiodic(sim) ? boxlengths(s; units=:sim) : nothing

    pc = SimulationParticleCollection(s)
    for typeprop in typeprops
        (ptype, props_tmp) = typeprop

        # prevent duplicate typeprops from interfering with each other, like the following causing problems for mass:
        # props = [:id, :pos, :vel, :mass]
        # [:gas => props, :stars => props]
        props = copy(props_tmp)

        # get file internal properties: particle type number and property names; the particle type is looked up
        # before `Particles(ptype)`, which also accepts `AllParticles`, so that it is inferred as a `Symbol`
        ptypeint = config.particle_types[ptype]
        p = Particles(ptype)
        for prop in props
            _assert_prop_available(config.particle_config, prop)
        end
        propstrings = getindex.((config.particle_config,), props)

        headermass = _header_mass!(s, ptype, props, propstrings, config, params, units, unitful)

        # the positions select the particles, so they are read if only the mass from the header is requested
        blocks = isempty(propstrings) ? ["POS"] : propstrings
        if config.format isa GadgetFormat1
            pdict = _read_cuboid_format1(
                snapbase,
                config.format,
                blocks,
                lowerleftsim,
                upperrightsim,
                period,
                ptypeint,
            )
        elseif use_keys
            pdict = read_particles_in_box(
                snapbase,
                blocks,
                lowerleftsim_ph,
                upperrightsim_ph;
                parttype=ptypeint,
                verbose,
                use_keys,
            )
        else
            filter_function =
                file -> _cuboid_indices_in_file(file, lowerleftsim, upperrightsim, period, ptypeint)
            pdict = read_blocks_filtered(snapbase, blocks; filter_function, parttype=ptypeint, verbose)
        end
        npart = size(pdict[first(blocks)], ndims(pdict[first(blocks)]))

        for (propstring, val) in pairs(pdict) |> collect
            # shift to center if necessary
            if propstring == "POS"
                center = @. 1 // 2 * (lowerleftsim + upperrightsim)
                if !isnothing(period)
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

        _set_header_mass!(p, headermass, npart)
        pc[ptype] = p
    end

    return CosmoReaderBase.record_units!(pc, units, unitful)
end

# The indices of the particles of type `parttype` in the file whose positions are in the cuboid from `lowerleft` to
# `upperright`, which is wrapped around the borders of a periodic box with the side lengths `period`, or not for
# `period === nothing`.
function _cuboid_indices_in_file(file::AbstractString, lowerleft, upperright, period, parttype)
    iszero(read_header(file).npart[parttype + 1]) && return Int[]
    pos = read_block(file, "POS"; parttype)
    return _cuboid_indices(pos, lowerleft, upperright, period)
end

# The indices of the columns of the positions `pos` in the cuboid.
function _cuboid_indices(pos, lowerleft, upperright, period)
    return findall(axes(pos, 2)) do j
        return all(axes(pos, 1)) do d
            return _in_interval(pos[d, j], lowerleft[d], upperright[d], _period(period, d))
        end
    end
end

_period(::Nothing, _) = nothing
_period(period, d) = period[d]

_in_interval(x, lower, upper, ::Nothing) = lower <= x <= upper
_in_interval(x, lower, upper, period) = mod(x - lower, period) <= upper - lower

# The blocks of the particles in the cuboid, read from a snapshot in Gadget format 1, which has no information on
# the positions of the blocks in the files that `read_blocks_filtered` could use.
function _read_cuboid_format1(snapbase, format, blocks, lowerleft, upperright, period, parttype)
    infolines = _set_infolines_format1(snapbase, format)
    readblock(block) =
        (i=_get_infoline_index(block, infolines); read_block(snapbase, i; parttype, info=infolines[i]))
    pos = readblock("POS")
    inds = _cuboid_indices(pos, lowerleft, upperright, period)
    return Dict(block => _select_particles(block == "POS" ? pos : readblock(block), inds) for block in blocks)
end

_select_particles(a::AbstractVector, inds) = a[inds]
_select_particles(a::AbstractMatrix, inds) = a[:, inds]

function _assert_prop_available(c::PropertyConfig, prop)
    if !haskey(c, prop)
        error(
            "The property `:$prop` is not available in the simulation configuration. If this property exists in the simulation, add it with `CosmoReaderBase.ConfigManager.add_property!` or `CosmoReaderBase.ConfigManager.add_identifier!`.",
        )
    end
    return true
end

# If the mass array `massarr` of the header is non-zero for the particle type, there is no mass block for the
# particle type in the files. The mass property is then removed from `props` and `propstrings` and returned with
# the converted mass, which `_set_header_mass!` stores once the number of particles is known.
function _header_mass!(s, ptype, props, propstrings, config, params, units, unitful)
    ind = findfirst(==("MASS"), propstrings)
    isnothing(ind) && return nothing
    m = read_header(s).massarr[particleindex(config.particle_types, ptype)]
    iszero(m) && return nothing
    prop = props[ind]
    simunits = config.particle_config.units
    propexp = config.particle_config.dist_exponents
    mass = CosmoReaderBase.convert_sim_to(m, prop, simunits, params; units, unitful, propexp)
    deleteat!(props, ind)
    deleteat!(propstrings, ind)
    return prop => mass
end

_set_header_mass!(_, ::Nothing, _) = nothing
_set_header_mass!(p, (prop, mass)::Pair, npart) = (p[prop] = Fill(mass, npart))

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

The subfiles are read one after the other, so reading most of the subfiles this way takes longer than reading the full
snapshot.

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
        # prevent duplicate typeprops from interfering with each other, like the following causing problems for mass:
        # props = [:id, :pos, :vel, :mass]
        # [:gas => props, :stars => props]
        props = copy(props_tmp)

        # get file internal properties: particle type number and property names; the particle type is looked up
        # before `Particles(ptype)`, which also accepts `AllParticles`, so that it is inferred as a `Symbol`
        ptypeint = config.particle_types[ptype]
        p = Particles(ptype)
        for prop in props
            _assert_prop_available(config.particle_config, prop)
        end
        propstrings = getindex.((config.particle_config,), props)

        headermass = _header_mass!(s, ptype, props, propstrings, config, params, units, unitful)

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

        _set_header_mass!(p, headermass, _number_of_particles(s, snapbase, ptypeint))
        pc[ptype] = p
    end

    return CosmoReaderBase.record_units!(pc, units, unitful)
end

# The number of particles of type `parttype` in the file `snapbase`, or in all files of the snapshot if `snapbase` is
# the base name of several files.
function _number_of_particles(s, snapbase, parttype)
    h = read_header(s)
    return isfile(snapbase) ? Int(h.npart[parttype + 1]) : Int(get_total_particles(h, parttype))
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

        # get file internal properties: particle type number and property names; the particle type is looked up
        # before `Particles(ptype)`, which also accepts `AllParticles`, so that it is inferred as a `Symbol`
        ptypeint = config.particle_types[ptype]
        p = Particles(ptype)
        propstrings = getindex.((config.particle_config,), props)

        headermass = _header_mass!(s, ptype, props, propstrings, config, params, units, unitful)

        # the IDs are always read
        pdict = read_particles_by_id(snapbase, _vector(ids), propstrings; parttype=ptypeint, verbose)

        for (propstring, val) in pairs(pdict)
            ind = findfirst(==(propstring), propstrings)
            prop = isnothing(ind) ? propertyidentifier(config.particle_config, propstring) : props[ind]
            vals = CosmoReaderBase.convert_sim_to!(val, prop, simunits, params; units, unitful, propexp)
            rownames = get(config.particle_config.rownames, prop, nothing)
            p[prop] = isnothing(rownames) ? vals : NamedRowArray(vals, rownames)
        end

        _set_header_mass!(p, headermass, length(pdict["ID"]))

        pc[ptype] = p
    end

    return CosmoReaderBase.record_units!(pc, units, unitful)
end

# The values of `v` in a `Vector`, which GadgetIO requires and which has the indices `1:length(v)`.
_vector(v::Vector) = v
_vector(v) = append!(Vector{eltype(v)}(), v)

function CosmoReaderBase.read_particles(snapshot::GadgetSnapshot, type::Symbol=:type)
    error("This method is not implemented yet.")
end


function _read_particles_from_files(s::GadgetSnapshot, typeprops, nfiles::Integer; kwargs...)
    nfilesmax = read_header(s).num_files
    return _read_particles_from_files(s, typeprops, 0:(min(nfiles, nfilesmax) - 1); kwargs...)
end

function _read_particles_from_files(s::GadgetSnapshot, typeprops, files; units, unitful, verbose)
    isempty(files) &&
        throw(ArgumentError("the keyword argument `files` selects no files of snapshot $(s.id)"))
    pcs = SimulationParticleCollection[]
    for i in files
        snapfile = has_snapdata(s) ? string(s.snapbase, ".", i) : nothing
        subfile = has_subdata(s) ? string(s.subbase, ".", i) : nothing
        sfile = GadgetSnapshot(s.sim, s.id, snapfile, subfile)
        push!(pcs, read_particles(sfile, typeprops; units, unitful, verbose))
    end

    pc = SimulationParticleCollection(s)
    for ptype in keys(first(pcs))
        pc[ptype::Symbol] = p = Particles(ptype)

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
