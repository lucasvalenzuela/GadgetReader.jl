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

    _check_snapdata(s)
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
    if use_keys && config.centered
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
        blocks = isempty(propstrings) ? ["POS"] : unique(propstrings)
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

            _set_block!(p, propstring, val, props, propstrings, config, params, units, unitful)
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
        throw(
            ArgumentError(
                "the property :$prop is not in the config of the simulation; if the snapshots have it, add it with " *
                "CosmoReaderBase.ConfigManager.add_property! or CosmoReaderBase.ConfigManager.add_identifier!",
            ),
        )
    end
    return true
end

# If the mass array `massarr` of the header is non-zero for the particle type, there is no mass block for the
# particle type in the files. The mass properties are then removed from `props` and `propstrings` and returned with
# the converted mass, which `_set_header_mass!` stores once the number of particles is known.
function _header_mass!(s, ptype, props, propstrings, config, params, units, unitful)
    inds = findall(==("MASS"), propstrings)
    isempty(inds) && return nothing
    m = read_header(s).massarr[particleindex(config.particle_types, ptype)]
    iszero(m) && return nothing
    massprops = props[inds]
    simunits = config.particle_config.units
    propexp = config.particle_config.dist_exponents
    mass = CosmoReaderBase.convert_sim_to(m, first(massprops), simunits, params; units, unitful, propexp)
    deleteat!(props, inds)
    deleteat!(propstrings, inds)
    return massprops => mass
end

_set_header_mass!(_, ::Nothing, _) = nothing
function _set_header_mass!(p, (massprops, mass)::Pair, npart)
    for prop in massprops
        p[prop] = Fill(mass, npart)
    end
    return nothing
end

# Stores the values `val` of the block `propstring` in the particles under each of the identifiers in `props` that
# requested it, or under the first identifier of the block in the config if none did. The values are converted once,
# and the identifiers of the same block share them.
function _set_block!(p, propstring, val, props, propstrings, config, params, units, unitful)
    pconfig = config.particle_config
    inds = findall(==(propstring), propstrings)
    names = isempty(inds) ? [propertyidentifier(pconfig, propstring)] : props[inds]
    prop = first(names)
    vals = CosmoReaderBase.convert_sim_to!(
        val,
        prop,
        pconfig.units,
        params;
        units,
        unitful,
        propexp=pconfig.dist_exponents,
    )
    rownames = get(pconfig.rownames, prop, nothing)
    vals = isnothing(rownames) ? vals : NamedRowArray(vals, rownames)
    for name in names
        p[name] = vals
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

Reads the properties of the particle types of `typeprops`, a vector of pairs of a particle type and its properties,
as defined by CosmoReaderBase. The keyword argument `files` restricts the reading to some of the files of the
snapshot.

A block that is requested under several identifiers is read once and returned under each of them.

# Keyword arguments
- `files=nothing`: the files `.0`, `.1`, … of the snapshot that are read: for an integer `n`, the first `n` files
  `0:(n-1)`, or at most all files; for a collection of integers, these files. The files are read one after the other,
  which takes longer than reading the whole snapshot if most of the files are read.
- `units`, `unitful`, `verbose`: as defined by CosmoReaderBase

# Examples
```jldoctest
julia> s = get_snapshot(sim, 2);

julia> pc = read_particles(s, [:gas => [:id, :pos]]; files=1);

julia> size(pc[:gas][:pos])
(3, 28)

julia> length(read_particles(s, [:gas => [:id]])[:gas][:id])
55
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
    _check_snapdata(s)
    snapbase = s.snapbase::String
    return _read_particles(s, snapbase, read_header(s), typeprops; units, unitful)
end

# The particles in the file or files `snapbase` of the snapshot, whose header `h` gives the numbers of particles.
function _read_particles(s::GadgetSnapshot, snapbase::String, h, typeprops; units, unitful)
    config = s |> get_simulation |> CosmoReaderBase.get_config
    params = _get_snapparams(s)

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

        for propstring in unique(propstrings)
            if config.format isa GadgetFormat1
                infolines = _set_infolines_format1(snapbase, config.format)
                propint = _get_infoline_index(propstring, infolines)
                val = read_block(snapbase, propint; parttype=ptypeint, info=infolines[propint])::AbstractArray
            else
                val = read_snap(snapbase, propstring, ptypeint)::AbstractArray
            end

            _set_block!(p, propstring, val, props, propstrings, config, params, units, unitful)
        end

        _set_header_mass!(p, headermass, _number_of_particles(h, snapbase, ptypeint))
        pc[ptype] = p
    end

    return CosmoReaderBase.record_units!(pc, units, unitful)
end

# The number of particles of type `parttype` in the file `snapbase` with the header `h`, or in all files of the
# snapshot if `snapbase` is the base name of several files.
function _number_of_particles(h, snapbase, parttype)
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
    _check_snapdata(s)
    snapbase = string(s.snapbase)::String

    config = s |> get_simulation |> CosmoReaderBase.get_config
    params = _get_snapparams(s)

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
        for prop in props
            _assert_prop_available(config.particle_config, prop)
        end
        propstrings = getindex.((config.particle_config,), props)

        headermass = _header_mass!(s, ptype, props, propstrings, config, params, units, unitful)

        # the IDs are always read
        pdict = read_particles_by_id(snapbase, _vector(ids), unique(propstrings); parttype=ptypeint, verbose)

        for (propstring, val) in pairs(pdict)
            _set_block!(p, propstring, val, props, propstrings, config, params, units, unitful)
        end

        _set_header_mass!(p, headermass, length(pdict["ID"]))

        pc[ptype] = p
    end

    return CosmoReaderBase.record_units!(pc, units, unitful)
end

# The values of `v` in a `Vector`, which GadgetIO requires and which has the indices `1:length(v)`.
_vector(v::Vector) = v
_vector(v) = collect(v)

"""
    CosmoReaderBase.read_particles(s::GadgetSnapshot; kwargs...)
    CosmoReaderBase.read_particles(s::GadgetSnapshot, type::Symbol; kwargs...)

Reads the particles of all the types of the config, or of the type `type`, with all the properties of the config
whose blocks the snapshot has for the type, and the masses if they are given by the header. Types without particles
in the snapshot have no properties. The keyword arguments are the ones of
[`read_particles(s, typeprops)`](@ref CosmoReaderBase.read_particles(::GadgetSnapshot, ::AbstractVector{<:Union{Tuple,Pair}})).

# Examples
```jldoctest
julia> pc = read_particles(get_snapshot(sim, 2), :gas);

julia> sort!(collect(keys(pc[:gas])))
4-element Vector{Symbol}:
 :id
 :mass
 :pos
 :vel
```
"""
CosmoReaderBase.read_particles(s::GadgetSnapshot; kwargs...) = _read_all_properties(
    s,
    CosmoReaderBase.particle_types(CosmoReaderBase.get_config(get_simulation(s)));
    kwargs...,
)

CosmoReaderBase.read_particles(s::GadgetSnapshot, type::Symbol; kwargs...) =
    _read_all_properties(s, [type]; kwargs...)

function _read_all_properties(
    s::GadgetSnapshot,
    types;
    units::Symbol=:physical,
    unitful::Bool=false,
    kwargs...,
)
    _check_snapdata(s)
    config = CosmoReaderBase.get_config(get_simulation(s))
    h = read_header(s)
    infolines = _snapshot_infolines(s, config.format)
    nonempty = filter(type -> get_total_particles(h, config.particle_types[type]) > 0, types)
    typeprops = [type => _block_properties(config, infolines, h, type) for type in nonempty]
    pc = read_particles(s, typeprops; units, unitful, kwargs...)
    for type in types
        # the type is asserted before `Particles(type)`, which also accepts `AllParticles`, so that it stays a `Symbol`
        t = type::Symbol
        t in nonempty || (pc[t] = Particles(t))
    end
    return pc
end

# The info lines of the blocks of the particle files of the snapshot.
_snapshot_infolines(s::GadgetSnapshot, ::GadgetFormat2) = read_info(s.snapbase::String)
_snapshot_infolines(s::GadgetSnapshot, format::GadgetFormat1) =
    _set_infolines_format1(s.snapbase::String, format)

# The properties of the config whose blocks are in the files for the particle type, and the mass if it is given by
# the header.
function _block_properties(config::GadgetReaderConfig, infolines, h, type)
    ptypeint = config.particle_types[type]
    pconfig = config.particle_config
    props = Symbol[]
    for info in infolines
        if info.is_present[ptypeint + 1] == 1 && hasname(pconfig, info.block_name)
            push!(props, propertyidentifier(pconfig, info.block_name))
        end
    end
    mass = hasname(pconfig, "MASS") ? propertyidentifier(pconfig, "MASS") : nothing
    if !isnothing(mass) && !(mass in props) && !iszero(h.massarr[particleindex(config.particle_types, type)])
        push!(props, mass)
    end
    return props
end

function _check_snapdata(s::GadgetSnapshot)
    has_snapdata(s) || throw(ArgumentError("snapshot $(s.id) has no particle data"))
    return nothing
end


function _read_particles_from_files(s::GadgetSnapshot, typeprops, nfiles::Integer; kwargs...)
    nfilesmax = read_header(s).num_files
    return _read_particles_from_files(s, typeprops, 0:(min(nfiles, nfilesmax) - 1); kwargs...)
end

function _read_particles_from_files(s::GadgetSnapshot, typeprops, files; units, unitful, verbose)
    isempty(files) &&
        throw(ArgumentError("the keyword argument `files` selects no files of snapshot $(s.id)"))
    _check_snapdata(s)
    pcs = map(files) do i
        file = string(s.snapbase, ".", i)
        return _read_particles(s, file, read_header(file), typeprops; units, unitful)
    end

    pc = SimulationParticleCollection(s)
    for ptype in keys(first(pcs))
        pc[ptype::Symbol] = p = Particles(ptype)
        for prop in keys(first(pcs)[ptype])
            p[prop] = _join_files([pcfile[ptype][prop] for pcfile in pcs])
        end
    end

    return CosmoReaderBase.record_units!(pc, units, unitful)
end

# The values of the particles of all files, which are joined along the particles. The masses given by the headers,
# which are equal in all files, stay a `Fill`.
function _join_files(vals::AbstractVector{<:Fill{<:Any,1}})
    nonempty = filter(!isempty, vals)
    isempty(nonempty) && return first(vals)
    mass = first(first(nonempty))
    all(v -> first(v) == mass, nonempty) ||
        error("the headers of the files of the snapshot have different masses")
    return Fill(mass, sum(length, nonempty))
end
_join_files(vals::AbstractVector{<:AbstractVector}) = reduce(vcat, vals)
_join_files(vals::AbstractVector{<:AbstractMatrix}) = reduce(hcat, vals)
_join_files(vals::AbstractVector{<:NamedRowArray}) =
    NamedRowArray(_join_files([parent(v) for v in vals]), first(vals).rownames)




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
