"""
    CosmoReaderBase.read_particles_in_cuboid(
        s::GadgetSnapshot,
        typeprops::AbstractVector{<:Union{Tuple,Pair}},
        lowerleft::AbstractArray,
        upperright::AbstractArray;
        kwargs...,
    )

Reads the particles in the cuboid from `lowerleft` to `upperright`, with the types and properties of `typeprops`, as
defined by [`read_particles_in_cuboid`](@extref CosmoReaderBase.read_particles_in_cuboid).

With the Peano-Hilbert keys of the key files `.0.key`, `.1.key`, … and the index file `.key.index` of the snapshot,
only the parts of the files in the cuboid are read. The particles are then the ones in the Peano-Hilbert cells that
overlap the cuboid, so they can include particles outside the cuboid. Without the keys, the positions of all
particles are read to select the ones in the cuboid. The particles of Gadget format 1 are always selected by their
positions. With the key files, one layer of Peano-Hilbert cells can be missing for cuboids at the box edges, see
[Reading particles](@ref); pass `use_keys=false` for such cuboids.
[`read_particles`](@extref CosmoReaderBase.read_particles) with a geometry passes the keyword argument `use_keys` on
to this function.

# Keyword arguments
- `use_keys::Union{Nothing,Bool}=nothing`: whether the particles are selected with the key files: for `nothing`, if
  the snapshot has them; for `true`, the snapshot has to have them; for `false`, by their positions
- `shift_to_center::Bool=false`: whether the positions are shifted so that the center of the cuboid is the origin
- `units::Symbol=:physical`, `unitful::Bool=false`, `verbose::Bool=false`: as defined by
  [`read_particles`](@extref CosmoReaderBase.read_particles)

# Examples
```jldoctest
julia> snapshot = get_snapshot(sim, 2);

julia> box = boxlengths(snapshot; units=:sim);

julia> pc = CosmoReaderBase.read_particles_in_cuboid(snapshot, [:gas => [:id]], zero(box), box ./ 2; units=:sim);

julia> length(pc[:gas][:id])
5
```
"""
function CosmoReaderBase.read_particles_in_cuboid(
    s::GadgetSnapshot,
    typeprops::AbstractVector{<:Union{Tuple,Pair}},
    lowerleft::AbstractArray,
    upperright::AbstractArray;
    units::Symbol=:physical,
    unitful::Bool=false,
    verbose::Bool=false,
    shift_to_center::Bool=false,
    use_keys::Union{Nothing,Bool}=nothing,
)
    length(lowerleft) == length(upperright) == 3 || throw(
        DimensionMismatch(
            "the corners of the cuboid have to have 3 coordinates, but have $(length(lowerleft)) and " *
            "$(length(upperright))",
        ),
    )
    Base.require_one_based_indexing(lowerleft, upperright)
    _assert_unique_types(typeprops)
    CosmoReaderBase.assert_pos_of_unit_type(lowerleft, units, unitful)
    CosmoReaderBase.assert_pos_of_unit_type(upperright, units, unitful)
    all(lowerleft .<= upperright) || throw(
        ArgumentError(
            "the coordinates of the lower left corner of the cuboid have to be at most the ones of the upper right " *
            "corner, but the corners are $lowerleft and $upperright",
        ),
    )

    _check_snapdata(s)
    snapbase = string(s.snapbase)::String

    sim = s |> get_simulation
    config = sim |> CosmoReaderBase.get_config
    params = _get_snapparams(s)
    simunits = config.particle_config.units
    propexp = config.particle_config.dist_exponents
    # the block of the positions in the config, which select the particles
    posblock = config.particle_config[:pos]
    lowerleftsim = CosmoReaderBase.convert_to_sim(lowerleft, :pos, simunits, params; units, propexp)
    upperrightsim = CosmoReaderBase.convert_to_sim(upperright, :pos, simunits, params; units, propexp)

    withkeys = _use_keys(s, snapbase, config.format, use_keys)

    # the corners for the keys, which are shifted for centered boxes, are separate from the ones that select particles
    # floats, since the shift by half the box length is not an integer in general
    lowerleftsim_ph = float.(collect(lowerleftsim))
    upperrightsim_ph = float.(collect(upperrightsim))

    # shift positions for Peano Hilbert key read-in
    if withkeys && config.centered
        simlengths = boxlengths(s; units=:sim)
        simlengths .*= 1 // 2
        lowerleftsim_ph .+= simlengths
        upperrightsim_ph .+= simlengths
    end

    period = isperiodic(sim) ? boxlengths(s; units=:sim) : nothing

    pc = SimulationParticleCollection(s)
    for typeprop in typeprops
        (ptype, props_tmp) = typeprop

        ptypeint, props, propstrings, headermass =
            _type_request(s, config, params, ptype, props_tmp, units, unitful)
        # the type is asserted before `Particles(ptype)`, which also accepts `AllParticles`, so that it stays a `Symbol`
        p = Particles(ptype::Symbol)

        # the positions select the particles, so they are read if only the mass from the header is requested
        blocks = isempty(propstrings) ? [posblock] : unique(propstrings)
        if iszero(_number_of_particles(read_header(s), snapbase, ptypeint))
            pdict = _empty_blocks(s, config.format, blocks, ptypeint)
        elseif config.format isa GadgetFormat1
            pdict = _read_cuboid_format1(
                snapbase,
                config.format,
                blocks,
                posblock,
                lowerleftsim,
                upperrightsim,
                period,
                ptypeint,
            )
        elseif withkeys
            pdict = read_particles_in_box(
                snapbase,
                blocks,
                lowerleftsim_ph,
                upperrightsim_ph;
                parttype=ptypeint,
                verbose,
                use_keys=withkeys,
            )
        else
            pdict = _read_cuboid_filtered(
                snapbase,
                blocks,
                posblock,
                lowerleftsim,
                upperrightsim,
                period,
                ptypeint,
                verbose,
            )
        end
        npart = size(pdict[first(blocks)], ndims(pdict[first(blocks)]))

        for (propstring, val) in pairs(pdict) |> collect
            # shift to center if necessary
            if propstring == posblock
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

# The blocks of the particles of type `parttype` in the cuboid from `lowerleft` to `upperright`, which is wrapped
# around the borders of a periodic box with the side lengths `period`, or not for `period === nothing`. The positions
# of each file are read once to select the particles, and the selected ones are kept, so that only the other blocks
# are read afterwards. GadgetIO calls the filter function for the files in their order, as it orders the particles.
function _read_cuboid_filtered(snapbase, blocks, posblock, lowerleft, upperright, period, parttype, verbose)
    # the caller skips types without particles, so at least one file adds positions and `reduce` gets a value
    selectedpos = AbstractMatrix[]
    filter_function = function (file)
        iszero(read_header(file).npart[parttype + 1]) && return Int[]
        pos = read_block(file, posblock; parttype)
        inds = _cuboid_indices(pos, lowerleft, upperright, period)
        push!(selectedpos, pos[:, inds])
        return inds
    end
    read_positions = GadgetIO.find_read_positions(snapbase, filter_function; verbose)
    otherblocks = filter(!=(posblock), blocks)
    pdict = if isempty(otherblocks)
        Dict{String,Any}()
    else
        read_blocks_filtered(snapbase, otherblocks; read_positions, parttype, verbose)
    end
    posblock in blocks && (pdict[posblock] = reduce(hcat, selectedpos))
    return pdict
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
function _read_cuboid_format1(snapbase, format, blocks, posblock, lowerleft, upperright, period, parttype)
    vals = _read_blocks(snapbase, format, unique([blocks; posblock]), parttype)
    inds = _cuboid_indices(vals[posblock], lowerleft, upperright, period)
    return Dict(block => _select_particles(vals[block], inds) for block in blocks)
end

# The values of the blocks of the particle type in the file or files `snapbase`, read from each file with particles of
# the type; see `_read_blocks(files, blocks, parttype)`.
_read_blocks(snapbase, format, blocks, parttype) =
    _read_blocks(_block_files(snapbase, format, read_header(snapbase)), blocks, parttype)

# The `_block_file` of each file of the snapshot `snapbase`, whose header is `h`: the file itself or the files `.0`,
# `.1`, …. The files are read in parallel.
function _block_files(snapbase, format, h)
    files = isfile(snapbase) ? [snapbase] : [string(snapbase, ".", n) for n in 0:(h.num_files - 1)]
    perfile = Vector{Any}(undef, length(files))
    errors = Vector{Any}(nothing, length(files))
    Threads.@threads for k in eachindex(files)
        try
            perfile[k] = _block_file(files[k], format)
        catch e
            errors[k] = e
        end
    end
    # the error of the first file that throws is the one of reading the files one after the other
    k = findfirst(!isnothing, errors)
    isnothing(k) || throw(errors[k])
    return [f for f in perfile]
end

# The values of the blocks of the particle type in the files `files` of `_block_files` that have particles of the
# type. The header, the info lines, and the positions of the blocks of a file are read once for all blocks and types,
# and the blocks of the files are read in parallel. In format 2, each file is read with its own info block, which has
# only the types of the file. In format 1, the positions of the blocks are passed to GadgetIO, which otherwise takes
# the fourth block for the masses also in files without the block MASS.
function _read_blocks(files::AbstractVector{<:NamedTuple}, blocks, parttype)
    files = filter(f -> f.h.npart[parttype + 1] > 0, files)
    perfile = Vector{Dict{String,AbstractArray}}(undef, length(files))
    errors = Vector{Any}(nothing, length(files))
    Threads.@threads for k in eachindex(files)
        try
            perfile[k] = Dict{String,AbstractArray}(
                block => _read_file_block(files[k], block, parttype) for block in blocks
            )
        catch e
            errors[k] = e
        end
    end
    k = findfirst(!isnothing, errors)
    isnothing(k) || throw(errors[k])
    return Dict(block => _join_files([d[block] for d in perfile]) for block in blocks)
end

# The header, the info lines, and the positions of the blocks of the file.
function _block_file(file::AbstractString, format::GadgetFormat2)
    h = read_header(file)
    return (; format, file, h, infolines=read_info(file), positions=GadgetIO.get_block_positions(file))
end
_block_file(file::AbstractString, format::GadgetFormat1) = _format1_file(file, format)

_read_file_block(f::NamedTuple, block, parttype) = _read_file_block(f.format, f, block, parttype)
_read_file_block(::GadgetFormat1, f, block, parttype) = _read_file_block_format1(f, block, parttype)
function _read_file_block(::GadgetFormat2, f, block, parttype)
    i = findfirst(info -> info.block_name == block, f.infolines)
    isnothing(i) && throw(ArgumentError("the file $(f.file) has no block $block"))
    _check_block_present(f.infolines[i], parttype)
    haskey(f.positions, block) || throw(ArgumentError("the file $(f.file) has no block $block"))
    return read_block(
        f.file,
        block;
        parttype,
        info=f.infolines[i],
        block_position=f.positions[block],
        f.h,
    )::AbstractArray
end

# The files of the snapshot, the file itself or the files `.0`, `.1`, …, with particles of the type.
function _files_with_type(snapbase, parttype)
    files =
        isfile(snapbase) ? [snapbase] :
        [string(snapbase, ".", n) for n in 0:(read_header(snapbase).num_files - 1)]
    return filter(file -> read_header(file).npart[parttype + 1] > 0, files)
end

# The header, the info lines, and the positions of the blocks of the file in Gadget format 1.
function _format1_file(file::AbstractString, format::GadgetFormat1)
    h = read_header(file)
    # the info lines of each file have only the blocks that the file has, also the info lines of the format
    infolines = format.infolines
    infolines =
        isnothing(infolines) ?
        _get_default_infolines_format1(h, h.npart, format.is_inifile, format.has_chem, format.has_bh) :
        _infolines_with_particles(infolines, h.npart)
    positions = GadgetIO.get_block_positions_format1(file)
    length(positions) >= length(infolines) || throw(
        ArgumentError(
            "the file $file has $(length(positions)) blocks, but the info lines of Gadget format 1 give " *
            "$(length(infolines)) blocks for its particles",
        ),
    )
    _check_format1_records(file, h, infolines, positions)
    return (; format, file, h, infolines, positions)
end

# Throws an error if the length of the record of a block in the file does not match the size that its info line gives
# for the particles in the file. `positions` are the starts of the data of the blocks, after the record markers. The
# markers hold the lengths modulo 2^32.
function _check_format1_records(file, h, infolines, positions)
    open(file) do io
        swap = read(io, Int32) != 256
        for (i, info) in enumerate(infolines)
            n = sum(h.npart[j] for j in 1:6 if isone(info.is_present[j]))
            expected = info.n_dim * sizeof(info.data_type) * n
            seek(io, positions[i] - 4)
            actual = read(io, UInt32)
            swap && (actual = bswap(actual))
            actual == mod(expected, UInt64(2)^32) || throw(
                ArgumentError(
                    "the record of the block $i of the file $file, which the info lines of Gadget format 1 give " *
                    "as $(info.block_name), has $actual bytes, but its info line gives $expected bytes for the " *
                    "$n particles of its types in the file; pass the info lines of the file with " *
                    "GadgetFormat1(; infolines) or set the keyword arguments of GadgetFormat1 to describe the file",
                ),
            )
        end
    end
    return nothing
end

# The values of the block of the particle type in the file in Gadget format 1, given by `_format1_file`.
function _read_file_block_format1(f::NamedTuple, block, parttype)
    i = _get_infoline_index(block, f.infolines)
    _check_block_present(f.infolines[i], parttype)
    haskey(f.positions, i) || throw(
        ArgumentError(
            "the file $(f.file) has no block $i, which the info lines of Gadget format 1 give as $block",
        ),
    )
    return read_block(
        f.file,
        i;
        parttype,
        info=f.infolines[i],
        block_position=f.positions[i],
        f.h,
    )::AbstractArray
end

# The blocks of the particles of the type whose IDs are in the set `ids`, read from each file in Gadget format 1, in
# the order of the files. The other blocks are read only from the files with particles of these IDs.
function _read_ids_format1(snapbase, format::GadgetFormat1, blocks, ids::AbstractSet, parttype)
    perfile = map(_files_with_type(snapbase, parttype)) do file
        f = _format1_file(file, format)
        fileids = _read_file_block_format1(f, "ID", parttype)
        inds = findall(in(ids), fileids)
        return Dict(map(blocks) do block
                block == "ID" && return block => fileids[inds]
                isempty(inds) && return block => _empty_block(f.infolines, block, _float_type(f.h))
                return block => _select_particles(_read_file_block_format1(f, block, parttype), inds)
            end)
    end
    return Dict(block => _join_files([d[block] for d in perfile]) for block in blocks)
end

_select_particles(a::AbstractVector, inds) = a[inds]
_select_particles(a::AbstractMatrix, inds) = a[:, inds]

# The Gadget type of the particle type `ptype`, the requested properties `props_tmp` and their blocks without the masses
# given by the header, and these masses as returned by `_header_mass!`. The properties are copied, so that the same
# vector of properties can be requested for several types.
function _type_request(s::GadgetSnapshot, config, params, ptype, props_tmp, units, unitful)
    props_tmp isa AbstractVector || throw(
        ArgumentError(
            "the properties of a particle type are given as a vector, e.g., :gas => [:pos], but the ones of " *
            "$(repr(ptype)) are $(repr(props_tmp))",
        ),
    )
    props = copy(props_tmp)
    _check_particle_type(config, ptype)
    ptypeint = config.particle_types[ptype]
    for prop in props
        _assert_prop_available(config.particle_config, prop)
    end
    propstrings = getindex.((config.particle_config,), props)
    headermass = _header_mass!(s, ptype, props, propstrings, config, params, units, unitful)
    # the blocks of a type with particles have to be in the files, with values of the type
    if get_total_particles(read_header(s), ptypeint) > 0
        infolines = _type_infolines(s, config.format, ptypeint)
        foreach(block -> _check_block_available(infolines, block, ptype, ptypeint, s), unique(propstrings))
    end
    return ptypeint, props, propstrings, headermass
end

function _check_particle_type(config, ptype)
    haskey(config.particle_types, ptype) || throw(
        ArgumentError(
            "the particle type $(repr(ptype)) is not in the config of the simulation, whose particle types are " *
            "$(join(repr.(CosmoReaderBase.particle_types(config)), ", "))",
        ),
    )
    return nothing
end

function _check_block_available(infolines, block, ptype, ptypeint, s::GadgetSnapshot)
    i = findfirst(info -> info.block_name == block, infolines)
    isnothing(i) && throw(ArgumentError("the block $block is not in the particle files of snapshot $(s.id)"))
    isone(infolines[i].is_present[ptypeint + 1]) || throw(
        ArgumentError(
            "the block $block of snapshot $(s.id) has no values of the particle type $(repr(ptype))",
        ),
    )
    return nothing
end

# Whether the particles in a cuboid are read with the Peano-Hilbert keys of the key files: `use_keys=nothing` uses
# them if they exist, and `use_keys=true` requires them.
function _use_keys(s::GadgetSnapshot, snapbase::String, format, use_keys)
    format isa GadgetFormat1 &&
        use_keys === true &&
        throw(
            ArgumentError(
                "the particles of Gadget format 1 are read without the key files, so use_keys cannot be true",
            ),
        )
    format isa GadgetFormat1 && return false
    use_keys === false && return false
    # GadgetIO reads the keys from the files `.0.key`, `.1.key`, … with the index file `.key.index`
    keyfiles = (snapbase * ".0.key", snapbase * ".key.index")
    haskeys = all(isfile, keyfiles)
    use_keys === true &&
        !haskeys &&
        throw(
            ArgumentError(
                "snapshot $(s.id) does not have the key files $(join(basename.(keyfiles), " and ")), which " *
                "use_keys=true requires",
            ),
        )
    return haskeys
end

# Each particle type can be requested once, since the particles of a type are stored under the type.
function _assert_unique_types(typeprops)
    types = [type for (type, _) in typeprops]
    allunique(types) && return nothing
    duplicate = first(t for t in types if count(==(t), types) > 1)
    throw(ArgumentError("the particle type $(repr(duplicate)) appears more than once in typeprops"))
end

function _assert_prop_available(c::PropertyConfig, prop)
    prop isa Symbol ||
        throw(ArgumentError("the properties are given as Symbols, but $(repr(prop)) is not one"))
    if !haskey(c, prop)
        throw(
            ArgumentError(
                "the property :$prop is not in the config of the simulation; if the snapshots have it, add it with " *
                "ConfigManager.add_property! or ConfigManager.add_identifier!",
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
    CosmoReaderBase.read_particles(
        s::GadgetSnapshot,
        typeprops::AbstractVector{<:Union{Tuple,Pair}};
        files=nothing,
        units::Symbol=:physical,
        unitful::Bool=false,
        verbose::Bool=false,
    )

Reads the properties of the particle types of `typeprops`, a vector of pairs of a particle type and its properties,
as defined by [`read_particles`](@extref CosmoReaderBase.read_particles). The keyword argument `files` restricts the
reading to some of the files of a snapshot in several files.

A block that is requested under several identifiers is read once and returned under each of them. A particle type
without particles in the snapshot, or in the files of `files`, has empty arrays of the requested properties.

# Keyword arguments
- `files=nothing`: which of the files `.0`, `.1`, … of a snapshot in several files to read. An integer `n` reads the
  first `n` files (all files if there are fewer). A collection of distinct integers reads those files, in ascending
  order for a set. The files are read one after the other, so reading most of them this way takes longer than reading
  the whole snapshot. Only the methods that read whole snapshots take `files`: this one, `read_particles(s; files)`,
  and `read_particles(s, type; files)`. The particles in a volume or with given IDs are read from all files.
- `units::Symbol=:physical`, `unitful::Bool=false`, `verbose::Bool=false`: as defined by
  [`read_particles`](@extref CosmoReaderBase.read_particles)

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
    _check_snapdata(s)
    _assert_unique_types(typeprops)
    if !isnothing(files)
        isfile(s.snapbase::String) && throw(
            ArgumentError(
                "snapshot $(s.id) is a single file, so the keyword argument files cannot select some of its files",
            ),
        )
        return _read_particles_from_files(s, typeprops, files; units, unitful, verbose)
    end
    snapbase = s.snapbase::String
    return _read_particles(s, snapbase, read_header(s), typeprops; units, unitful, verbose)
end

# The particles in the file or files `snapbase` of the snapshot, whose header `h` gives the numbers of particles.
# GadgetIO does not log what it reads here, so `verbose` logs the blocks.
function _read_particles(s::GadgetSnapshot, snapbase::String, h, typeprops; units, unitful, verbose)
    config = s |> get_simulation |> CosmoReaderBase.get_config
    params = _get_snapparams(s)

    pc = SimulationParticleCollection(s)
    # the files are read once for all types, when a type has particles
    blockfiles = nothing
    for (ptype, props_tmp) in typeprops
        ptypeint, props, propstrings, headermass =
            _type_request(s, config, params, ptype, props_tmp, units, unitful)
        # the type is asserted before `Particles(ptype)`, which also accepts `AllParticles`, so that it stays a `Symbol`
        p = Particles(ptype::Symbol)
        npart = _number_of_particles(h, snapbase, ptypeint)

        blocks = unique(propstrings)
        for block in blocks
            verbose && @info "Reading block $block of $(repr(ptype)) from $(basename(snapbase))"
        end
        vals = if iszero(npart)
            infolines = _infolines_of_type(s, config.format, ptypeint)
            Dict(block => _empty_block(infolines, block, _float_type(h)) for block in blocks)
        else
            isnothing(blockfiles) && (blockfiles = _block_files(snapbase, config.format, h))
            _read_blocks(blockfiles, blocks, ptypeint)
        end
        for block in blocks
            _set_block!(p, block, vals[block], props, propstrings, config, params, units, unitful)
        end

        _set_header_mass!(p, headermass, npart)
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
    _assert_unique_types(typeprops)
    snapbase = string(s.snapbase)::String

    config = s |> get_simulation |> CosmoReaderBase.get_config
    params = _get_snapparams(s)

    all(id -> id isa Integer && !(id isa Bool), ids) ||
        throw(ArgumentError("the IDs of the particles have to be integers, but are $(repr(ids))"))
    # each particle whose ID is requested is read once, however often the ID is requested
    idset = Set(ids)
    pc = SimulationParticleCollection(s)
    for (ptype, props_tmp) in typeprops
        ptypeint, props, propstrings, headermass =
            _type_request(s, config, params, ptype, props_tmp, units, unitful)
        # the type is asserted before `Particles(ptype)`, which also accepts `AllParticles`, so that it stays a `Symbol`
        p = Particles(ptype::Symbol)

        # the IDs are always read
        blocks = unique!([propstrings; "ID"])
        pdict = if iszero(_number_of_particles(read_header(s), snapbase, ptypeint))
            _empty_blocks(s, config.format, blocks, ptypeint)
        elseif config.format isa GadgetFormat1
            _read_ids_format1(snapbase, config.format, blocks, idset, ptypeint)
        else
            filter_function = file -> _id_indices_in_file(file, idset, ptypeint)
            read_blocks_filtered(snapbase, blocks; filter_function, parttype=ptypeint, verbose)
        end

        for (propstring, val) in pairs(pdict)
            _set_block!(p, propstring, val, props, propstrings, config, params, units, unitful)
        end

        _set_header_mass!(p, headermass, length(pdict["ID"]))

        pc[ptype] = p
    end

    return CosmoReaderBase.record_units!(pc, units, unitful)
end

# The sorted indices of the particles of type `parttype` in the file whose IDs are in the set `ids`. Sorted indices
# let GadgetIO read consecutive particles together.
function _id_indices_in_file(file::AbstractString, ids::AbstractSet, parttype)
    iszero(read_header(file).npart[parttype + 1]) && return Int[]
    return findall(in(ids), read_block(file, "ID"; parttype))
end

# The element types and numbers of values per particle of the blocks of `default_particle_config` that GadgetIO's
# default info lines lack or give differently from OpenGadget3: `BHPC` is an integer of the size of `int`, which
# GadgetIO reads as `UInt32`.
const _BLOCK_ELEMENT_TYPES = Dict{String,Tuple{DataType,Int}}("BHPC" => (UInt32, 1), "MACH" => (Float32, 1))

# The values of the block for a particle type without particles: an empty array with the element type and the
# number of values per particle of the info line of the block. The info lines need not mark the block as present for
# a type without particles, e.g., the default ones of format 1 for the masses.
function _empty_block(infolines, block, floattype=Float32)
    i = findfirst(info -> info.block_name == block, infolines)
    if isnothing(i)
        # the files do not have the blocks of types without particles, e.g., AGE before stars form, so their values have
        # the element type and number of values per particle of `_BLOCK_ELEMENT_TYPES` or GadgetIO's default info
        # lines, with the precision `floattype` of the files for floating-point values
        if haskey(_BLOCK_ELEMENT_TYPES, block)
            T, n_dim = _BLOCK_ELEMENT_TYPES[block]
        else
            d = findfirst(info -> info.block_name == block, GadgetIO.default_info_lines)
            isnothing(d) && throw(ArgumentError("the block $block is not in the files of the snapshot"))
            T = GadgetIO.default_info_lines[d].data_type
            n_dim = GadgetIO.default_info_lines[d].n_dim
        end
        T <: AbstractFloat && (T = floattype)
        return isone(n_dim) ? T[] : Matrix{T}(undef, n_dim, 0)
    end
    info = infolines[i]
    return isone(info.n_dim) ? info.data_type[] : Matrix{info.data_type}(undef, info.n_dim, 0)
end

# The empty values of the blocks of a particle type without particles in the snapshot.
function _empty_blocks(s::GadgetSnapshot, format, blocks, ptypeint)
    infolines = _infolines_of_type(s, format, ptypeint)
    floattype = _float_type(read_header(s))
    return Dict(block => _empty_block(infolines, block, floattype) for block in blocks)
end

# The floating-point type of the blocks of the files with the header.
_float_type(h) = iszero(h.flag_doubleprecision) ? Float32 : Float64

# The info lines for the empty blocks of the particle type. A type with particles has the ones of its first file with
# particles. For a type without particles in the snapshot, they are the ones of the types with particles, which give the
# shapes of the blocks in the files that have them, followed by the ones of the first file. The info lines given in
# Gadget format 1 are not restricted to the types with particles, so that the given element types and numbers of values
# are kept.
function _infolines_of_type(s::GadgetSnapshot, format, ptypeint)
    h = read_header(s)
    get_total_particles(h, ptypeint) > 0 && return _type_infolines(s, format, ptypeint)
    format isa GadgetFormat1 && !isnothing(format.infolines) && return format.infolines
    withparticles = [t for t in 0:5 if get_total_particles(h, t) > 0]
    return reduce(
        vcat,
        [[_type_infolines(s, format, t) for t in withparticles]; [_snapshot_infolines(s, format)]],
    )
end

# The block has to have values of the particle type, which GadgetIO does not check when it is given the position of
# the block.
function _check_block_present(info, parttype)
    isone(info.is_present[parttype + 1]) || throw(
        ArgumentError("the block $(info.block_name) has no values of the particles of Gadget type $parttype"),
    )
    return nothing
end


"""
    CosmoReaderBase.read_particles(s::GadgetSnapshot; kwargs...)
    CosmoReaderBase.read_particles(s::GadgetSnapshot, type::Symbol; kwargs...)

Reads the particles of all types of the particle config, or of the type `type`, with all its properties whose blocks
the snapshot has for the type, and the masses if they are given by the header. Types without particles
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
    foreach(type -> _check_particle_type(config, type), types)
    nonempty = filter(type -> get_total_particles(h, config.particle_types[type]) > 0, types)
    typeprops = [
        type => _block_properties(
            config,
            _type_infolines(s, config.format, config.particle_types[type]),
            h,
            type,
        ) for type in nonempty
    ]
    pc = read_particles(s, typeprops; units, unitful, kwargs...)
    for type in types
        # the type is asserted before `Particles(type)`, which also accepts `AllParticles`, so that it stays a `Symbol`
        t = type::Symbol
        t in nonempty || (pc[t] = Particles(t))
    end
    return pc
end

# The info lines of the blocks in the particle files of the snapshot in Gadget format 1: the ones of the format or the
# default info lines for the header of the snapshot, for the blocks of the particle types that the snapshot has. They
# are kept in the cache of the simulation.
function _infolines_format1(s::GadgetSnapshot, format::GadgetFormat1)
    infolines = format.infolines
    return _cached!(_cache(get_simulation(s)).infolines, s.id) do
        h = read_header(s)
        return if isnothing(infolines)
            _get_default_infolines_format1(h, h.nall, format.is_inifile, format.has_chem, format.has_bh)
        else
            _infolines_with_particles(infolines, h.nall)
        end
    end
end

# The info lines of the blocks of the particle files of the snapshot, from its first file in format 2.
_snapshot_infolines(s::GadgetSnapshot, ::GadgetFormat2) =
    _cached!(() -> _read_info_format2(s.snapbase::String, s), _cache(get_simulation(s)).infolines, s.id)

# The info block of the file in Gadget format 2. GadgetIO returns its default info lines for files without an info
# block, which need not describe the files.
function _read_info_format2(file, s::GadgetSnapshot)
    infolines = read_info(file)
    infolines === GadgetIO.default_info_lines && throw(
        ArgumentError(
            "the particle files of snapshot $(s.id) have no info block, which is needed to read Gadget format 2",
        ),
    )
    return infolines
end
_snapshot_infolines(s::GadgetSnapshot, format::GadgetFormat1) = _infolines_format1(s, format)

# The info lines of the blocks of the particle type `ptypeint` in the particle files of the snapshot. In format 2,
# Gadget writes the info block of each file with only the types that the file has particles of, so the info block of
# the first file with particles of the type is taken, as GadgetIO reads the blocks with it.
_type_infolines(s::GadgetSnapshot, format::GadgetFormat1, _) = _infolines_format1(s, format)
function _type_infolines(s::GadgetSnapshot, ::GadgetFormat2, ptypeint)
    return _cached!(_cache(get_simulation(s)).typeinfolines, (s.id, ptypeint)) do
        return _read_info_format2(_first_file_with_type(s, ptypeint), s)
    end
end

# The first particle file of the snapshot with particles of the type, which the snapshot has to have.
function _first_file_with_type(s::GadgetSnapshot, ptypeint)
    snapbase = s.snapbase::String
    isfile(snapbase) && return snapbase
    for i in 0:(read_header(s).num_files - 1)
        file = string(snapbase, ".", i)
        read_header(file).npart[ptypeint + 1] > 0 && return file
    end
    throw(ArgumentError("snapshot $(s.id) has no particles of Gadget type $ptypeint"))
end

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
    return _read_particles_from_files(s, typeprops, 0:(Int(min(nfiles, nfilesmax)) - 1); kwargs...)
end

function _read_particles_from_files(::GadgetSnapshot, _, files::Bool; kwargs...)
    throw(
        ArgumentError(
            "the keyword argument `files` has to be an integer or a collection of integers, but is $files",
        ),
    )
end

function _read_particles_from_files(s::GadgetSnapshot, typeprops, files; units, unitful, verbose)
    isset = files isa AbstractSet
    files = collect(files)
    all(file -> file isa Integer && !(file isa Bool), files) || throw(
        ArgumentError(
            "the keyword argument `files` has to be an integer or a collection of integers, but is $files",
        ),
    )
    # the particles of a set are read in the order of the files
    isset && sort!(files)
    isempty(files) &&
        throw(ArgumentError("the keyword argument `files` selects no files of snapshot $(s.id)"))
    allunique(files) ||
        throw(ArgumentError("the keyword argument `files` selects a file more than once: $files"))
    nfiles = read_header(s).num_files
    all(in(0:(nfiles - 1)), files) || throw(
        ArgumentError(
            "the keyword argument `files` selects the files $files, but snapshot $(s.id) has the files 0 to " *
            "$(nfiles - 1)",
        ),
    )
    pcs = map(files) do i
        file = string(s.snapbase, ".", i)
        return _read_particles(s, file, read_header(file), typeprops; units, unitful, verbose)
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
        throw(ArgumentError("the headers of the files of the snapshot have different masses"))
    return Fill(mass, sum(length, nonempty))
end
_join_files(vals::AbstractVector{<:AbstractVector}) = reduce(vcat, vals)
_join_files(vals::AbstractVector{<:AbstractMatrix}) = reduce(hcat, vals)
_join_files(vals::AbstractVector{<:NamedRowArray}) =
    NamedRowArray(_join_files([parent(v) for v in vals]), first(vals).rownames)
