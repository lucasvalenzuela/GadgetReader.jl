# The marker of the constructor of `GadgetSnapshot` for the files that the snapshot manager finds.
struct _FoundFiles end

"""
    struct GadgetSnapshot <: AbstractSnapshot{GadgetSimulation}
        sim::GadgetSimulation
        id::Int
        snapbase::Union{Nothing,String}
        subbase::Union{Nothing,String}
    end

Snapshot of a [`GadgetSimulation`](@ref), returned by the snapshot functions of CosmoReaderBase, e.g.,
`get_snapshot(sim, id)`.

# Fields
- `sim`: the simulation
- `id`: the ID of the snapshot
- `snapbase`: the path of the particle files of the snapshot without the file numbers `.0`, `.1`, …, e.g.,
  `path/to/simulation/snapdir_123/snap_123`, or `nothing` if the snapshot has no particle files
- `subbase`: the same for the subfind files, e.g., `path/to/simulation/groups_123/sub_123`, or `nothing` if the
  snapshot has no subfind files

The paths are the ones that [`snapbase`](@ref snapbase(::GadgetSnapshot)) and
[`subbase`](@ref subbase(::GadgetSnapshot)) return for the simulation's snapshot manager, as
normalized absolute paths. Snapshots are returned by `get_snapshot` and the other snapshot functions; they are not
created with the constructor, since the cache of the simulation keeps the objects of a snapshot, such as its header,
by its ID.
"""
struct GadgetSnapshot <: AbstractSnapshot{GadgetSimulation}
    sim::GadgetSimulation
    id::Int
    snapbase::Union{Nothing,String}
    subbase::Union{Nothing,String}

    # the snapshot with the files that the snapshot manager finds for it
    GadgetSnapshot(sim::GadgetSimulation, id::Int, snapbase, subbase, ::_FoundFiles) =
        new(sim, id, snapbase, subbase)
end

# The paths of a snapshot are the ones that the snapshot manager finds for it, since the cache of the simulation keeps
# the objects of a snapshot by its ID.
function GadgetSnapshot(sim::GadgetSimulation, id::Integer, snapbase, subbase)
    s = _find_snapshot(sim, Int(id))
    given = (
        _abspath(snapbase, "the path of the particle files"),
        _abspath(subbase, "the path of the subfind files"),
    )
    given == (s.snapbase, s.subbase) || throw(
        ArgumentError(
            "the paths of snapshot $id of $(CosmoReaderBase.get_name(sim)) are $(repr(s.snapbase)) and " *
            "$(repr(s.subbase)), not $(repr(given[1])) and $(repr(given[2])); snapshots are created with the " *
            "snapshot functions, e.g., get_snapshot(sim, $id)",
        ),
    )
    return s
end


function _header_file(s::GadgetSnapshot)
    has_snapdata(s) && return s.snapbase::String
    has_subdata(s) && return s.subbase::String
    throw(
        ArgumentError(
            "snapshot $(s.id) of $(CosmoReaderBase.get_name(get_simulation(s))) has no particle or subfind files",
        ),
    )
end

# The header of the particle data, or of the subfind output if the snapshot has no particle data, which is cached
# for each file.
function GadgetIO.read_header(s::GadgetSnapshot)
    file = _header_file(s)
    return _cached!(() -> read_header(file), _cache(get_simulation(s)).headers, file)
end

# The header of the subfind output is cached for each snapshot ID.
GadgetIO.read_subfind_header(s::GadgetSnapshot) = _subfind_header(s)

"""
    CosmoParticles.redshift(s::GadgetSnapshot)

Returns the redshift of the snapshot from its header, or 0 for a non-cosmological simulation.

# Examples
```jldoctest
julia> redshift(get_snapshot(sim, 2))
1.0
```
"""
CosmoParticles.redshift(s::GadgetSnapshot) = _get_snapparams(s).z

function CosmoReaderBase.simulation_time_isolated(
    s::GadgetSnapshot;
    units::Symbol=:physical,
    unitful::Bool=false,
)
    CosmoReaderBase.is_cosmological(get_simulation(s)) && throw(
        ArgumentError(
            "the time of a snapshot of a cosmological simulation is given by its scale factor, not its header",
        ),
    )
    config = CosmoReaderBase.get_config(get_simulation(s))
    h = read_header(s)
    params = _get_snapparams(s)

    return CosmoReaderBase.convert_sim_to(
        h.time,
        :simulation_time,
        Dict(:simulation_time => config.time_units),
        params;
        units,
        unitful,
    )
end

# The parameters of the unit conversions, the Hubble parameter and the redshift of the header, which is 0 for a
# non-cosmological simulation.
function _read_snapparams(s::GadgetSnapshot)
    h = read_header(s)
    h.h0 > 0 || throw(
        ArgumentError(
            "the header of snapshot $(s.id) gives the Hubble parameter $(h.h0); the Hubble parameter has to be " *
            "positive",
        ),
    )
    # OpenGadget3 converts its units with the Hubble parameter of the header also in non-cosmological simulations,
    # whose redshift is 0
    z = CosmoReaderBase.is_cosmological(get_simulation(s)) ? h.z : 0.0
    return CosmoReaderBase.SnapParams{Float64,Float64}(h.h0, z)
end

# The `CosmoReaderBase.SnapParams` of the snapshot for the conversion of units. They are read from the header of the
# snapshot the first time they are needed for a snapshot ID and then taken from the cache of the simulation.
function _get_snapparams(sim::GadgetSimulation, snapshotid::Integer)
    id = Int(snapshotid)
    return _cached!(() -> _read_snapparams(get_snapshot(sim, id)), _cache(sim).snapparams, id)
end

_get_snapparams(s::GadgetSnapshot) =
    _cached!(() -> _read_snapparams(s), _cache(get_simulation(s)).snapparams, s.id)

function Base.:(==)(s1::GadgetSnapshot, s2::GadgetSnapshot)
    s1.sim == s2.sim && s1.id == s2.id && s1.snapbase == s2.snapbase && s1.subbase == s2.subbase
end

# Equal snapshots have equal files and IDs, so the hash leaves out the simulation, which would be hashed as a whole.
Base.hash(s::GadgetSnapshot, h::UInt) =
    hash(s.subbase, hash(s.snapbase, hash(s.id, h ⊻ _GADGET_SNAPSHOT_SEED)))
const _GADGET_SNAPSHOT_SEED = 0x3d8f1c07a2b94e65 % UInt

# The compact form, e.g., in collections and error messages, leaves out the simulation and its config.
Base.show(io::IO, s::GadgetSnapshot) =
    print(io, "Snapshot ", s.id, " of ", CosmoReaderBase.get_name(get_simulation(s)))

function Base.show(io::IO, mime::MIME"text/plain", s::GadgetSnapshot)
    printstyled(io, "Snapshot $(s.id)"; bold=true)
    sim = get_simulation(s)
    if is_cosmological(get_simulation(s))
        println(io, " of ", CosmoReaderBase.get_name(sim), " at z = ", round(redshift(s); sigdigits=4))
    else
        t = simulation_time(s; unitful=true)
        println(
            io,
            " of ",
            CosmoReaderBase.get_name(sim),
            " at t = ",
            round(ustrip(t); sigdigits=4) * unit(t),
        )
    end

    # print available files
    print(io, " available: ")
    if !isnothing(s.snapbase) && !isnothing(s.subbase)
        print(io, "particle and subfind data")
    elseif !isnothing(s.snapbase)
        print(io, "particle data")
    else
        print(io, "subfind data")
    end
end


"""
    GadgetReader.snapbase(s::GadgetSnapshot) -> Union{String,Nothing}

Returns the path of the particle files of the snapshot without the file numbers `.0`, `.1`, …, the path of the file
for a snapshot in a single file, or `nothing` if the snapshot has no particle files.

# Examples
```jldoctest
julia> s = get_snapshot(sim, 2);

julia> basename(GadgetReader.snapbase(s))
"snap_002"
```
"""
snapbase(s::GadgetSnapshot) = s.snapbase

"""
    GadgetReader.subbase(s::GadgetSnapshot) -> Union{String,Nothing}

Returns the path of the subfind files of the snapshot without the file numbers `.0`, `.1`, …, the path of the file
for a snapshot in a single file, or `nothing` if the snapshot has no subfind files.

# Examples
```jldoctest
julia> s = get_snapshot(sim, 2);

julia> basename(GadgetReader.subbase(s))
"sub_002"
```
"""
subbase(s::GadgetSnapshot) = s.subbase

"""
    CosmoReaderBase.has_snapdata(s::GadgetSnapshot)

Returns whether the snapshot has particle files.

See also [`has_subdata`](@ref CosmoReaderBase.has_subdata(::GadgetSnapshot)).

# Examples
```jldoctest
julia> has_snapdata(get_snapshot(sim, 4))
true
```
"""
CosmoReaderBase.has_snapdata(s::GadgetSnapshot) = !isnothing(s.snapbase)

"""
    CosmoReaderBase.has_subdata(s::GadgetSnapshot)

Returns whether the snapshot has subfind files, which hold the halos and subhalos.

See also [`has_snapdata`](@ref CosmoReaderBase.has_snapdata(::GadgetSnapshot)).

# Examples
```jldoctest
julia> has_subdata(get_snapshot(sim, 4))
false
```
"""
CosmoReaderBase.has_subdata(s::GadgetSnapshot) = !isnothing(s.subbase)


function CosmoReaderBase.particle_properties(s::GadgetSnapshot)
    config = CosmoReaderBase.get_config(get_simulation(s))
    if has_snapdata(s)
        # the blocks of the types with particles, which can be in other files than the first one
        h = read_header(s)
        types = filter(t -> get_total_particles(h, t) > 0, 0:5)
        infos =
            isempty(types) ? _snapshot_infolines(s, config.format) :
            reduce(vcat, [_type_infolines(s, config.format, t) for t in types])
        available_props = [info.block_name for info in infos]
        # the header gives the masses of the types with particles whose masses are not in the files
        any(t -> !iszero(h.massarr[t + 1]), types) && push!(available_props, "MASS")
        unique!(available_props)
    else
        available_props = String[]
    end
    return ConfigManager.properties(config.particle_config, available_props)
end

# The blocks with the blocks of the config whose alternatives are among them.
function _with_alternatives(blocks, config)
    for (block, alternatives) in config.subfind_block_alternatives
        any(in(blocks), alternatives) && push!(blocks, block)
    end
    return blocks
end

function CosmoReaderBase.halo_properties(s::GadgetSnapshot)
    config = CosmoReaderBase.get_config(get_simulation(s))
    if has_subdata(s)
        infos = read_info(s.subbase)
        available_props =
            _with_alternatives([info.block_name for info in infos if info.is_present[1] == 1], config)
    else
        available_props = String[]
    end
    return ConfigManager.properties(config.halo_config, available_props)
end

function CosmoReaderBase.subhalo_properties(s::GadgetSnapshot)
    config = CosmoReaderBase.get_config(get_simulation(s))
    if has_subdata(s)
        infos = read_info(s.subbase)
        available_props =
            _with_alternatives([info.block_name for info in infos if info.is_present[2] == 1], config)
    else
        available_props = String[]
    end
    return ConfigManager.properties(config.subhalo_config, available_props)
end

_property_config(config::GadgetReaderConfig, ::Type{<:AbstractParticles}) = config.particle_config
_property_config(config::GadgetReaderConfig, ::Type{<:Halo}) = config.halo_config
_property_config(config::GadgetReaderConfig, ::Type{<:Subhalo}) = config.subhalo_config
_property_config(::GadgetReaderConfig, ::Type) = nothing

function CosmoReaderBase.property_identifiers(
    s::GadgetSnapshot,
    prop::Symbol,
    T::Type{<:Union{AbstractParticles,AbstractHalo}}=AbstractParticles,
)
    c = _property_config(CosmoReaderBase.get_config(get_simulation(s)), T)
    (isnothing(c) || !haskey(c, prop)) && return [prop]
    return propertyidentifiers(c, c[prop])
end
