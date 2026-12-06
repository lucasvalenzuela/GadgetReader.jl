"""
    struct GadgetSnapshot{P,T} <: AbstractSnapshot{GadgetSimulation}
        sim::GadgetSimulation{P}
        id::T
        snapbase::Union{Nothing,String}
        subbase::Union{Nothing,String}
    end

Holds a snapshot of a Gadget simulation in format 2.

# Fields
- `sim::GadgetSimulation`: Simulation
- `id::T`: ID of the snapshot, typically an integer
- `snapbase::Union{Nothing,String}`: base file name of the particle data of the snapshot, always without the '.0', '.1', etc. (e.g.
  `path/to/simulation/snapdir_123/snap_123`). This is `nothing` if there is no particle data for the snapshot.
- `subbase::Union{Nothing,String}`: base file name of the subfind output, always without the '.0', '.1', etc. (e.g.
  `path/to/simulation/groups_123/sub_123`). This is `nothing` if there is no subfind data for the snapshot.
"""
struct GadgetSnapshot{P,T} <: AbstractSnapshot{GadgetSimulation}
    sim::GadgetSimulation{P}
    id::T
    snapbase::Union{Nothing,String}
    subbase::Union{Nothing,String}
end

# The header of the particle data, or of the subfind output if the snapshot has no particle data.
@memoize _memoized_read_header(s::GadgetSnapshot) = read_header(_header_file(s))

function _header_file(s::GadgetSnapshot)
    has_snapdata(s) && return s.snapbase::String
    has_subdata(s) && return s.subbase::String
    throw(
        ArgumentError(
            "snapshot $(s.id) of $(CosmoReaderBase.get_name(get_simulation(s))) has no particle or subfind files",
        ),
    )
end

GadgetIO.read_header(s::GadgetSnapshot) = @lock MEMOIZE_LOCK _memoized_read_header(s)
# The header of the subfind output is cached for each snapshot ID.
GadgetIO.read_subfind_header(s::GadgetSnapshot) = _subfind_header(s)

CosmoParticles.redshift(s::GadgetSnapshot) = _get_snapparams(s).z

function CosmoReaderBase.simulation_time_isolated(
    s::GadgetSnapshot;
    units::Symbol=:physical,
    unitful::Bool=false,
)
    config = CosmoReaderBase.get_config(get_simulation(s))
    h = read_header(s)
    h0 = config.is_cosmological ? h.h0 : 1
    params = CosmoReaderBase.SnapParams(h0, h.z)

    return CosmoReaderBase.convert_sim_to(
        h.time,
        :simulation_time,
        config.particle_config.units,
        params;
        units,
        unitful,
    )
end

function CosmoReaderBase.prev_snapshot(s::GadgetSnapshot; kwargs...)
    sim = get_simulation(s)
    CosmoReaderBase.get_config(sim).snapshot_manager.prev_snapshot(s; kwargs...)
end

function CosmoReaderBase.next_snapshot(s::GadgetSnapshot; kwargs...)
    sim = get_simulation(s)
    CosmoReaderBase.get_config(sim).snapshot_manager.next_snapshot(s; kwargs...)
end

function _read_snapparams(s::GadgetSnapshot)
    h = read_header(s)
    h0 = CosmoReaderBase.is_cosmological(get_simulation(s)) ? h.h0 : 1
    return CosmoReaderBase.SnapParams{Float64,Float64}(h0, h.z)
end

# The `CosmoReaderBase.SnapParams` of the snapshot for the conversion of units. They are read from the header of the
# snapshot the first time they are needed for a snapshot ID and then taken from the cache of the simulation.
function _get_snapparams(sim::GadgetSimulation, snapshotid::Integer)
    cache = CosmoReaderBase.get_config(sim).cache
    return _cached!(
        () -> _read_snapparams(get_snapshot(sim, snapshotid)),
        cache,
        Val(:snapparams),
        Int(snapshotid),
    )
end

function _get_snapparams(s::GadgetSnapshot)
    s.id isa Integer || return _read_snapparams(s)
    cache = CosmoReaderBase.get_config(get_simulation(s)).cache
    return _cached!(() -> _read_snapparams(s), cache, Val(:snapparams), Int(s.id))
end

function Base.:(==)(s1::GadgetSnapshot, s2::GadgetSnapshot)
    s1.sim == s2.sim && s1.id == s2.id && s1.snapbase == s2.snapbase && s1.subbase == s2.subbase
end

# Equal snapshots have equal files and IDs, so the hash leaves out the simulation, which would be hashed as a whole.
Base.hash(s::GadgetSnapshot, h::UInt) =
    hash(s.subbase, hash(s.snapbase, hash(s.id, h ⊻ _GADGET_SNAPSHOT_SEED)))
const _GADGET_SNAPSHOT_SEED = 0x3d8f1c07a2b94e65 % UInt

function Base.show(io::IO, mime::MIME"text/plain", s::GadgetSnapshot)
    printstyled(io, "Snapshot $(s.id)"; bold=true)
    sim = get_simulation(s)
    if is_cosmological(get_simulation(s))
        println(io, " of ", CosmoReaderBase.get_name(sim), " at z=", round(redshift(s); sigdigits=4))
    else
        println(
            io,
            " of ",
            CosmoReaderBase.get_name(sim),
            " at t=",
            round(typeof(1.0u"Gyr"), simulation_time(s; unitful=true); sigdigits=4),
        )
    end

    # print available files
    print(io, " available: ")
    if !isnothing(s.snapbase) && !isnothing(s.subbase)
        print(io, "particle and subfind data")
    elseif !isnothing(s.snapbase)
        print(io, "particle data")
    elseif !isnothing(s.subbase)
        print(io, "subfind data")
    else
        print(io, "no data")
    end
end


"""
    has_snapdata(s::GadgetSnapshot)

Returns whether the snapshot has particle data available.

See also [`has_subdata`](@ref).
"""
has_snapdata(s::GadgetSnapshot) = !isnothing(s.snapbase)

"""
    has_subdata(s::GadgetSnapshot)

Returns whether the snapshot has subfind data available on halos and subhalos.

See also [`has_snapdata`](@ref).
"""
has_subdata(s::GadgetSnapshot) = !isnothing(s.subbase)


function CosmoReaderBase.particle_properties(s::GadgetSnapshot)
    config = CosmoReaderBase.get_config(get_simulation(s))
    if has_snapdata(s)
        infos = read_info(s.snapbase)
        available_props = [info.block_name for info in infos]
    else
        available_props = String[]
    end
    return ConfigManager.properties(config.particle_config, available_props)
end

function CosmoReaderBase.halo_properties(s::GadgetSnapshot)
    config = CosmoReaderBase.get_config(get_simulation(s))
    if has_subdata(s)
        infos = read_info(s.subbase)
        available_props = [info.block_name for info in infos if info.is_present[1] == 1]
    else
        available_props = String[]
    end
    return ConfigManager.properties(config.halo_config, available_props)
end

function CosmoReaderBase.subhalo_properties(s::GadgetSnapshot)
    config = CosmoReaderBase.get_config(get_simulation(s))
    if has_subdata(s)
        infos = read_info(s.subbase)
        available_props = [info.block_name for info in infos if info.is_present[2] == 1]
    else
        available_props = String[]
    end
    return ConfigManager.properties(config.subhalo_config, available_props)
end
