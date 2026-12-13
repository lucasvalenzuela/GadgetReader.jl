"""
    GadgetReaderConfig(; name, kwargs...)

Config of a Gadget simulation: what the files hold and where they are.

# Keyword arguments
- `name`: name of the simulation
- `isperiodic::Bool=true`: whether the simulation box is periodic
- `centered::Bool=false`: whether the origin of the coordinates is at the center of the box, as for the zoom-in
  simulations of OpenGadget3; otherwise it is at a corner of the box
- `is_cosmological::Bool=true`: whether the simulation is cosmological, that is whether the redshift evolves
- `format::AbstractGadgetFormat=GadgetFormat2()`: the format of the files, [`GadgetFormat1`](@ref) or
  [`GadgetFormat2`](@ref)
- `particle_types::ParticleTypeConfig{Int}=default_particle_types()`: the particle types, see
  [`default_particle_types`](@ref)
- `particle_config::PropertyConfig{String}=default_particle_config()`: the blocks of the particles, which have to
  include the positions `:pos`, whose units are also the ones of the box; see [`default_particle_config`](@ref)
- `halo_config::PropertyConfig{String}=default_halo_config()`: the blocks of the halos in the subfind output, see
  [`default_halo_config`](@ref)
- `subhalo_config::PropertyConfig{String}=default_subhalo_config()`: the blocks of the subhalos in the subfind
  output, see [`default_subhalo_config`](@ref)
- `block_alternatives::Dict{String,Vector{String}}=default_block_alternatives()`: other names of blocks of the halo
  and subhalo configs; a block that the subfind output does not have is read under the first of its other names that
  the output has, see [`default_block_alternatives`](@ref)
- `time_units=default_time_units()`: the units of the time of non-cosmological simulations in the headers, as the
  factor that converts them and the unit; see [`default_time_units`](@ref)
- `snapshot_manager::AbstractSnapshotManager=SnapshotManager()`: the manager that finds the files of the snapshots,
  see [`SnapshotManager`](@ref)
- `mergertree_manager::AbstractMergerTreeManager=LHaloOrPoorMansTreeManager(default_tree_config())`: the manager of
  the merger trees
- `auxdir=nothing`: directory of the files that GadgetReader creates for the simulation, the start indices of
  [`create_halo_subhalo_start_indices`](@ref) and the Poor Man's Tree, or `nothing`

The config has these keyword arguments as fields, and its field `cache` holds the objects read from the files of the
simulation. The cache belongs to the directory of the first simulation that uses the config: for another directory,
use a [`copy`](@ref Base.copy(::GadgetReaderConfig)) of the config, which has an empty cache.

# Examples
```jldoctest
julia> config = GadgetReaderConfig(; name="Box", centered=true);

julia> config.centered, config.particle_config[:pos]
(true, "POS")
```
"""
struct GadgetReaderConfig <: AbstractCosmoReaderConfig
    name::String
    isperiodic::Bool
    centered::Bool
    is_cosmological::Bool
    format::AbstractGadgetFormat
    particle_types::ParticleTypeConfig{Int}
    particle_config::PropertyConfig{String}
    halo_config::PropertyConfig{String}
    subhalo_config::PropertyConfig{String}
    block_alternatives::Dict{String,Vector{String}}
    time_units::Tuple{Any,Any}
    snapshot_manager::AbstractSnapshotManager
    mergertree_manager::AbstractMergerTreeManager
    auxdir::Union{Nothing,String}
    cache::GadgetCache

    function GadgetReaderConfig(;
        name,
        isperiodic=true,
        centered=false,
        is_cosmological=true,
        format=GadgetFormat2(),
        particle_types=default_particle_types(),
        particle_config=default_particle_config(),
        halo_config=default_halo_config(),
        subhalo_config=default_subhalo_config(),
        block_alternatives=default_block_alternatives(),
        time_units=default_time_units(),
        snapshot_manager=SnapshotManager(),
        mergertree_manager=LHaloOrPoorMansTreeManager(default_tree_config()),
        auxdir=nothing,
    )
        haskey(particle_config, :pos) || throw(
            ArgumentError(
                "the particle config has to have the positions :pos, whose units are also the ones of the box",
            ),
        )
        time_units isa Tuple{Any,Any} || throw(
            ArgumentError(
                "the time units have to be a tuple of the conversion factor and the unit, but are $(repr(time_units))",
            ),
        )
        return new(
            name,
            isperiodic,
            centered,
            is_cosmological,
            format,
            particle_types,
            particle_config,
            halo_config,
            subhalo_config,
            block_alternatives,
            time_units,
            snapshot_manager,
            mergertree_manager,
            auxdir,
            GadgetCache(),
        )
    end
end

"""
    copy(config::GadgetReaderConfig)

Returns a copy of the config with copies of its particle types and property configs and an empty cache, so that it
can be used for a simulation in another directory.

# Examples
```jldoctest
julia> config = GadgetReaderConfig(; name="Box");

julia> copy(config).particle_config === config.particle_config
false
```
"""
Base.copy(config::GadgetReaderConfig) = GadgetReaderConfig(;
    config.name,
    config.isperiodic,
    config.centered,
    config.is_cosmological,
    config.format,
    particle_types=copy(config.particle_types),
    particle_config=copy(config.particle_config),
    halo_config=copy(config.halo_config),
    subhalo_config=copy(config.subhalo_config),
    block_alternatives=Dict(
        block => copy(alternatives) for (block, alternatives) in config.block_alternatives
    ),
    config.time_units,
    config.snapshot_manager,
    mergertree_manager=_copy_manager(config.mergertree_manager),
    config.auxdir,
)

CosmoReaderBase.particle_types(config::GadgetReaderConfig) =
    sort!(collect(keys(config.particle_types.identifiers)); by=t -> particleindex(config.particle_types, t))
CosmoReaderBase.particle_properties(config::GadgetReaderConfig) =
    ConfigManager.properties(config.particle_config)
CosmoReaderBase.halo_properties(config::GadgetReaderConfig) = ConfigManager.properties(config.halo_config)
CosmoReaderBase.subhalo_properties(config::GadgetReaderConfig) =
    ConfigManager.properties(config.subhalo_config)
