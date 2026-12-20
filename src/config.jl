"""
    GadgetReaderConfig(; name, kind=:cosmological, kwargs...)

Config of a Gadget simulation: what the files hold and where they are.

The kind of simulation, `kind=:cosmological`, `:zoom`, or `:isolated`, sets the defaults of the other keyword
arguments: a zoom-in simulation has the low-resolution particle types `:bound1` and `:bound2`, an isolated simulation
has the particle types `:disk` and `:bulge` and is neither periodic nor cosmological, and both have the origin of
their coordinates at the center of the box. The kind also sets the row names of the masses of the subhalos by particle
type, the names of the Gadget types 0 to 5, see [`default_subhalo_config`](@ref).

A config belongs to the directory of the first simulation that uses it, since it holds the objects read from the
files of the simulation. The config holds copies of the `particle_types` and the configs that it is given, so changing
them afterward does not change the config.

# Keyword arguments
- `name`: name of the simulation
- `kind::Symbol=:cosmological`: the kind of simulation, which sets the defaults of the following keyword arguments
- `isperiodic::Bool=kind !== :isolated`: whether the simulation box is periodic
- `centered::Bool=kind !== :cosmological`: whether the origin of the coordinates is at the center of the box, as for
  the zoom-in and isolated simulations of OpenGadget3; otherwise it is at a corner of the box
- `is_cosmological::Bool=kind !== :isolated`: whether the simulation is cosmological, that is, whether the redshift
  evolves
- `format::AbstractGadgetFormat=GadgetFormat2()`: the format of the files, [`GadgetFormat1`](@ref) or
  [`GadgetFormat2`](@ref)
- `particle_types::ParticleTypeConfig{Int}=default_particle_types(kind)`: the particle types, whose indices have to
  be their Gadget types plus one; the config holds a copy; see [`default_particle_types`](@ref)
- `particle_config::PropertyConfig{String}=default_particle_config(kind; is_cosmological, time_units)`: the blocks of
  the particles, which have to include the positions `:pos`, whose units are also the ones of the box; the formation
  times, the block `AGE`, have no units in cosmological simulations and the unit of `time_units` in non-cosmological
  ones; the config holds a copy; see [`default_particle_config`](@ref)
- `halo_config::PropertyConfig{String}=default_halo_config()`: the blocks of the halos in the subfind output; the
  config holds a copy; see [`default_halo_config`](@ref)
- `subhalo_config::PropertyConfig{String}=default_subhalo_config(kind)`: the blocks of the subhalos in the subfind
  output; the config holds a copy; see [`default_subhalo_config`](@ref)
- `subfind_block_alternatives::Dict{String,Vector{String}}=default_subfind_block_alternatives()`: other names of
  blocks of the halo and subhalo configs; a block that the subfind output does not have is read under the first of its
  other names that the output has. The blocks have to be blocks of the halo or subhalo config or of
  [`default_subfind_block_alternatives`](@ref), and the config keeps the entries whose blocks the configs have.
- `time_units=default_time_units()`: the units of the time of non-cosmological simulations in the headers, as a tuple
  of the conversion factor, `nothing` or a function of the parameters of a snapshot, and a unit of time; see
  [`default_time_units`](@ref)
- `snapshot_manager::AbstractSnapshotManager=SnapshotManager()`: the manager that finds the files of the snapshots,
  see [`SnapshotManager`](@ref)
- `mergertree_manager::AbstractMergerTreeManager=LHaloOrPoorMansTreeManager()`: the manager of the merger trees, see
  [`LHaloOrPoorMansTreeManager`](@ref)
- `auxdir=nothing`: the directory of the files created for the simulation, the first indices of
  [`write_first_indices`](@ref) and the Poor Man's Tree of `PoorMansTrees.jl`. A relative path is
  relative to the current working directory, and the config holds the absolute path. The directory has to exist when
  files are read from it, the first indices when a halo is first looked up and the Poor Man's Tree when it is looked
  for.

The config has these keyword arguments as fields, except for `kind`, and its field `cache` holds the objects read
from the files of the simulation. The objects to change after its creation, e.g., with ConfigManager, are
`config.particle_config`, `config.halo_config`, `config.subhalo_config`, and `config.particle_types`, or
`CosmoReaderBase.get_config(sim).particle_config`.

# Examples
```jldoctest
julia> config = GadgetReaderConfig(; name="Zoom", kind=:zoom);

julia> config.centered, config.particle_types[:bound1]
(true, 2)

julia> GadgetReaderConfig(; name="Disk", kind=:isolated).is_cosmological
false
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
    subfind_block_alternatives::Dict{String,Vector{String}}
    time_units::Tuple{Any,Any}
    snapshot_manager::AbstractSnapshotManager
    mergertree_manager::AbstractMergerTreeManager
    auxdir::Union{Nothing,String}
    cache::GadgetCache

    function GadgetReaderConfig(;
        name,
        kind::Symbol=:cosmological,
        isperiodic::Bool=kind !== :isolated,
        centered::Bool=kind !== :cosmological,
        is_cosmological::Bool=kind !== :isolated,
        format::AbstractGadgetFormat=GadgetFormat2(),
        particle_types::ParticleTypeConfig{Int}=default_particle_types(kind),
        time_units=default_time_units(),
        particle_config::PropertyConfig{String}=default_particle_config(kind; is_cosmological, time_units),
        halo_config::PropertyConfig{String}=default_halo_config(),
        subhalo_config::PropertyConfig{String}=default_subhalo_config(kind),
        subfind_block_alternatives::AbstractDict=_config_blocks(
            default_subfind_block_alternatives(),
            halo_config,
            subhalo_config,
        ),
        snapshot_manager::AbstractSnapshotManager=SnapshotManager(),
        mergertree_manager::AbstractMergerTreeManager=LHaloOrPoorMansTreeManager(),
        auxdir=nothing,
    )
        _check_kind(kind)
        subfind_block_alternatives = _block_alternatives(subfind_block_alternatives)
        name isa AbstractString ||
            throw(ArgumentError("the name of the simulation has to be a string, but is $(repr(name))"))
        haskey(particle_config, :pos) || throw(
            ArgumentError(
                "the particle config has to have the positions :pos, whose units are also the ones of the box",
            ),
        )
        for (type, gadgettype) in particle_types.identifiers
            0 <= gadgettype <= 5 || throw(
                ArgumentError(
                    "the Gadget type of the particle type :$type has to be between 0 and 5, but is $gadgettype",
                ),
            )
            particleindex(particle_types, type) == gadgettype + 1 || throw(
                ArgumentError(
                    "the index of the particle type :$type has to be its Gadget type $gadgettype plus one, but is " *
                    "$(particleindex(particle_types, type))",
                ),
            )
        end
        # the alternatives of the default blocks that the halo and subhalo configs do not have are not used, and
        # other blocks have to be blocks of the configs
        defaultblocks = keys(default_subfind_block_alternatives())
        for block in keys(subfind_block_alternatives)
            block in defaultblocks ||
                hasname(halo_config, block) ||
                hasname(subhalo_config, block) ||
                throw(
                    ArgumentError(
                        "the subfind block alternatives have the block $block, which is not a block of the halo or " *
                        "subhalo config",
                    ),
                )
        end
        subfind_block_alternatives = _config_blocks(subfind_block_alternatives, halo_config, subhalo_config)
        _check_time_units(time_units)
        _check_formation_times(particle_config, is_cosmological, time_units)
        return new(
            name,
            isperiodic,
            centered,
            is_cosmological,
            format,
            copy(particle_types),
            copy(particle_config),
            copy(halo_config),
            copy(subhalo_config),
            subfind_block_alternatives,
            time_units,
            snapshot_manager,
            mergertree_manager,
            _abspath(auxdir, "auxdir"),
            GadgetCache(),
        )
    end
end

# The path as a `String`, which any path that converts to a `String` gives, or `nothing`.
function _pathstring(path, what)
    isnothing(path) && return nothing
    str = try
        convert(String, path)::String
    catch e
        e isa MethodError || rethrow()
        throw(ArgumentError("$what has to be a path, such as a string, but is $(repr(path))"))
    end
    isempty(str) && throw(ArgumentError("$what cannot be an empty path"))
    return str
end

# The formation times, the block `AGE`, are scale factors without units in cosmological simulations and times in
# non-cosmological ones.
function _check_formation_times(particle_config::PropertyConfig, is_cosmological, time_units)
    hasname(particle_config, "AGE") || return nothing
    unit = particle_config.units[propertyidentifier(particle_config, "AGE")][2]
    if is_cosmological
        isnothing(unit) || throw(
            ArgumentError(
                "the formation times, the block AGE, of a cosmological simulation are scale factors without units, " *
                "but have the unit $unit",
            ),
        )
    else
        unit isa Unitful.Units && dimension(unit) == dimension(u"s") || throw(
            ArgumentError(
                "the formation times, the block AGE, of a non-cosmological simulation are times, but have the unit " *
                "$(repr(unit)); see default_particle_config(:isolated)",
            ),
        )
        unit == time_units[2] || throw(
            ArgumentError(
                "the unit of the formation times, the block AGE, of a non-cosmological simulation has to be the " *
                "unit of the time units, $(repr(time_units[2])), but is $(repr(unit))",
            ),
        )
    end
    return nothing
end

# The normalized absolute path of the path, without a trailing slash, which is relative to the current working
# directory unless it is absolute, or `nothing`.
function _abspath(path, what)
    path = _pathstring(path, what)
    isnothing(path) && return nothing
    return dirname(joinpath(normpath(abspath(path)), ""))
end

# The time units are a tuple of a conversion factor, which is `nothing` or a function of the parameters of a snapshot,
# and a unit of time.
function _check_time_units(time_units)
    time_units isa Tuple{Any,Any} || throw(
        ArgumentError(
            "the time units have to be a tuple of the conversion factor and the unit, but are $(repr(time_units))",
        ),
    )
    factor, unit = time_units
    isnothing(factor) ||
        applicable(factor, CosmoReaderBase.SnapParams(1.0, 0.0)) ||
        throw(
            ArgumentError(
                "the conversion factor of the time units has to be nothing or a function of the parameters of a " *
                "snapshot, but is $(repr(factor))",
            ),
        )
    unit isa Unitful.Units && dimension(unit) == dimension(u"s") ||
        throw(ArgumentError("the unit of the time units has to be a unit of time, but is $(repr(unit))"))
    return nothing
end

# A copy of the subfind block alternatives with `String`s, which map names of blocks to vectors of names.
function _block_alternatives(alternatives::AbstractDict)
    copied = Dict{String,Vector{String}}()
    for (block, names) in alternatives
        block isa AbstractString && names isa AbstractVector && all(name -> name isa AbstractString, names) ||
            throw(
                ArgumentError(
                    "the subfind block alternatives have to map names of blocks to vectors of names, but map " *
                    "$(repr(block)) to $(repr(names))",
                ),
            )
        copied[String(block)] = String[name for name in names]
    end
    return copied
end

# The alternatives of the blocks that the halo or subhalo config has.
_config_blocks(alternatives, halo_config, subhalo_config) =
    filter(((block, _),) -> hasname(halo_config, block) || hasname(subhalo_config, block), alternatives)

CosmoReaderBase.particle_types(config::GadgetReaderConfig) =
    sort!(collect(keys(config.particle_types.identifiers)); by=t -> config.particle_types[t])
CosmoReaderBase.particle_properties(config::GadgetReaderConfig) =
    ConfigManager.properties(config.particle_config)
CosmoReaderBase.halo_properties(config::GadgetReaderConfig) = ConfigManager.properties(config.halo_config)
CosmoReaderBase.subhalo_properties(config::GadgetReaderConfig) =
    ConfigManager.properties(config.subhalo_config)

# The compact form, e.g., in collections and error messages, leaves out the property configs and the cache.
Base.show(io::IO, config::GadgetReaderConfig) = print(io, "Config for ", config.name)

function Base.show(io::IO, mime::MIME"text/plain", config::GadgetReaderConfig)
    printstyled(io, "Config"; bold=true)
    print(io, " for ", config.name)
end
