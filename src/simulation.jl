"""
    abstract type AbstractMergerTreeManager end

Abstract type of the managers that find and read the merger trees of a [`GadgetSimulation`](@ref).

Subtypes implement the methods
- [`has_tree(sim::GadgetSimulation, manager)`](@ref CosmoReaderBase.has_tree(::GadgetSimulation, ::AbstractMergerTreeManager))
- [`get_tree(sim::GadgetSimulation, manager)`](@ref CosmoReaderBase.get_tree(::GadgetSimulation, ::AbstractMergerTreeManager))

The manager of a simulation is the field `mergertree_manager` of its [`GadgetReaderConfig`](@ref).

# Examples
```jldoctest
julia> GadgetReader.PoorMansTreeManager() isa GadgetReader.AbstractMergerTreeManager
true
```
"""
abstract type AbstractMergerTreeManager end


"""
    abstract type AbstractGadgetFormat end

Abstract type of the formats of the output of Gadget, [`GadgetFormat1`](@ref) and [`GadgetFormat2`](@ref).

# Examples
```jldoctest
julia> GadgetFormat2() isa GadgetReader.AbstractGadgetFormat
true
```
"""
abstract type AbstractGadgetFormat end

"""
    @kwdef mutable struct GadgetFormat1 <: AbstractGadgetFormat
        infolines::Union{Nothing,Vector{InfoLine}}=nothing
        is_inifile::Bool=false
        has_chem::Bool=false
        has_bh::Bool=false
    end

Gadget format 1, whose files have no info block that lists their blocks.

`infolines` are the info lines of the blocks in the files. For `infolines=nothing`, the default info lines of format 1
are determined from the other fields:

- `is_inifile`: whether the files are initial conditions
- `has_chem`: whether the simulation was run with chemistry (blocks `NE` and `NH`)
- `has_bh`: whether the simulation was run with black holes (blocks `BHMA` and `BHMD`)

See [GadgetIO.jl](https://ludwigboess.github.io/GadgetIO.jl/stable/read_snapshots/#Read-Snapshot-Data) for more
details.

# Examples
```jldoctest
julia> config = GadgetReaderConfig(; name="Box", format=GadgetFormat1(; has_bh=true));

julia> config.format.has_bh
true
```
"""
@kwdef mutable struct GadgetFormat1 <: AbstractGadgetFormat
    infolines::Union{Nothing,Vector{InfoLine}}=nothing
    is_inifile::Bool=false
    has_chem::Bool=false
    has_bh::Bool=false
end

"""
    struct GadgetFormat2 <: AbstractGadgetFormat end

Gadget format 2, whose files have an info block that lists their blocks. See
[GadgetIO.jl](https://ludwigboess.github.io/GadgetIO.jl/stable/read_snapshots/#Read-Snapshot-Data) for more
details.

# Examples
```jldoctest
julia> config = GadgetReaderConfig(; name="Box", format=GadgetFormat2());

julia> config.format
GadgetFormat2()
```
"""
struct GadgetFormat2 <: AbstractGadgetFormat end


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

"""
    GadgetSimulation(config::GadgetReaderConfig, dir)
    GadgetSimulation(dir; name=basename(normpath(dir)), kwargs...)

A Gadget simulation in the directory `dir`, a `CosmoReaderBase.CosmoSimulation`. The second method creates the
config with the keyword arguments of [`GadgetReaderConfig`](@ref).

# Examples
```jldoctest
julia> sim = GadgetSimulation(MOCK.dir; name="Mock", centered=true)
Simulation: Mock

julia> first(boxcorners(sim))
3-element Vector{Float64}:
 -714.2857142857143
 -714.2857142857143
 -714.2857142857143
```
"""
const GadgetSimulation{T} = CosmoSimulation{GadgetReaderConfig,T}
GadgetSimulation(config::GadgetReaderConfig, dir::T) where {T} =
    CosmoSimulation{GadgetReaderConfig,T}(config, dir)
GadgetSimulation(dir; name=basename(normpath(dir)), kwargs...) =
    GadgetSimulation(GadgetReaderConfig(; name, kwargs...), dir)

"""
    CosmoReaderBase.has_tree(sim::GadgetSimulation, manager::AbstractMergerTreeManager)

Returns whether the manager finds a merger tree of the simulation. `has_tree(sim)` uses the manager of the config of
the simulation.

# Examples
```jldoctest
julia> has_tree(sim, GadgetReader.PoorMansTreeManager())
false
```
"""
CosmoReaderBase.has_tree(::GadgetSimulation, ::AbstractMergerTreeManager)

"""
    CosmoReaderBase.get_tree(sim::GadgetSimulation, manager::AbstractMergerTreeManager)

Returns the merger tree of the simulation that the manager finds. `get_tree(sim)` uses the manager of the config of
the simulation. The tree is read once and then taken from the cache of the simulation.

# Examples
```jldoctest
julia> manager = GadgetReader.LHaloTreeManager(GadgetReader.default_tree_config());

julia> get_tree(sim, manager) isa GadgetReader.GadgetMergerTree
true
```
"""
CosmoReaderBase.get_tree(::GadgetSimulation, ::AbstractMergerTreeManager)

CosmoReaderBase.has_tree(sim::GadgetSimulation; kwargs...) =
    has_tree(sim, CosmoReaderBase.get_config(sim).mergertree_manager; kwargs...)

CosmoReaderBase.get_tree(sim::GadgetSimulation; kwargs...) =
    get_tree(sim, CosmoReaderBase.get_config(sim).mergertree_manager; kwargs...)

# The header of the first snapshot, which holds the parameters of the simulation.
_first_header(sim::GadgetSimulation) =
    _cached!(() -> read_header(get_first_snapshot(sim)), _cache(sim).firstheader, nothing)

function Cosmology.cosmology(sim::GadgetSimulation)
    h = _first_header(sim)
    omega_k = 1 - h.omega_l - h.omega_0
    omega_k = isapprox(omega_k, 0; atol=1e-15) ? 0 : omega_k # don't let floating point errors create a non-zero value for Ω_k
    return cosmology(; h=h.h0, OmegaM=h.omega_0, OmegaK=omega_k, Tcmb=0)
end

CosmoReaderBase.isperiodic(sim::GadgetSimulation) = CosmoReaderBase.get_config(sim).isperiodic
CosmoReaderBase.is_cosmological(sim::GadgetSimulation) = CosmoReaderBase.get_config(sim).is_cosmological

function CosmoReaderBase.boxcorners(sim::GadgetSimulation; units::Symbol=:comoving, unitful::Bool=false)
    lengths = boxlengths(sim; units, unitful)

    config = CosmoReaderBase.get_config(sim)
    if config.centered
        return -1 // 2 .* lengths, 1 // 2 .* lengths
    else
        return zeros(eltype(lengths), length(lengths)), lengths
    end
end

function CosmoReaderBase.boxlengths(sim::GadgetSimulation; units::Symbol=:comoving, unitful::Bool=false)
    units in (:sim, :comoving) || throw(
        ArgumentError(
            "the box lengths of a simulation are given in units=:sim or units=:comoving, not units=:$units; use " *
            "boxlengths(snapshot) for physical units",
        ),
    )

    config = CosmoReaderBase.get_config(sim)
    h = _first_header(sim)
    h0 = config.is_cosmological ? h.h0 : 1
    params = CosmoReaderBase.SnapParams(h0, 0)

    boxsize = CosmoReaderBase.convert_sim_to(
        h.boxsize,
        :pos,
        config.particle_config.units,
        params;
        units,
        unitful,
        propexp=config.particle_config.dist_exponents,
    )
    return fill(boxsize, 3)
end

CosmoReaderBase.get_name(sim::GadgetSimulation) = CosmoReaderBase.get_config(sim).name

function Base.show(io::IO, mime::MIME"text/plain", sim::GadgetSimulation)
    printstyled(io, "Simulation: "; bold=true)
    print(io, CosmoReaderBase.get_name(sim))
end

function Base.show(io::IO, mime::MIME"text/plain", config::GadgetReaderConfig)
    printstyled(io, "Config"; bold=true)
    print(io, " for ", config.name)
end

# The cache of the simulation. The cache belongs to the directory of the first simulation that uses it, so that the
# cached objects of a directory are not returned for another one.
@inline function _cache(sim::GadgetSimulation)
    cache = CosmoReaderBase.get_config(sim).cache
    dir = @atomic :acquire cache.dir
    isnothing(dir) && (dir = _bind_cache!(cache, sim))
    dir == sim.dir || _throw_cache_dir(dir, sim)
    return cache
end

@noinline function _bind_cache!(cache::GadgetCache, sim::GadgetSimulation)
    old, _ = @atomicreplace :acquire_release :acquire cache.dir nothing => String(sim.dir)
    return something(old, String(sim.dir))
end

@noinline _throw_cache_dir(dir, sim) = throw(
    ArgumentError(
        "the config of the simulation in $(sim.dir) is used by the simulation in $dir, whose objects it caches; " *
        "create the simulation with copy(config), which has an empty cache",
    ),
)

clear_cache!(sim::GadgetSimulation) = (clear_cache!(CosmoReaderBase.get_config(sim).cache); sim)
