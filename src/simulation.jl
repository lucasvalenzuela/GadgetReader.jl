"""
    struct GadgetSnapshotManager{F1,F2,F3,F4,F5,F6,F7}
        get_snapshot::F1
        get_nearest_snapshot::F2
        get_first_snapshot::F3
        get_last_snapshot::F4
        snapshots::F5
        prev_snapshot::F6
        next_snapshot::F7
    end

Implementation of the snapshot methods defined by
[`CosmoReaderBase`](https://lucasvalenzuela.github.io/CosmoReaderBase.jl/stable/simulation/).
"""
struct GadgetSnapshotManager{F1,F2,F3,F4,F5,F6,F7}
    get_snapshot::F1
    get_nearest_snapshot::F2
    get_first_snapshot::F3
    get_last_snapshot::F4
    snapshots::F5
    prev_snapshot::F6
    next_snapshot::F7
end

# Lock for the caches of the functions memoized with `@memoize`, which are not thread-safe themselves. The memoized
# functions are called through methods that hold the lock.
const MEMOIZE_LOCK = ReentrantLock()

"""
    abstract type AbstractMergerTreeManager end

Abstract type representing a merger tree manager for GadgetReader.

Subtypes have to implement the following methods:
- [`has_tree(::GadgetSimulation, ::AbstractMergerTreeManager)`](@ref)
- [`get_tree(::GadgetSimulation, ::AbstractMergerTreeManager)`](@ref)

This is not exported
"""
abstract type AbstractMergerTreeManager end


"""
    abstract type AbstractGadgetFormat end

Abstract type representing a Gadget output format.
"""
abstract type AbstractGadgetFormat end

"""
    @kwdef mutable struct GadgetFormat1 <: AbstractGadgetFormat
        infolines::Union{Nothing,Vector{InfoLine}}=nothing
        is_inifile::Bool=false
        has_chem::Bool=false
        has_bh::Bool=false
    end

Struct representing Gadget format 1.

The respective info lines are saved here. If `infolines=nothing`, the default format 1 info lines are determined
based on the following properties:

- `is_inifile=false`: whether the files are initial condition files or not
- `has_chem=false`: whether the simulation was run with chemistry (blocks `NE` and `NH`)
- `has_bh=false`: whether the simulation was run with black holes (blocks `BHMA` and `BHMD`)

See [GadgetIO.jl](https://ludwigboess.github.io/GadgetIO.jl/stable/read_snapshots/#Read-Snapshot-Data) for more
details.
"""
@kwdef mutable struct GadgetFormat1 <: AbstractGadgetFormat
    infolines::Union{Nothing,Vector{InfoLine}}=nothing
    is_inifile::Bool=false
    has_chem::Bool=false
    has_bh::Bool=false
end

"""
    struct GadgetFormat2 <: AbstractGadgetFormat end

Struct representing Gadget format 2. See
[GadgetIO.jl](https://ludwigboess.github.io/GadgetIO.jl/stable/read_snapshots/#Read-Snapshot-Data) for more
details.
"""
struct GadgetFormat2 <: AbstractGadgetFormat end


# The 0-based IDs of the first halo and subhalo in each subfind file of a snapshot. Unless they are taken from the
# matrices created by `create_halo_subhalo_start_indices`, they are read from the headers of the files in the order of
# the files and only as far as they are needed. The first IDs of the files `0:nknown-1` are known. `halos` and
# `subhalos` have one entry per file and are set before `nknown` becomes positive, and their entries are not changed
# once they are known, so that known entries are read without a lock. `lock` is held to read more headers.
mutable struct StartIndices
    halos::Vector{Int}
    subhalos::Vector{Int}
    @atomic nknown::Int
    const lock::ReentrantLock
end

StartIndices() = StartIndices(Int[], Int[], 0, ReentrantLock())
StartIndices(halos::Vector{Int}, subhalos::Vector{Int}) =
    StartIndices(halos, subhalos, length(halos), ReentrantLock())

"""
    mutable struct GadgetCache
        dir::Union{Nothing,String}
        halo_start_indices::Union{Nothing,Matrix{Int32}}
        subhalo_start_indices::Union{Nothing,Matrix{Int32}}
        @atomic snapshots::Dict{Int,Any}
        @atomic subfindheaders::Dict{Int,SubfindHeader}
        @atomic subfindinfos::Dict{Int,Vector{InfoLine}}
        @atomic startindices::Dict{Int,StartIndices}
        @atomic snapparams::Dict{Int,CosmoReaderBase.SnapParams{Float64,Float64}}
        const lock::ReentrantLock
        @atomic trees::IdDict{Any,Any}
        const treelock::ReentrantLock
    end

Struct that holds the cached objects of a simulation and where they can be read from.

The cache can be cleared using [`clear_cache!`](@ref).

# Fields
- `dir::Union{Nothing,String}`: the directory where cached objects can be read from or written to
- `halo_start_indices::Union{Nothing,Matrix{Int32}}`: halo index matrix created by
  [`create_halo_subhalo_start_indices`](@ref)
- `subhalo_start_indices::Union{Nothing,Matrix{Int32}}`: subhalo index matrix created by
  [`create_halo_subhalo_start_indices`](@ref)
  (both are loaded from `dir` when they are first needed; that `dir` has no such file is also stored, so a file
  created later is loaded after [`clear_cache!`](@ref))
- `snapshots`: the snapshot of each snapshot ID, as returned by the snapshot manager
- `subfindheaders`: the header of the subfind output of each snapshot ID
- `subfindinfos`: the info block of the subfind output of each snapshot ID, which lists its blocks
- `startindices`: the first IDs of the halos and subhalos in each subfind file of each snapshot ID, which are read
  from the headers of the subfind files as far as they are needed
- `snapparams`: the parameters for the unit conversion (little h and redshift) of each snapshot ID
- `lock`: lock for filling `snapshots`, `subfindheaders`, `subfindinfos`, `startindices`, `snapparams`, and the index
  matrices, which can be filled by several threads
- `trees`: the merger trees read by the merger tree managers, by manager or by manager and tree type, so that a tree
  is read once and its nodes compare equal
- `treelock`: lock for adding to `trees`, which is held while a tree is read

The entries of `snapshots`, `subfindheaders`, `subfindinfos`, `startindices`, and `snapparams` are added when they are
first needed.

Construct it with `GadgetCache(dir=nothing)`.

This is not exported.
"""
mutable struct GadgetCache
    dir::Union{Nothing,String}
    halo_start_indices::Union{Nothing,Matrix{Int32}}
    subhalo_start_indices::Union{Nothing,Matrix{Int32}}
    @atomic snapshots::Dict{Int,Any}
    @atomic subfindheaders::Dict{Int,SubfindHeader}
    @atomic subfindinfos::Dict{Int,Vector{InfoLine}}
    @atomic startindices::Dict{Int,StartIndices}
    @atomic snapparams::Dict{Int,CosmoReaderBase.SnapParams{Float64,Float64}}
    const lock::ReentrantLock
    @atomic trees::IdDict{Any,Any}
    const treelock::ReentrantLock
end

GadgetCache(dir=nothing) = GadgetCache(
    dir,
    nothing,
    nothing,
    Dict{Int,Any}(),
    Dict{Int,SubfindHeader}(),
    Dict{Int,Vector{InfoLine}}(),
    Dict{Int,StartIndices}(),
    Dict{Int,CosmoReaderBase.SnapParams{Float64,Float64}}(),
    ReentrantLock(),
    IdDict{Any,Any}(),
    ReentrantLock(),
)

# The value of `key` in the dictionary in the atomic field `field` of the cache, which `read()` returns if it is not
# cached yet. The dictionaries are not changed once they are stored in the cache: a new value is added to a copy,
# which then replaces the dictionary. A cached value is therefore looked up without a lock, and `lock` is held only
# to add a value, which is read once.
@inline function _cached!(read, cache::GadgetCache, field::Val{F}, key, lock=cache.lock) where {F}
    val = get(getfield(cache, F, :acquire), key, nothing)
    isnothing(val) || return val
    return _add_cached!(read, cache, field, key, lock)
end

@noinline function _add_cached!(read, cache::GadgetCache, ::Val{F}, key, lock) where {F}
    return @lock lock begin
        val = get(getfield(cache, F, :acquire)::AbstractDict, key, nothing)
        if isnothing(val)
            val = read()
            # `read` can add values to the same dictionary, e.g., a merger tree read through another manager
            newdict = copy(getfield(cache, F, :acquire)::AbstractDict)
            newdict[key] = val
            setfield!(cache, F, newdict, :release)
        end
        val
    end
end

"""
    GadgetReaderConfig <: AbstractCosmoReaderConfig

Config for Gadget simulations.

# Fields
- `name::String`: name of the simulation
- `isperiodic::Bool`: whether the simulation box is periodic or not
- `iszoom::Bool`: whether the simulation is a zoom simulation or not; affects the Peano-Hilbert key search because
  the coordinate system is shifted such that the zoomed region is at the origin of the coordinate system
- `is_cosmological::Bool`: whether the simulation box is cosmological or not, that is whether redshift evolves
- `format::AbstractGadgetFormat`: Gadget format that the snapshots are saved in, `GadgetFormat1` or `GadgetFormat2`
- `particle_types::ParticleTypeConfig{Int}`: configuration for the particle types in the snapshot output
- `particle_config::PropertyConfig{String}`: configuration for the particle data in the snapshot output
- `halo_config::PropertyConfig{String}`: configuration for the halo data in the subfind output
- `subhalo_config::PropertyConfig{String}`: configuration for the subhalo data in the subfind output
- `snapshot_manager::GadgetSnapshotManager`: manager for the directory structure of snapshots
- `mergertree_manager::AbstractMergerTreeManager`: manager for the merger tree
- `cache::GadgetCache`: cache for the simulation
"""
struct GadgetReaderConfig <: AbstractCosmoReaderConfig
    name::String
    isperiodic::Bool
    iszoom::Bool
    is_cosmological::Bool
    format::AbstractGadgetFormat
    particle_types::ParticleTypeConfig{Int}
    particle_config::PropertyConfig{String}
    halo_config::PropertyConfig{String}
    subhalo_config::PropertyConfig{String}
    snapshot_manager::GadgetSnapshotManager
    mergertree_manager::AbstractMergerTreeManager
    cache::GadgetCache
end

CosmoReaderBase.particle_types(config::GadgetReaderConfig) =
    sort!(collect(keys(config.particle_types.identifiers)); by=t -> particleindex(config.particle_types, t))
CosmoReaderBase.particle_properties(config::GadgetReaderConfig) =
    ConfigManager.properties(config.particle_config)
CosmoReaderBase.halo_properties(config::GadgetReaderConfig) = ConfigManager.properties(config.halo_config)
CosmoReaderBase.subhalo_properties(config::GadgetReaderConfig) =
    ConfigManager.properties(config.subhalo_config)

"""
    GadgetSimulation{T}

Struct representing a Gadget simulation.
"""
const GadgetSimulation{T} = CosmoSimulation{GadgetReaderConfig,T}
GadgetSimulation(config, dir::T) where {T} = CosmoSimulation{GadgetReaderConfig,T}(config, dir)

"""
    CosmoReaderBase.has_tree(sim::GadgetSimulation, manager::AbstractMergerTreeManager)

Returns whether the tree manager is able to find a tree for the simulation.

This method generally does not need to be called by the user, instead use `has_tree(sim)`.
"""
CosmoReaderBase.has_tree(::GadgetSimulation, ::AbstractMergerTreeManager)

"""
    CosmoReaderBase.get_tree(sim::GadgetSimulation, manager::AbstractMergerTreeManager)

Returns the tree of the simulation using the given tree manager.

This method generally does not need to be called by the user, instead use `get_tree(sim)`.
"""
CosmoReaderBase.get_tree(::GadgetSimulation, ::AbstractMergerTreeManager)

CosmoReaderBase.has_tree(sim::GadgetSimulation; kwargs...) =
    has_tree(sim, CosmoReaderBase.get_config(sim).mergertree_manager; kwargs...)

CosmoReaderBase.get_tree(sim::GadgetSimulation; kwargs...) =
    get_tree(sim, CosmoReaderBase.get_config(sim).mergertree_manager; kwargs...)

function CosmoReaderBase.get_snapshot(sim::GadgetSimulation, snapid)
    CosmoReaderBase.get_config(sim).snapshot_manager.get_snapshot(sim, snapid)
end

# The snapshots of integer IDs are cached, since merger tree nodes construct the snapshot from its ID. The snapshot
# manager is called with the ID as an `Int`, so that the snapshot is of the concrete type `GadgetSnapshot{P,Int}`.
function CosmoReaderBase.get_snapshot(sim::GadgetSimulation{P}, snapid::Integer) where {P}
    config = CosmoReaderBase.get_config(sim)
    id = Int(snapid)
    return _cached!(
        () -> config.snapshot_manager.get_snapshot(sim, id),
        config.cache,
        Val(:snapshots),
        id,
    )::GadgetSnapshot{P,Int}
end

function CosmoReaderBase.get_nearest_snapshot(sim::GadgetSimulation, z::Real; kwargs...)
    CosmoReaderBase.get_config(sim).snapshot_manager.get_nearest_snapshot(sim, z; kwargs...)
end

function CosmoReaderBase.get_first_snapshot(sim::GadgetSimulation{P}; kwargs...) where {P}
    CosmoReaderBase.get_config(sim).snapshot_manager.get_first_snapshot(sim; kwargs...)::GadgetSnapshot{P,Int}
end

function CosmoReaderBase.get_last_snapshot(sim::GadgetSimulation{P}; kwargs...) where {P}
    CosmoReaderBase.get_config(sim).snapshot_manager.get_last_snapshot(sim; kwargs...)::GadgetSnapshot{P,Int}
end

function CosmoReaderBase.snapshots(sim::GadgetSimulation; kwargs...)
    CosmoReaderBase.get_config(sim).snapshot_manager.snapshots(sim; kwargs...)
end

Cosmology.cosmology(sim::GadgetSimulation) = @lock MEMOIZE_LOCK _memoized_cosmology(sim)

@memoize function _memoized_cosmology(sim::GadgetSimulation)
    snapshot = get_first_snapshot(sim)
    h = read_header(snapshot)
    omega_k = 1 - h.omega_l - h.omega_0
    omega_k = isapprox(omega_k, 0; atol=1e-15) ? 0 : omega_k # don't let floating point errors create a non-zero value for Ω_k
    return cosmology(; h=h.h0, OmegaM=h.omega_0, OmegaK=omega_k, Tcmb=0)
end

CosmoReaderBase.isperiodic(sim::GadgetSimulation) = CosmoReaderBase.get_config(sim).isperiodic
CosmoReaderBase.is_cosmological(sim::GadgetSimulation) = CosmoReaderBase.get_config(sim).is_cosmological

function CosmoReaderBase.boxcorners(sim::GadgetSimulation; units::Symbol=:comoving, unitful::Bool=false)
    lengths = boxlengths(sim; units, unitful)

    config = CosmoReaderBase.get_config(sim)
    if config.iszoom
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
    snapshot = get_first_snapshot(sim)
    h = read_header(snapshot)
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

"""
    clear_cache!(cache::GadgetCache)
    clear_cache!(cache::GadgetSimulation)

Clears the cached objects from the cache, including the merger trees.

This is not exported.
"""
function clear_cache!(cache::GadgetCache)
    @lock cache.lock begin
        cache.halo_start_indices = nothing
        cache.subhalo_start_indices = nothing
        @atomic cache.snapshots = empty(cache.snapshots)
        @atomic cache.subfindheaders = empty(cache.subfindheaders)
        @atomic cache.subfindinfos = empty(cache.subfindinfos)
        @atomic cache.startindices = empty(cache.startindices)
        @atomic cache.snapparams = empty(cache.snapparams)
    end
    @lock cache.treelock @atomic cache.trees = empty(cache.trees)
    return cache
end

clear_cache!(sim::GadgetSimulation) = (clear_cache!(CosmoReaderBase.get_config(sim).cache); sim)
