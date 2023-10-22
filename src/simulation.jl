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
[`CosmoReaderBase`](https://juliacosmosims.gitlab.io/CosmoReaderBase.jl/dev/simulation/).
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

"""
    struct MergerTreeManager{F1,F2}
        has_tree::F1
        get_tree::F2
        tree_props::Dict{Symbol,Symbol}
        tree_units::Dict{Symbol,<:Tuple}
    end

Struct that provides merger tree methods and the properties saved for the halo nodes and their units.

# Fields
- `tree_config::PropertyConfig{Symbol}`: configuration for the subhalo data in the tree output

This is not exported.
"""
struct MergerTreeManager{F1,F2}
    has_tree::F1
    get_tree::F2
    tree_config::PropertyConfig{Symbol}
end

"""
    GadgetReaderConfig <: AbstractCosmoReaderConfig

Config for Gadget simulations in format 2.

# Fields
- `name::String`: name of the simulation
- `isperiodic::Bool`: whether the simulation box is periodic or not
- `iszoom::Bool`: whether the simulation is a zoom simulation or not; affects the Peano-Hilbert key search because
  the coordinate system is shifted such that the zoomed region is at the origin of the coordinate system
- `particle_types::ParticleTypeConfig{Int}`: configuration for the particle types in the snapshot output
- `particle_config::PropertyConfig{String}`: configuration for the particle data in the snapshot output
- `halo_config::PropertyConfig{String}`: configuration for the halo data in the subfind output
- `subhalo_config::PropertyConfig{String}`: configuration for the subhalo data in the subfind output
- `snapshot_manager::GadgetSnapshotManager`: manager for the directory structure of snapshots
- `mergertree_manager::MergerTreeManager`: manager for the merger tree
"""
struct GadgetReaderConfig <: AbstractCosmoReaderConfig
    name::String
    isperiodic::Bool
    iszoom::Bool
    particle_types::ParticleTypeConfig{Int}
    particle_config::PropertyConfig{String}
    halo_config::PropertyConfig{String}
    subhalo_config::PropertyConfig{String}
    snapshot_manager::GadgetSnapshotManager
    mergertree_manager::MergerTreeManager
end

"""
    GadgetSimulation{T}

Struct representing a Gadget simulation saved in format 2.
"""
const GadgetSimulation{T} = CosmoSimulation{GadgetReaderConfig,T}
GadgetSimulation(config, dir::T) where {T} = CosmoSimulation{GadgetReaderConfig,T}(config, dir)

function CosmoReaderBase.has_tree(sim::GadgetSimulation)
    CosmoReaderBase.get_config(sim).mergertree_manager.has_tree(sim)
end

function CosmoReaderBase.get_tree(sim::GadgetSimulation)
    CosmoReaderBase.get_config(sim).mergertree_manager.get_tree(sim)
end

function CosmoReaderBase.get_snapshot(sim::GadgetSimulation, snapid)
    CosmoReaderBase.get_config(sim).snapshot_manager.get_snapshot(sim, snapid)
end

function CosmoReaderBase.get_nearest_snapshot(sim::GadgetSimulation, z::Real; kwargs...)
    CosmoReaderBase.get_config(sim).snapshot_manager.get_nearest_snapshot(sim, z; kwargs...)
end

function CosmoReaderBase.get_first_snapshot(sim::GadgetSimulation; kwargs...)
    CosmoReaderBase.get_config(sim).snapshot_manager.get_first_snapshot(sim; kwargs...)
end

function CosmoReaderBase.get_last_snapshot(sim::GadgetSimulation; kwargs...)
    CosmoReaderBase.get_config(sim).snapshot_manager.get_last_snapshot(sim; kwargs...)
end

function CosmoReaderBase.snapshots(sim::GadgetSimulation; kwargs...)
    CosmoReaderBase.get_config(sim).snapshot_manager.snapshots(sim; kwargs...)
end

@memoize function Cosmology.cosmology(sim::GadgetSimulation)
    snapshot = get_first_snapshot(sim)
    h = read_header(snapshot)
    omega_k = 1 - h.omega_l - h.omega_0
    omega_k = isapprox(omega_k, 0; atol=1e-15) ? 0 : omega_k # don't let floating point errors create a non-zero value for Ω_k
    return cosmology(; h=h.h0, OmegaM=h.omega_0, OmegaK=omega_k, Tcmb=0)
end

CosmoReaderBase.isperiodic(sim::GadgetSimulation) = CosmoReaderBase.get_config(sim).isperiodic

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
    @assert units !== :physical

    config = CosmoReaderBase.get_config(sim)
    snapshot = get_first_snapshot(sim)
    h = read_header(snapshot)
    params = CosmoReaderBase.SnapParams(h.h0, 0)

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
