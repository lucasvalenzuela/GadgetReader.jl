"""
    GadgetSimulation(config::GadgetReaderConfig, dir)
    GadgetSimulation(dir; name=basename(normpath(string(dir))), kwargs...)

A Gadget simulation in the directory `dir`, a [`CosmoSimulation`](@extref CosmoReaderBase.CosmoSimulation). The
second method creates the config with the keyword arguments of [`GadgetReaderConfig`](@ref).

The simulation holds the directory as a `String`, so `dir` can be any path that converts to a `String`, such as the
paths of FilePathsBase.

# Keyword arguments
- `name=basename(normpath(string(dir)))`: the name of the simulation, by default the name of the directory
- the other keyword arguments of [`GadgetReaderConfig`](@ref)

# Examples
```jldoctest
julia> centeredsim = GadgetSimulation(CosmoReaderBase.get_dir(sim); name="Centered", centered=true)
Simulation: Centered

julia> first(boxcorners(centeredsim))
3-element Vector{Float64}:
 -714.2857142857143
 -714.2857142857143
 -714.2857142857143
```
"""
const GadgetSimulation = CosmoSimulation{GadgetReaderConfig,String}
GadgetSimulation(dir; name=basename(normpath(string(dir))), kwargs...) =
    GadgetSimulation(GadgetReaderConfig(; name, kwargs...), dir)


# The header of the first snapshot, which holds the parameters of the simulation.
_first_header(sim::GadgetSimulation) =
    _cached!(() -> read_header(get_first_snapshot(sim)), _cache(sim).firstheader, nothing)

"""
    Cosmology.cosmology(sim::GadgetSimulation)

Returns the cosmology of the cosmological simulation from the parameters h, Ω_m, and Ω_Λ in the header of its first
snapshot. The cosmology has no radiation (`Tcmb=0`), like the expansion of OpenGadget3 unless it is compiled with
`INCLUDE_RADIATION`.

# Examples
```jldoctest
julia> cosmology(sim).h
0.7
```
"""
function Cosmology.cosmology(sim::GadgetSimulation)
    is_cosmological(sim) || throw(ArgumentError("the simulation is not cosmological, so it has no cosmology"))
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
    old, _ = @atomicreplace :acquire_release :acquire cache.dir nothing => sim.dir
    return something(old, sim.dir)
end

@noinline _throw_cache_dir(dir, sim) = throw(
    ArgumentError(
        "the config of the simulation in $(sim.dir) belongs to the simulation in $dir; create a new config for " *
        "this simulation, e.g. with GadgetReaderConfig(config)",
    ),
)

# The directory `auxdir` of the config of the simulation, relative to the directory of the simulation, or `nothing`.
function _auxdir(sim::GadgetSimulation)
    dir = CosmoReaderBase.get_config(sim).auxdir
    return isnothing(dir) ? nothing : joinpath(sim.dir, dir)
end

"""
    GadgetReader.clear_cache!(sim::GadgetSimulation)

Removes the objects of the simulation that are kept in memory once they are read from the files, such as headers and
merger trees, so that they are read again when they are next needed. Returns the simulation.

# Examples
```jldoctest
julia> get_tree(sim) === get_tree(sim)
true

julia> tree = get_tree(sim); GadgetReader.clear_cache!(sim); get_tree(sim) === tree
false
```
"""
clear_cache!(sim::GadgetSimulation) = (_clear!(CosmoReaderBase.get_config(sim).cache); sim)
