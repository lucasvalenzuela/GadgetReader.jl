"""
    GadgetSimulation(config::GadgetReaderConfig, dir)
    GadgetSimulation(dir; kwargs...)

A Gadget simulation, a [`CosmoSimulation`](@extref CosmoReaderBase.CosmoSimulation), in the directory `dir`, which
has to exist. The second method creates the config with the keyword arguments of [`GadgetReaderConfig`](@ref).

If the particle config has no row names for the block `Zs` and the directory has a file `metals.dat`, the first
simulation with a config sets the names of the elements in it as the row names of `Zs`, see
[Reading particles](@ref).

The simulation holds the directory as an absolute path without symbolic links, a `String`, so `dir` can be any path
that converts to a `String`, such as the paths of FilePathsBase. A relative path is relative to the current working
directory.

# Keyword arguments
- `name`: the name of the simulation, by default the name of the directory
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

# The simulation holds the directory as a normalized absolute path without symbolic links, so that a config is bound to
# its directory however the directory is given. The default constructor of `CosmoSimulation` creates the simulation.
function GadgetSimulation(config::GadgetReaderConfig, dir)
    path = _simdir(dir)
    isdir(path) || throw(ArgumentError("the directory of the simulation, $path, does not exist"))
    # symbolic links are resolved, so that a directory reached through a link is the same simulation
    dir = realpath(path)
    _check_parent_dirs(config, dir)
    sim = invoke(GadgetSimulation, Tuple{Any,Any}, config, dir)
    # the config belongs to the directory of its first simulation, which is checked when the simulation is created
    _cache(sim)
    return sim
end

# A config that is created from another config has its `auxdir` and the directories of its merger tree managers. They
# cannot be inside the directory of a simulation of the configs that it was created from if its simulation is in another
# directory, since the simulation would read the files of the other one.
function _check_parent_dirs(config::GadgetReaderConfig, dir)
    dirs = Tuple{String,String,String}[]
    isnothing(config.auxdir) || push!(dirs, ("auxdir", "the auxdir", config.auxdir))
    for d in _dirs(config.mergertree_manager)
        push!(dirs, ("the merger tree directory", "a merger tree directory", d))
    end
    isempty(dirs) && return nothing
    parent = config.cache.parent
    while !isnothing(parent)
        parentdir = @atomic parent.dir
        if !isnothing(parentdir) && parentdir != dir
            for (what, give, d) in dirs
                _inside(_realpath_or_path(d), parentdir) && throw(
                    ArgumentError(
                        "$what $d is in the directory $parentdir of the simulation of the config that this " *
                        "config was created from; give $give of this simulation",
                    ),
                )
            end
        end
        parent = parent.parent
    end
    return nothing
end

# Whether the path is the directory `dir` or inside it.
_inside(path, dir) = path == dir || startswith(path, dir * "/")

# The path with the symbolic links of its existing part resolved.
function _realpath_or_path(path)
    ispath(path) && return realpath(path)
    parent = dirname(path)
    parent == path && return path
    return joinpath(_realpath_or_path(parent), basename(path))
end

CosmoReaderBase.CosmoSimulation(config::GadgetReaderConfig, dir) = GadgetSimulation(config, dir)

GadgetSimulation(dir; name=_dirname(dir), kwargs...) =
    GadgetSimulation(GadgetReaderConfig(; name, kwargs...), dir)

# The name of the directory, also for paths that end with a slash or are relative, such as ".".
_dirname(dir) = basename(_simdir(dir))

# The normalized absolute path of the directory of the simulation.
function _simdir(dir)
    isnothing(dir) &&
        throw(ArgumentError("the directory of the simulation has to be a path, such as a string"))
    return _abspath(dir, "the directory of the simulation")::String
end


# The units of the box of the simulation, `:sim` or `:comoving`. The box of a non-cosmological simulation has the same
# comoving and physical lengths, since its redshift is 0.
function _box_units(sim::GadgetSimulation, units, what)
    units === :physical && !is_cosmological(sim) && return :comoving
    units in (:sim, :comoving) || throw(
        ArgumentError(
            "the box $what of a simulation are given in units=:sim or units=:comoving, not units=:$units; use " *
            "box$what(snapshot) for physical units",
        ),
    )
    return units
end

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
    # floating point errors must not make Ω_k non-zero
    omega_k = isapprox(omega_k, 0; atol=1e-15) ? 0 : omega_k
    return cosmology(; h=h.h0, OmegaM=h.omega_0, OmegaK=omega_k, Tcmb=0)
end

CosmoReaderBase.isperiodic(sim::GadgetSimulation) = CosmoReaderBase.get_config(sim).isperiodic
CosmoReaderBase.is_cosmological(sim::GadgetSimulation) = CosmoReaderBase.get_config(sim).is_cosmological

function CosmoReaderBase.boxcorners(sim::GadgetSimulation; units::Symbol=:comoving, unitful::Bool=false)
    units = _box_units(sim, units, "corners")
    lengths = boxlengths(sim; units, unitful)

    config = CosmoReaderBase.get_config(sim)
    if config.centered
        return -1 // 2 .* lengths, 1 // 2 .* lengths
    else
        return zeros(eltype(lengths), length(lengths)), lengths
    end
end

function CosmoReaderBase.boxlengths(sim::GadgetSimulation; units::Symbol=:comoving, unitful::Bool=false)
    units = _box_units(sim, units, "lengths")

    config = CosmoReaderBase.get_config(sim)
    h = _first_header(sim)
    h.h0 > 0 || throw(
        ArgumentError(
            "the header of the first snapshot gives the Hubble parameter $(h.h0), but the units are converted " *
            "with it",
        ),
    )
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

# The compact form, e.g., in collections and error messages, leaves out the config.
Base.show(io::IO, sim::GadgetSimulation) = print(io, "Simulation: ", CosmoReaderBase.get_name(sim))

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

# Binds the cache to the directory of the simulation if no simulation has done so, which then sets the row names of the
# block Zs. The binding is undone if setting them throws, so that the next simulation with the config throws as well.
@noinline function _bind_cache!(cache::GadgetCache, sim::GadgetSimulation)
    old, _ = @atomicreplace :acquire_release :acquire cache.dir nothing => sim.dir
    isnothing(old) || return old
    try
        _set_metals_rownames!(sim)
    catch
        @atomic :release cache.dir = nothing
        rethrow()
    end
    return sim.dir
end

const _METALS_HINT = "; to read the block Zs without metals.dat, give its row names in the particle config"

# Gives the block Zs of the particle config of the simulation the names of the elements in the file `metals.dat` in the
# directory of the simulation, which OpenGadget3 reads when it starts: the block has the masses of the elements of its
# first lines, one per line, and the last element, hydrogen, is not in the block. Further lines are not read. The config
# is left as it is if it has row names for Zs, if there is no `metals.dat`, or if no snapshot has the block.
function _set_metals_rownames!(sim::GadgetSimulation)
    config = CosmoReaderBase.get_config(sim)
    pconfig = config.particle_config
    hasname(pconfig, "Zs") || return nothing
    haskey(pconfig.rownames, propertyidentifier(pconfig, "Zs")) && return nothing
    file = joinpath(sim.dir, "metals.dat")
    isfile(file) || return nothing
    n = _zs_values_per_particle(sim)
    isnothing(n) && return nothing
    lines = readlines(file)
    length(lines) >= n || throw(
        ArgumentError(
            "metals.dat in the directory of the simulation has $(length(lines)) lines, but the block Zs has $n " *
            "values per particle$_METALS_HINT",
        ),
    )
    elements = map(1:n) do i
        m = match(r"^\s*([A-Za-z]+)", lines[i])
        isnothing(m) && throw(
            ArgumentError("line $i of metals.dat does not start with the name of an element$_METALS_HINT"),
        )
        return Symbol(m.captures[1])
    end
    allunique(elements) || throw(
        ArgumentError(
            "metals.dat has the same element more than once among the elements of the block Zs$_METALS_HINT",
        ),
    )
    ConfigManager.set_rownames!(pconfig, "Zs", Tuple(elements))
    @atomic :release config.cache.metals_rownames = true
    return nothing
end

# The number of values per particle of the block Zs in the first snapshot with particle files whose info lines have the
# block for a type with particles, or `nothing` if there is none.
function _zs_values_per_particle(sim::GadgetSimulation)
    format = CosmoReaderBase.get_config(sim).format
    for id in _snapshot_ids(sim)
        s = _snapshot(sim, id)
        has_snapdata(s) || continue
        h = read_header(s)
        for t in 0:5
            get_total_particles(h, t) > 0 || continue
            for info in _type_infolines(s, format, t)
                info.block_name == "Zs" && isone(info.is_present[t + 1]) && return Int(info.n_dim)
            end
        end
    end
    return nothing
end

@noinline _throw_cache_dir(dir, sim) = throw(
    ArgumentError(
        "the config of the simulation in $(sim.dir) belongs to the simulation in $dir; create a new config for " *
        "this simulation, e.g., with GadgetReaderConfig(config)",
    ),
)

# The absolute directory `auxdir` of the config of the simulation, or `nothing`. The functions that read files from it
# require it to exist, so that a wrong directory throws instead of being taken for missing files.
function _auxdir(sim::GadgetSimulation)
    auxdir = CosmoReaderBase.get_config(sim).auxdir
    isnothing(auxdir) ||
        isdir(auxdir) ||
        throw(
            ArgumentError(
                "the directory auxdir of the config, $auxdir, does not exist; create it, e.g., with " *
                "write_first_indices(sim), or set auxdir=nothing",
            ),
        )
    return auxdir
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
