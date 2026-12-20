"""
    GadgetSimulation(config::GadgetReaderConfig, dir)
    GadgetSimulation(dir; kwargs...)

A Gadget simulation, a [`CosmoSimulation`](@extref CosmoReaderBase.CosmoSimulation), in the directory `dir`, which
has to exist. The second method creates the config with the keyword arguments of [`GadgetReaderConfig`](@ref).

`dir` can be any path that converts to a `String`, such as a path of FilePathsBase.jl. A relative path is relative to
the current working directory. The simulation stores the directory as an absolute `String` with symbolic links
resolved.

If the directory has a file `metals.dat`, or a gzip-compressed `metals.dat.gz` if there is no `metals.dat`, and the
particle config has no row names for the block `Zs`, the first simulation with a config sets the row names of `Zs` to
the elements in the file, see [Reading particles](@ref). If the last snapshot with particle files has the block `Zs`,
the file has to match it; if it does not have the block, the file is not used. Giving row names for `Zs` in the
particle config avoids reading the file.

# Keyword arguments
- `name`: the name of the simulation, by default the name of the directory
- the other keyword arguments of [`GadgetReaderConfig`](@ref)

# Examples
```jldoctest
julia> zoom = GadgetSimulation(CosmoReaderBase.get_dir(sim); name="Zoom", kind=:zoom)
Simulation: Zoom

julia> first(boxcorners(zoom))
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
    sim = invoke(GadgetSimulation, Tuple{Any,Any}, config, dir)
    # the config belongs to the directory of its first simulation, which is checked when the simulation is created
    _cache(sim)
    return sim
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
            "the header of the first snapshot gives the Hubble parameter $(h.h0); the Hubble parameter has to be " *
            "positive",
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

# Binds the cache to the directory of the simulation if no simulation has done so, which sets the row names of the block
# Zs first. Tasks that bind at the same time wait for the lock, so that no task sees the directory before the names are
# set. The task that holds the lock reads files through the cache and gets the directory it binds. If setting the names
# throws, the objects read meanwhile are removed from the cache and the cache stays unbound, so that the next
# simulation with the config throws as well.
@noinline function _bind_cache!(cache::GadgetCache, sim::GadgetSimulation)
    binding = @atomic :acquire cache.binding
    !isnothing(binding) && binding[1] === current_task() && return binding[2]
    @lock cache.bindlock begin
        dir = @atomic :acquire cache.dir
        isnothing(dir) || return dir
        @atomic :release cache.binding = (current_task(), sim.dir)
        try
            _set_metals_rownames!(sim)
        catch
            _clear!(cache)
            rethrow()
        finally
            @atomic :release cache.binding = nothing
        end
        @atomic :release cache.dir = sim.dir
        return sim.dir
    end
end

const _METALS_HINT = "; to read the block Zs without the names in this file, give its row names in the particle config"

# Gives the block Zs of the particle config of the simulation the names of the elements in the file `metals.dat`, or
# `metals.dat.gz` (gzip-compressed) if there is no `metals.dat`, in the directory of the simulation. OpenGadget3 reads
# as many lines of the file as it has elements, one element per line; the block has the masses of all elements but the
# last one, hydrogen, so its values are named by the first lines, and further lines are not read. The config is left as
# it is if it has row names for Zs, if there is neither file, if there is no snapshot with particle files, or if the
# last snapshot with particle files has no block Zs. The file is an error if the last snapshot with particle files
# cannot be read.
function _set_metals_rownames!(sim::GadgetSimulation)
    config = CosmoReaderBase.get_config(sim)
    pconfig = config.particle_config
    hasname(pconfig, "Zs") || return nothing
    haskey(pconfig.rownames, propertyidentifier(pconfig, "Zs")) && return nothing
    file = joinpath(sim.dir, "metals.dat")
    if !isfile(file)
        file *= ".gz"
        isfile(file) || return nothing
    end
    filename = basename(file)
    n = _zs_values_per_particle(sim, filename)
    isnothing(n) && return nothing
    lines = endswith(file, ".gz") ? open(readlines, GzipDecompressorStream, file) : readlines(file)
    length(lines) >= n || throw(
        ArgumentError(
            "$filename in the directory of the simulation has $(length(lines)) lines, but the block Zs has $n " *
            "values per particle$_METALS_HINT",
        ),
    )
    elements = map(1:n) do i
        m = match(r"^([A-Za-z]+)", lines[i])
        isnothing(m) && throw(
            ArgumentError("line $i of $filename does not start with the name of an element$_METALS_HINT"),
        )
        return Symbol(m.captures[1])
    end
    allunique(elements) || throw(
        ArgumentError(
            "$filename has the same element more than once among the elements of the block Zs$_METALS_HINT",
        ),
    )
    ConfigManager.set_rownames!(pconfig, "Zs", Tuple(elements))
    return nothing
end

# The number of values per particle of the block Zs in the last snapshot with particle files, in the info lines of the
# first type with particles that has the block, or `nothing` if there is no snapshot with particle files or the last
# one has no block Zs.
function _zs_values_per_particle(sim::GadgetSimulation, filename)
    s = _first_snapshot_with_files(sim, Iterators.reverse(_snapshot_ids(sim)), true, false)
    isnothing(s) && return nothing
    n = try
        _zs_values_per_particle(s::GadgetSnapshot, CosmoReaderBase.get_config(sim).format)
    catch e
        throw(
            ArgumentError(
                "$filename exists, but reading the block Zs of the snapshot $(snapbase(s)) failed with " *
                "$(sprint(showerror, e))$_METALS_HINT",
            ),
        )
    end
    return n
end

function _zs_values_per_particle(s::AbstractSnapshot, format)
    h = read_header(s)
    for t in 0:5
        get_total_particles(h, t) > 0 || continue
        for info in _type_infolines(s, format, t)
            info.block_name == "Zs" && isone(info.is_present[t + 1]) && return Int(info.n_dim)
        end
    end
    return nothing
end

@noinline _throw_cache_dir(dir, sim) = throw(
    ArgumentError(
        "the config belongs to the simulation in $dir, so it cannot be used for the simulation in $(sim.dir); " *
        "create a new config for this simulation with GadgetReaderConfig(; ...), or use " *
        "GadgetSimulation(dir; kwargs...)",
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
