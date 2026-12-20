```@meta
CurrentModule = GadgetReader
```

# Guide

GadgetReader reads the binary output of Gadget and OpenGadget3 in the formats 1 and 2 through the functions of
[CosmoReaderBase.jl](https://lucasvalenzuela.github.io/CosmoReaderBase.jl/stable/). This guide describes what is
specific to Gadget: what the config of a simulation describes and how to adapt it, and how the snapshots, particles,
halos, and merger trees of Gadget are found and read. The functions that read the data, such as
[`get_snapshot`](@extref `CosmoReaderBase.get_snapshot-Tuple{CosmoReaderBase.AbstractCosmoSimulation, Any}`),
[`read_particles`](@extref CosmoReaderBase.read_particles), and [`read_halos`](@extref CosmoReaderBase.read_halos),
are introduced in the [Quick Start](@extref CosmoReaderBase Quick-Start) of CosmoReaderBase.

GadgetReader re-exports CosmoReaderBase, CosmoParticles, Unitful, and UnitfulAstro. It also exports the module
[`ConfigManager`](@extref CosmoReaderBase.ConfigManager) of CosmoReaderBase, whose functions adapt the configs.


## Creating a simulation

A simulation is created from the directory of its output and the keyword arguments of [`GadgetReaderConfig`](@ref):
```julia
using GadgetReader

sim = GadgetSimulation("path/to/simulation"; name="Box")
```
The directory can also be given as a path of [FilePathsBase.jl](https://github.com/rofinn/FilePathsBase.jl), such as
`p"path/to/simulation"`, since the simulation converts it to a `String`. A relative path is relative to the current
working directory, and the simulation holds the absolute path.

The defaults of the config describe the output of a cosmological simulation of OpenGadget3:
- the files are in the format 2 ([`GadgetFormat2`](@ref)), in the file layout that [`SnapshotManager`](@ref)
  describes;
- the particle types are `:gas` (Gadget type 0), `:dm` (1), `:stars` (4), and `:bh` (5);
- the blocks of the particles, halos, and subhalos, listed in [Default properties](@ref), are in the internal units
  of OpenGadget3, see [Units](@ref);
- the merger trees are the ones of L-HaloTree or the Poor Man's Tree, see [Merger trees](@ref).

A config belongs to the directory of the simulation that uses it first, since it keeps the objects that are read from
the files in this directory, such as the headers; using it for a simulation in another directory throws. Each call
of `GadgetSimulation(dir; kwargs...)` creates a new config and reads the files again, so a simulation is created once
and then reused. Another simulation, also in the same directory, needs its own config, which the keyword arguments of
`GadgetSimulation` create:
```jldoctest guide; setup = :(using GadgetReader; sim = Main.GadgetReaderDocs.docs_simulation())
julia> dir = CosmoReaderBase.get_dir(sim);

julia> zoom = GadgetSimulation(dir; name="Zoom", kind=:zoom)
Simulation: Zoom
```

### Kinds of simulations

The keyword argument `kind` of the config sets the defaults for zoom-in and isolated simulations, including the row
names of the masses of the subhalos by particle type, which are the names of the Gadget types 0 to 5 for the kind (see
[`default_subhalo_config`](@ref)):

| `kind`          | particle types in addition to `:gas`, `:dm`, `:stars`, and `:bh` | `centered` | `isperiodic` | `is_cosmological` |
|:----------------|:-----------------------------------------------------------------|:-----------|:-------------|:------------------|
| `:cosmological` |                                                                  | `false`    | `true`       | `true`            |
| `:zoom`         | the low-resolution dark matter `:bound1` (2) and `:bound2` (3)   | `true`     | `true`       | `true`            |
| `:isolated`     | the disk `:disk` (2) and the bulge `:bulge` (3)                  | `true`     | `false`      | `false`           |

`centered` means that the origin of the coordinates is at the center of the box, as in the zoom-in and isolated
simulations of OpenGadget3, and not at a corner. The keyword arguments that are passed override these defaults:
```julia
sim = GadgetSimulation("path/to/zoom"; kind=:zoom)
sim = GadgetSimulation("path/to/galaxy"; kind=:isolated, centered=false)
```

In the unit conversions of a non-cosmological simulation, the Hubble parameter is the one of the headers, as in the
unit conversions of OpenGadget3, and the redshift is 0, so that the default config takes the masses in the files to be
in 1e10 M☉/h and the lengths in kpc/h, which for h = 1 are 1e10 M☉ and kpc. The time in the headers is converted with
the keyword argument `time_units`, by default from kpc / (km/s) / h to Gyr, see [`default_time_units`](@ref). The
formation times of the stars and black holes, the block `AGE`, are times in these units with the identifier `:t_form`
in non-cosmological simulations, and scale factors with the identifier `:a_form` in cosmological ones. The simulation
has no cosmology.

### Units

The default config assumes the internal units of OpenGadget3: masses in 1e10 M☉/h, comoving lengths in kpc/h, and
velocities in km/s, where the velocities of the particles in the snapshots are their peculiar velocities divided by
√a. Subfind computes the velocities, radii, velocity dispersions, and angular momenta of the subhalos, and the velocity
dispersions `DMEA`, `DCRI`, and `DTOP` of the halos, in physical units, which the default configs take into account.
The specific internal energy `U` is in physical (km/s)^2 without factors of h or a.
The units of all blocks are listed in [Default properties](@ref).

The units are converted with the Hubble parameter of the headers, which has to be positive. The box of a simulation,
`boxlengths(sim)` and `boxcorners(sim)`, is given with `units=:comoving` (the default) or `units=:sim`. The argument
`units=:physical` is accepted for non-cosmological simulations, whose redshift is 0; the physical units of a
cosmological box depend on the redshift of a snapshot, so they are given by `boxlengths(snapshot)`.

Some blocks depend on the options with which OpenGadget3 was compiled. The magnetic field `BFLD` is in Gauss without
`MU0_UNITY`; for simulations with it, the units are set with `ConfigManager.set_units!`, see
[Adapting the config](@ref). OpenGadget3 writes the field of non-cosmological simulations divided by h, which the
default config of non-cosmological simulations takes into account by multiplying with h. With `OUTPUT_IN_FP16`, the
block `Z` holds the logarithm to base 10 of the metallicity as `Float16`.

The values are read in physical units by default, and with the keyword argument `units=:comoving` or `units=:sim` of
the reading functions in comoving or simulation units, see the
[Quick Start](@extref CosmoReaderBase Quick-Start) of CosmoReaderBase.

### Adapting the config

The particle, halo, and subhalo configs map the identifiers of the properties to the names of the blocks in the files
and give their units. They are changed with the functions of [`ConfigManager`](@extref CosmoReaderBase.ConfigManager),
e.g., [`add_property!`](@extref CosmoReaderBase.ConfigManager.add_property!),
[`add_identifier!`](@extref CosmoReaderBase.ConfigManager.add_identifier!),
[`set_units!`](@extref CosmoReaderBase.ConfigManager.set_units!), and
[`set_rownames!`](@extref CosmoReaderBase.ConfigManager.set_rownames!), and passed to the config, which holds copies of
them (and of `particle_types`), so they are changed after the creation of the config through its fields, e.g.,
`CosmoReaderBase.get_config(sim).particle_config`:
```julia
using GadgetReader

pc = GadgetReader.default_particle_config()
# a block that the default config does not have, read in simulation units
ConfigManager.add_property!(pc, "DIVB", (nothing, nothing), :divb)
# another identifier of a block
ConfigManager.add_identifier!(pc, "TEMP", :T)
# the names of the elements of the metal masses, in the order of the simulation, instead of the ones of metals.dat
ConfigManager.set_rownames!(pc, "Zs", (:He, :C, :Ca, :O, :N, :Ne, :Mg, :S, :Si, :Fe, :Ej))
# lengths in the internal unit Mpc/h instead of kpc/h, and the densities in 1e10 M☉/h / (Mpc/h)^3
for block in ("POS", "HSML", "HSMS", "ACRS", "ACRB")
    ConfigManager.set_units!(pc, block, (p -> 1000 / p.h0, u"kpc"))
end
ConfigManager.set_units!(pc, "RHO", (p -> 10 * p.h0^2, u"Msun/kpc^3"))

sim = GadgetSimulation("path/to/simulation"; particle_config=pc)
```
The halo and subhalo configs have their own units, which are set in the same way, e.g., for the positions `GPOS` and
`SPOS` and the radii of the halos and subhalos.

The units of a block are a tuple of a conversion factor and a unit. The factor is `nothing` for values that are in
the unit already, or a function of the parameters `p` of the snapshot, which has the Hubble parameter `p.h0` and the
redshift `p.z`, and converts the values in the files into comoving values in the unit. The physical values are the
comoving ones times the scale factor to the power of the distance exponent of the block, which is an optional
argument of `add_property!`, e.g., 1 for lengths and -3 for densities. Blocks without units, `(nothing, nothing)`,
are read in simulation units.

Some blocks of the subfind output have different names depending on how OpenGadget3 was compiled. The keyword
argument `subfind_block_alternatives` of the config lists such names: a block of the halo or subhalo config that the
subfind output does not have is read under the first of its other names that the output has. The defaults are given
by [`default_subfind_block_alternatives`](@ref), e.g., the mass `MMEA`, which is `M200` with `SO_BAR_INFO`, and
the velocity dispersion `DMEA`, which is `D200`.

Files with other names are found with the keyword arguments of [`SnapshotManager`](@ref), and files in the format 1
are read with [`GadgetFormat1`](@ref), whose keyword arguments describe the blocks of the files:
```julia
sim = GadgetSimulation(
    "path/to/simulation";
    snapshot_manager=GadgetReader.SnapshotManager(; snapprefix="snapshot_", padding=4),
    format=GadgetFormat1(; has_bh=true),
)
```

The default info lines of the format 1 follow the order of the blocks of Gadget only up to the blocks that
[`GadgetFormat1`](@ref) lists. Files that have further blocks before or between these blocks, e.g., the black hole
outputs of OpenGadget3, which also write `ABVC`, `HSMS`, and `ACRS`, need their info lines given with
`GadgetFormat1(; infolines)`. Reading a file whose block records do not have the sizes of the info lines throws an
error. Format 1 files with an info block after the header, as OpenGadget3 writes them, are not supported; reading
them throws through this check of the records.

### Default properties

The identifiers of the spherical overdensity masses and radii of the halos are described in
[`default_halo_config`](@ref).

The blocks of the default configs, with their identifiers, their units in physical units, and the names of the rows
of blocks with several values per particle or halo. Each block has these identifiers: a lowercase one, the names of
the quantity in the HDF5 output of OpenGadget3 and in the output of Arepo as in IllustrisTNG where they exist, further
aliases, and the name of the block. The identifiers of a snapshot whose files have the blocks are
listed by [`particle_properties(snapshot)`](@extref CosmoReaderBase.particle_properties),
[`halo_properties(snapshot)`](@extref CosmoReaderBase.halo_properties), and
[`subhalo_properties(snapshot)`](@extref CosmoReaderBase.subhalo_properties).

```@setup tables
using GadgetReader, Markdown

function proptable(rows; name="Block")
    lines = ["| $name | Identifiers | Unit | Row names |", "|:--|:--|:--|:--|"]
    for row in sort(rows; by=row -> string(row.prop))
        identifiers = join(("`:$id`" for id in row.identifiers), ", ")
        unit = isnothing(row.unit) ? "" : "$(row.unit)"
        rownames = isnothing(row.rownames) ? "" : join(("`:$name`" for name in row.rownames), ", ")
        push!(lines, "| `$(row.prop)` | $identifiers | $unit | $rownames |")
    end
    return Markdown.parse(join(lines, "\n"))
end

config = GadgetReaderConfig(; name="Box")
```

#### Particles
```@example tables
proptable(particle_properties(config)) # hide
```

#### Halos
```@example tables
proptable(halo_properties(config)) # hide
```

#### Subhalos
```@example tables
proptable(subhalo_properties(config)) # hide
```

#### Nodes of the merger tree of L-HaloTree
The blocks are the fields of the halo data of the nodes, see [`default_tree_config`](@ref).
```@example tables
proptable(ConfigManager.properties(GadgetReader.default_tree_config()); name="Field") # hide
```


## Snapshots

The snapshots of a simulation are found in its directory by the snapshot manager of its config. The default
[`SnapshotManager`](@ref) finds the files in the standard layout of Gadget, here for snapshot 144:
- the particle files `snapdir_144/snap_144.0`, `snapdir_144/snap_144.1`, …, or the single file
  `snapdir_144/snap_144` or `snap_144`;
- the subfind files `groups_144/sub_144.0`, `groups_144/sub_144.1`, …, or the single file `groups_144/sub_144`.

The prefixes of the names and the number of digits of the IDs are its keyword arguments. Particle files
`snap_144.0`, `snap_144.1`, … without a directory are not found by it, but by a snapshot manager of another type, see
[`AbstractSnapshotManager`](@ref).

A snapshot can have particle files, subfind files, or both. The functions `get_first_snapshot`, `get_last_snapshot`,
`get_nearest_snapshot`, `snapshots`, `prev_snapshot`, and `next_snapshot` return snapshots that have at least one of
them, and take the keyword arguments `forcesnap` and `forcesub`, which require the snapshots to have particle files or
subfind files:
```jldoctest guide
julia> get_snapshotid.(snapshots(sim))
4-element Vector{Int64}:
 0
 1
 2
 4

julia> get_snapshotid.(snapshots(sim; forcesub=true))
3-element Vector{Int64}:
 0
 1
 2

julia> get_snapshotid(get_last_snapshot(sim; forcesnap=true, forcesub=true))
2
```


## Reading particles

`read_particles(snapshot)` and `read_particles(snapshot, type)` read all the properties of the config that the files
have, and the keyword argument `files` reads only some of the files of a snapshot, see
[`read_particles`](@ref CosmoReaderBase.read_particles(::GadgetSnapshot, ::AbstractVector{<:Union{Tuple,Pair}})).
The masses of particle types whose masses are equal and given by the header, such as the dark matter, are a `Fill`
array of [FillArrays.jl](https://github.com/JuliaArrays/FillArrays.jl):
```jldoctest guide
julia> snapshot = get_snapshot(sim, 2);

julia> pc = read_particles(snapshot, [:dm => [:id, :mass]]; units=:sim);

julia> pc[:dm][:mass]
55-element Fill{Float64}, with entries equal to 0.05
```

The properties with several values per particle that have row names are
[`NamedRowArray`](@extref NamedRowArrays.NamedRowArray)s whose rows are selected by their names. The masses of the
elements `:zs` have the names of the elements in the file `metals.dat` in the directory of the simulation. OpenGadget3
reads as many lines of the file as it has elements, one element per line, and the block `Zs` has the masses of all
elements but the last one, hydrogen; further lines are not read. When a simulation is created, the names are set in
the particle config of its config, if the config has no row names for `Zs`, `metals.dat` exists, and the last snapshot
with particle files has the block `Zs`, which gives the number of values. A `metals.dat` that does not match the block,
e.g., with fewer lines than the block has values, throws when the simulation is created; giving row names for `Zs` in
the particle config avoids reading the file. Row names that are set in the config, e.g., with
`ConfigManager.set_rownames!` as in [Adapting the config](@ref), are always kept. So the masses of the metals are a
`NamedRowArray` for simulations with `metals.dat` or row names in the config, and a `Matrix` otherwise.
GadgetReader exports `Not` of [InvertedIndices.jl](https://github.com/JuliaData/InvertedIndices.jl), which selects
all rows except the given ones:
```julia
pc = read_particles(snapshot, [:stars => [:zs]])
zs = pc[:stars][:zs]
zs[:Fe, :]        # the iron masses of the star particles
zs[Not(:He), :]   # the masses of all elements except helium
```

The particles in a volume are selected with the Peano-Hilbert keys of the key files `snap_144.0.key`,
`snap_144.1.key`, … and the index file `snap_144.key.index` if they exist, so that only the parts of the files in the
volume are read. These particles are the ones in the Peano-Hilbert cells that overlap the volume, so they can include
particles outside the volume. Otherwise, the positions of all particles are read to select the ones in the volume.
The keyword argument `use_keys` of
[`read_particles_in_cuboid`](@ref CosmoReaderBase.read_particles_in_cuboid(::GadgetSnapshot, ::AbstractVector{<:Union{Tuple,Pair}}, ::AbstractArray, ::AbstractArray))
can require the key files (`use_keys=true`) or ignore them (`use_keys=false`). The particles of the format 1 are
always selected by their positions.

!!! warning
    With the key files, the particles of a layer of Peano-Hilbert cells are missing if, in any dimension, the lower
    corner of the volume lies less than half a cell below the upper edge of the box or above it, or the upper corner
    lies below the lower edge of the box, since GadgetIO assigns these corners to the wrong cells. `use_keys=false`
    selects the particles of such volumes by their positions.


## Halos and subhalos

The halos and subhalos of a snapshot are read from its subfind files. Their IDs are their 0-based indices in the
snapshot, so that `Halo(snapshot, 0)` is the first halo, and `read_halos` and `read_subhalos` return them as `:id`,
together with the `GadgetIO.HaloID`s of the halos as `:haloid`, which are the numbers of their subfind files and
their 1-based indices in these files:
```jldoctest guide
julia> halos = read_halos(snapshot, [:m200_crit]);

julia> halos[:id][1:3]
3-element Vector{Int64}:
 0
 1
 2

julia> halos[:haloid][1:3]
3-element Vector{GadgetIO.HaloID}:
 GadgetIO.HaloID(0, 1)
 GadgetIO.HaloID(0, 2)
 GadgetIO.HaloID(1, 1)
```

The properties with several values per halo, such as the masses of the subhalos by particle type, are
[`NamedRowArray`](@extref NamedRowArrays.NamedRowArray)s whose rows are selected by their names:
```jldoctest guide
julia> masses = read_prop(Subhalo(snapshot, 0), :smst; units=:sim);

julia> masses[:dm]
0.41599998f0
```

All blocks of the subfind output are read in simulation units by their names, also those that the config does not
have:
```jldoctest guide
julia> read_prop(Halo(snapshot, 0), "MCRI")
1.2f0
```

To read a property of a halo, GadgetReader finds the subfind file of the halo from the numbers of halos and subhalos in
the headers of the subfind files. The headers are read when a halo or subhalo of a snapshot is first looked up, and only
as far as needed for its file, in batches of one file per thread. For snapshots with many subfind files,
[`write_first_indices`](@ref) saves these numbers to files in the directory `auxdir` of the config, which are then read
instead of the headers of all but the first subfind file for the snapshots that the files hold; for other snapshots,
e.g., ones written later, the headers are read.


## Merger trees

The merger trees of a simulation are found and read by the merger tree manager of its config:

- [`LHaloTreeManager`](@ref) reads the merger tree of L-HaloTree with
  [LHaloTreeReader.jl](https://github.com/lucasvalenzuela/LHaloTreeReader.jl) from the directory `treedata` or
  `treedata.orig` of the simulation, or another directory. The tree is an [`LHaloMergerTree`](@ref) with nodes of
  the type [`LHaloMergerTreeNode`](@ref), whose properties are the fields of the halo data of L-HaloTree in the units
  of the corresponding blocks of the subhalos, or of the halos for the three masses; see
  [`default_tree_config`](@ref). Merger trees split over several files are not supported.
- [`PoorMansTreeManager`](@ref) reads the Poor Man's Tree created by `PoorMansTrees.jl` from the directory `auxdir`
  of the config, or another directory. The directory holds a file `poormanstree` and the files `sub_firstprog_144`,
  `sub_desc_144`, and `sub_nextprog_144` of the first progenitors, descendants, and next progenitors of the subhalos
  of each snapshot. The tree is a [`PoorMansTree`](@ref) with nodes of the type [`PoorMansTreeNode`](@ref), which
  have no properties.
- [`LHaloOrPoorMansTreeManager`](@ref), the default, uses the Poor Man's Tree if it exists and otherwise the tree of
  L-HaloTree. `get_tree` with `type=nothing` chooses the tree when it first needs it and keeps the choice until
  [`clear_cache!`](@ref); `has_tree` looks for the files at each call.

The functions that traverse the trees take subhalos and halos:
```jldoctest guide
julia> get_tree(sim)
Merger Tree of Box
 68 halo nodes

julia> subhalo = Subhalo(get_snapshot(sim, 2), 0);

julia> progenitor = first_progenitor(subhalo)
Subhalo 0 at z = 2.0 in Box

julia> descendant(progenitor) == subhalo
true

julia> get_snapshotid.(get_snapshot.(main_branch(subhalo)))
3-element Vector{Int64}:
 0
 1
 2
```

The trees of L-HaloTree hold three masses of the halos, which are chosen when the tree is built. Their identifiers in
the halo config are the keyword arguments of [`default_tree_config`](@ref), whose first argument is the halo config if
it is not the default one, e.g., for a tree whose field `m_crit200` holds the mass `M5CC`:
```julia
tree_config = GadgetReader.default_tree_config(; m_crit200=:m5cc)
manager = GadgetReader.LHaloOrPoorMansTreeManager(;
    lhalotree_manager=GadgetReader.LHaloTreeManager(; tree_config),
)
sim = GadgetSimulation("path/to/simulation"; mergertree_manager=manager)
```

All functions that traverse the trees are introduced in the
[Quick Start](@extref CosmoReaderBase Working-with-Merger-Trees) of CosmoReaderBase.


## Auxiliary files and the cache

The directory `auxdir` of the config holds the files that are created for the simulation: the first indices of
[`write_first_indices`](@ref) and the Poor Man's Tree of `PoorMansTrees.jl`. A relative path is relative to the
current working directory, like the directories of the merger tree managers, and the config holds the absolute path.
If it is set, it has to exist when files are read from it, the first indices when a halo is first looked up and the
Poor Man's Tree when it is looked for, so that a wrong directory throws instead of being taken for missing files;
`write_first_indices(sim)` creates it.

The objects of a simulation that are read once, such as headers, snapshots, and merger trees, are kept in memory and
removed with [`clear_cache!`](@ref).


## Updating from GadgetReader 0.5

GadgetReader 0.6 requires CosmoReaderBase 0.5.2.

- The directory of a simulation has to exist, and the simulation holds it as an absolute path without symbolic links,
  which `CosmoReaderBase.get_dir(sim)` returns.
- The config is created from keyword arguments with defaults for OpenGadget3, `GadgetReaderConfig(; name, kwargs...)`
  or `GadgetSimulation(dir; kwargs...)`, instead of from all of its fields. The field `iszoom` is `centered`, which
  `kind=:zoom` sets, see [Kinds of simulations](@ref). A config belongs to the directory of its first simulation,
  see [Creating a simulation](@ref); a config cannot be created from another config, each simulation needs its own.
  The units of the time of non-cosmological simulations are the keyword argument `time_units`, not the property
  `:simulation_time` of the particle config. The units of non-cosmological simulations are converted with the Hubble
  parameter of the headers, as in OpenGadget3, and not with h = 1.
- GadgetReader 0.5 had no default configs. The defaults of 0.6 number the disk 2 and the bulge 3, as OpenGadget3
  does, and name the formation times of non-cosmological simulations `:t_form`; configs written for 0.5 that differ
  pass their own `particle_types` and `particle_config`.
- The default configs differ from configs written for 0.5 in these blocks: `:StellarHsml` reads the block `HSMS`
  and `:ChemicalSpreading` the block `ACRS`, which has the units of a length; `:GFM_Metals` and
  `:SubhaloStellarPhotometrics` are not identifiers; `NE` and `NH` have no distance exponent; and `DSUB`, `VMAX`,
  `RMAX`, `RHMS`, `SHMR`, `SPIN`, and `SANG`, with the corresponding fields of the tree config, are converted as the
  physical quantities that subfind writes, see [Units](@ref).
- `ConfigManager` is exported by GadgetReader, as is `Not`. The config holds copies of the particle types and the
  configs that it is given; the objects to change after its creation are its fields, e.g.,
  `CosmoReaderBase.get_config(sim).particle_config`, with the functions of `ConfigManager`. The
  checks of the constructor, e.g., of the formation times, are not repeated for changes after the creation, and
  [`LHaloTreeManager`](@ref) takes its default tree config from the halo config when the tree is first read.
- The blocks of the halo and subhalo configs are also read under their alternative names, e.g., `MTOP` as `MVIR` in
  the output of OpenGadget3 with `SO_BAR_INFO`: a halo config with both `MTOP` and `MVIR` reads `:mtop` from `MVIR`
  if the output has only `MVIR`, and [`halo_properties`](@extref CosmoReaderBase.halo_properties) gives both as
  available. See the keyword argument `subfind_block_alternatives` of [`GadgetReaderConfig`](@ref);
  `subfind_block_alternatives=Dict()` reads the blocks only under their names.
- `GadgetSnapshotManager`, a set of functions, is replaced by the snapshot managers, which find the files of the
  snapshots: [`SnapshotManager`](@ref) for the standard file layout, or a subtype of
  [`AbstractSnapshotManager`](@ref). The prefixes of the files and the padding of the snapshot IDs are keyword
  arguments of `SnapshotManager`, not of the snapshot functions, which take `forcesnap` and `forcesub` (and `snapshots`
  also `rev`). `get_snapshot(sim, id)` takes an integer ID and throws for a snapshot without particle or subfind
  files. Snapshots are returned by `get_snapshot` and the other snapshot functions, not created with the constructor
  of `GadgetSnapshot`.
- The directory of `GadgetCache(dir)` is the keyword argument `auxdir` of the config, which has to exist when files are
  read from it: when a halo is first looked up, and when `has_tree(sim)` and `get_tree(sim)` look for
  the Poor Man's Tree, see [Auxiliary files and the cache](@ref). The files of `create_halo_subhalo_start_indices` are
  written by [`write_first_indices`](@ref), with the same names and format; files that do not match the subfind output
  throw and are written again with `write_first_indices`. `GadgetCache` and `clear_cache!(::GadgetCache)` are removed;
  [`clear_cache!`](@ref) takes the simulation.
- `boxlengths` and `boxcorners` accept `units=:physical` for non-cosmological simulations, whose physical units are the
  comoving ones.
- The info lines given to [`GadgetFormat1`](@ref) have to mark in `is_present` the particle types of each block, since
  each file is read with the info lines of the blocks of its particle types, and a file with fewer blocks throws.
  The default info lines also have the blocks `NE` and `NH` for files whose header has cooling, and `Z` for files whose
  header has metals, and reading a file throws if the length of the record of a block is not the size that its info
  line gives.
- The merger tree managers take keyword arguments, e.g., `LHaloOrPoorMansTreeManager(tree_config, padding)` is
  `LHaloOrPoorMansTreeManager(; lhalotree_manager=LHaloTreeManager(; tree_config),
  poormanstree_manager=PoorMansTreeManager(; padding))`, `LHaloTreeManager(tree_config)` is
  `LHaloTreeManager(; tree_config)`, and `PoorMansTreeManager(padding)` is `PoorMansTreeManager(; padding)`. The
  fields `lhalo_manager` and `poormans_manager` of `LHaloOrPoorMansTreeManager` are
  `lhalotree_manager` and `poormanstree_manager`. `GadgetMergerTree` and `GadgetMergerTreeNode` are
  [`LHaloMergerTree`](@ref) and [`LHaloMergerTreeNode`](@ref), and the fields `snap` and `id` of
  [`PoorMansTreeNode`](@ref) are `snapshotid` and `subhaloid`.
- The submodules `DefaultSnapshotManager`, `DefaultMergerTreeManager`, `GadgetReaderTrees`, and `PoorMansTrees` are
  removed. The types of the last three are accessed as `GadgetReader.PoorMansTree` etc.
  `DefaultSnapshotManager.get_snapshot_manager(; kwargs...)` is `SnapshotManager(; kwargs...)`, and
  `DefaultSnapshotManager.snapshot_manager` is `SnapshotManager()`.
- `GadgetSimulation`, `GadgetSnapshot`, `PoorMansTree`, and `PoorMansTreeNode` have no type parameters,
  [`LHaloMergerTree`](@ref) has only the type of the LHaloTree, and [`GadgetFormat1`](@ref) is immutable.
- `snapshots(sim)` returns a vector. `read_particles(snapshot)` and `read_particles(snapshot, type)` read all the
  properties of the config that the files have.
- Particles in a cuboid are selected with the key files if they exist and otherwise by their positions, without a
  warning; `use_keys=true` requires the key files, see
  [`read_particles_in_cuboid`](@ref CosmoReaderBase.read_particles_in_cuboid(::GadgetSnapshot, ::AbstractVector{<:Union{Tuple,Pair}}, ::AbstractArray, ::AbstractArray)).
- The halos and subhalos taken from `Halos` and `Subhalos` do not hold their HaloIDs, which
  [`get_haloid`](@ref) returns.
- `get_parent_subhalo` returns `nothing` for a main subhalo, and `get_main_subhalo` returns `nothing` for a halo without
  subhalos, as CosmoReaderBase defines.
- `has_prop(halo, prop)` returns whether the subfind output of the snapshot has the block of the property, not only
  whether the config has it, and `has_prop(halo, block)` takes the names of blocks.
- The masses of the elements `:zs` have the names of the elements in `metals.dat`, see [Reading particles](@ref).
- The redshift of non-cosmological simulations is 0, and `cosmology(sim)` throws for them.
- Invalid input throws an `ArgumentError` instead of being ignored, e.g., a particle type that is requested twice, or
  `use_keys=true` in Gadget format 1.
