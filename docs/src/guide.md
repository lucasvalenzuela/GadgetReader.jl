```@meta
CurrentModule = GadgetReader
```

# Guide

This guide covers what is specific to Gadget: how a simulation is set up and how its snapshots, particles, halos, and
merger trees are found and read.

GadgetReader re-exports CosmoReaderBase, CosmoParticles, Unitful, and UnitfulAstro. It also exports the module
[`ConfigManager`](@extref CosmoReaderBase.ConfigManager) of CosmoReaderBase, whose functions change the particle,
halo, and subhalo configs.


## First steps

This example reads halo properties, the star particles of a halo, and the stellar mass of a subhalo along its main
branch in the merger tree:
```julia
using GadgetReader

sim = GadgetSimulation("path/to/simulation")   # the directory with snapdir_XXX and groups_XXX
snapshot = get_nearest_snapshot(sim, 0.0; forcesnap=true, forcesub=true)
redshift(snapshot)   # the redshift of the snapshot nearest to z = 0

# positions, masses, and radii of the halos, in kpc and M☉
halos = read_halos(snapshot, [:pos, :m200_crit, :r200_crit])

# the star particles of the first halo, read from a volume that covers R200,crit around its center, with
# positions relative to the center
halo = Halo(snapshot, 0)                 # IDs start at 0
typeprops = [:stars => [:pos, :mass]]    # pairs of a particle type and its properties
read_particles!(halo, typeprops, :r200_crit; shift_to_center=true)
halo[:stars][:mass]

# the stars within a sphere of radius 50 kpc around the center of the halo, whether or not they belong to the halo
read_particles!(halo, typeprops, CosmoSphere(50.0); readall=true, shift_to_center=true)

# the stellar mass of the main subhalo of the halo along its main branch
subhalo = get_main_subhalo(halo)
[read_prop(s, :smst)[:stars] for s in main_branch(subhalo)]
```
These functions are described in the [Quick Start](@extref CosmoReaderBase Quick-Start) of CosmoReaderBase, e.g.,
[Reading the Particles of a Halo](@extref CosmoReaderBase Reading-the-Particles-of-a-Halo).


## Creating a simulation

Create a simulation from the directory of its output:
```julia
using GadgetReader

sim = GadgetSimulation("path/to/simulation"; name="Box")
```
The keyword arguments of `GadgetSimulation` are passed to [`GadgetReaderConfig`](@ref), which creates the config of
the simulation. The config describes the output: the kind of simulation, the file format, the particle types, the
blocks in the files with their identifiers and units, and how the snapshot files and merger trees are found. The
defaults describe a cosmological simulation run with OpenGadget3:
- the files are in format 2 ([`GadgetFormat2`](@ref)), in the file layout that [`SnapshotManager`](@ref) describes;
- the particle types are `:gas` (Gadget type 0), `:dm` (1), `:stars` (4), and `:bh` (5);
- the blocks of the particles, halos, and subhalos are the ones listed in [Properties](@ref), in simulation units (see
  [Units](@ref));
- the merger trees are the ones of L-HaloTree or the Poor Man's Tree (see [Merger trees](@ref)).

You need to change the defaults only for zoom-in or isolated simulations, other file names, format 1 files, or blocks
that the defaults don't have. The keyword argument `name` is used when printing and defaults to the name of the
directory.

The directory can be a `String` or any path that converts to one, such as `p"path/to/simulation"` of
[FilePathsBase.jl](https://github.com/rofinn/FilePathsBase.jl). A relative path is relative to the current working
directory. The simulation stores the absolute path, with symbolic links resolved.

Each call of `GadgetSimulation(dir; kwargs...)` creates a new config and reads the headers again, so create a
simulation once and reuse it. A config created with [`GadgetReaderConfig`](@ref) keeps what it reads from the files,
such as the headers, and therefore belongs to the directory of the first simulation that uses it.

### Kinds of simulations

The keyword argument `kind` sets the defaults for cosmological boxes, zoom-in simulations, and isolated galaxies: the
particle types, whether the box is periodic and centered, and whether the simulation is cosmological. For
`kind=:isolated`, the rows of the subhalo masses by particle type, `SMST`, are named `:disk` and `:bulge` instead of
`:bound1` and `:bound2` (see [`default_subhalo_config`](@ref)). The defaults are:

| `kind`          | particle types in addition to `:gas`, `:dm`, `:stars`, and `:bh` | `centered` | `isperiodic` | `is_cosmological` |
|:----------------|:-----------------------------------------------------------------|:-----------|:-------------|:------------------|
| `:cosmological` |                                                                  | `false`    | `true`       | `true`            |
| `:zoom`         | the low-resolution dark matter `:bound1` (2) and `:bound2` (3)   | `true`     | `true`       | `true`            |
| `:isolated`     | the disk `:disk` (2) and the bulge `:bulge` (3)                  | `true`     | `false`      | `false`           |

`centered` means that the origin of the coordinates is at the center of the box, as in the zoom-in and isolated
simulations of OpenGadget3, and not at a corner. Keyword arguments that you pass override these defaults:
```julia
sim = GadgetSimulation("path/to/zoom"; kind=:zoom)
sim = GadgetSimulation("path/to/galaxy"; kind=:isolated, centered=false)
```

A non-cosmological simulation has redshift 0 and no cosmology: `cosmology(sim)` throws an error. As in OpenGadget3,
the unit conversions still use the Hubble parameter h in the headers. GadgetReader therefore converts masses from
1e10 M☉/h and lengths from kpc/h, which for h = 1 are 1e10 M☉ and kpc. The time in the headers is converted from
kpc/(km/s)/h to Gyr; to change this, pass the keyword argument `time_units` (see [`default_time_units`](@ref)). The
formation times of stars and black holes, the block `AGE`, are then times in these units with the identifier
`:t_form`. In cosmological simulations, they are scale factors with the identifier `:a_form`.


## Snapshots

The snapshot manager of the config finds the snapshot files in the simulation directory. The default
[`SnapshotManager`](@ref) expects the standard file layout of Gadget, here for snapshot 144:
- the particle files `snapdir_144/snap_144.0`, `snapdir_144/snap_144.1`, …, or the single file
  `snapdir_144/snap_144` or `snap_144`;
- the subfind files `groups_144/sub_144.0`, `groups_144/sub_144.1`, …, or the single file `groups_144/sub_144`.

For other file names, see [Other file layouts and format 1](@ref).

A snapshot can have particle files, subfind files, or both, which
[`has_snapdata`](@ref CosmoReaderBase.has_snapdata(::GadgetSnapshot)) and
[`has_subdata`](@ref CosmoReaderBase.has_subdata(::GadgetSnapshot)) tell you.
`get_first_snapshot`, `get_last_snapshot`, `get_nearest_snapshot`, `snapshots`, `prev_snapshot`, and
`next_snapshot` return snapshots that have at least one of them. Pass `forcesnap=true` to require particle files and
`forcesub=true` to require subfind files. `get_snapshot(sim, id)` throws an error for an ID without particle or
subfind files:
```jldoctest guide; setup = :(using GadgetReader; sim = Main.GadgetReaderDocs.docs_simulation())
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

`read_particles(snapshot)` and `read_particles(snapshot, type)` read all the properties of the particle config whose
blocks the files have. The keyword argument `files` reads only some of the files of a snapshot, see
[`read_particles`](@ref CosmoReaderBase.read_particles(::GadgetSnapshot, ::AbstractVector{<:Union{Tuple,Pair}})).
The masses of particle types whose masses are equal and given in the header, such as the dark matter, are a `Fill`
array of [FillArrays.jl](https://github.com/JuliaArrays/FillArrays.jl):
```jldoctest guide
julia> snapshot = get_snapshot(sim, 2);

julia> pc = read_particles(snapshot, [:dm => [:id, :mass]]; units=:sim);

julia> pc[:dm][:mass]
55-element Fill{Float64}, with entries equal to 0.05
```

Properties with several values per particle and row names are
[`NamedRowArray`](@extref NamedRowArrays.NamedRowArray)s, whose rows you select by name. For the element masses
`:zs`, the names come from the file `metals.dat`, or `metals.dat.gz` if there is no `metals.dat`, in the simulation
directory. The file lists one element per line, and OpenGadget3 reads one line for each element it tracks. The block
`Zs` holds the masses of all these elements except the last one, hydrogen.

When a simulation is created and its particle config has no row names for `Zs`, GadgetReader reads `metals.dat` (or
`metals.dat.gz`) if it exists and takes the number of elements from the block `Zs` of the last snapshot with particle
files. If that snapshot has no block `Zs`, the file is not used. If the file does not match the block (e.g., it has
fewer lines than the block has values), creating the simulation throws an error. Row names that you set in the
particle config, e.g., with
[`ConfigManager.set_rownames!`](@extref CosmoReaderBase.ConfigManager.set_rownames!) (see [Adapting the config](@ref)),
are always kept, and the file is then not read. Without either file and without row names in the config, `:zs` is a
`Matrix`.

GadgetReader exports `Not` of [InvertedIndices.jl](https://github.com/JuliaData/InvertedIndices.jl), which selects
all rows except the given ones:
```julia
pc = read_particles(snapshot, [:stars => [:zs]])
zs = pc[:stars][:zs]
zs[:Fe, :]        # the iron masses of the star particles
zs[Not(:He), :]   # the masses of all elements except helium
```

[`read_particles_in_cuboid`](@ref CosmoReaderBase.read_particles_in_cuboid(::GadgetSnapshot, ::AbstractVector{<:Union{Tuple,Pair}}, ::AbstractArray, ::AbstractArray))
uses the Peano-Hilbert key files of a snapshot if it has them: `snap_144.0.key`, `snap_144.1.key`, … and the index
file `snap_144.key.index`. It then reads only the parts of the files in the Peano-Hilbert cells that overlap the
cuboid, so the result can include particles just outside it. Without key files, it reads the positions of all
particles and selects those inside. Pass `use_keys=true` to require the key files or `use_keys=false` to ignore them.
Snapshots in format 1 are always selected by position.

!!! warning
    With the key files, one layer of Peano-Hilbert cells is missing from the result if, in any dimension,
    - the lower corner of the volume is less than half a cell below the upper edge of the box, or above that edge, or
    - the upper corner is below the lower edge of the box.

    GadgetIO assigns these corners to the wrong cells. For such volumes, pass `use_keys=false`.


## Halos and subhalos

The halos of a snapshot are the friends-of-friends groups in its subfind output, and the subhalos are the
gravitationally bound structures that subfind identifies within them. GadgetReader reads them from the subfind files
and identifies them in two ways:
- The ID is the 0-based index in the snapshot. `Halo(snapshot, 0)` is the first halo and `Subhalo(snapshot, 0)` the
  first subhalo; subhalo IDs count through all subhalos of the snapshot, not per halo. `read_halos` and
  `read_subhalos` return the IDs as `:id`, so the first halo of the result, `halos[1]`, has the ID 0.
- The `GadgetIO.HaloID`, returned as `:haloid` and by [`get_haloid`](@ref), holds the number of the subfind file and
  the 1-based index of the halo in that file.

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
The nodes of L-HaloTree trees use a third convention, the file number and the 0-based index in that file
(see [`LHaloMergerTreeNode`](@ref)). GadgetReader converts between them, so you need these only to compare with other
tools.

Subhalo masses by particle type are also [`NamedRowArray`](@extref NamedRowArrays.NamedRowArray)s:
```jldoctest guide
julia> masses = read_prop(Subhalo(snapshot, 0), :smst; units=:sim);

julia> masses[:dm]
0.41599998f0
```

[`read_prop`](@ref CosmoReaderBase.read_prop(::AbstractHalo{<:GadgetSnapshot}, ::AbstractString)) also reads any
block of the subfind output by its name, in simulation units, including blocks that the halo and subhalo configs do
not have:
```jldoctest guide
julia> read_prop(Halo(snapshot, 0), "MCRI")
1.2f0
```
`has_prop(halo, "MCRI")` tells you whether the subfind output of the snapshot has the block, or one of its other names
(see [Adapting the config](@ref)).

To read a property of one halo, GadgetReader needs to know which subfind file holds it. It works this out from the
numbers of halos and subhalos in the headers of the subfind files. It reads these headers the first time a halo or
subhalo of a snapshot is looked up, up to the file it needs, with one file per thread at a time. For snapshots with
many subfind files, this can take a while.
[`GadgetReader.write_first_indices(sim)`](@ref write_first_indices) saves this information for all snapshots in the
directory `auxdir` of the config (see [Auxiliary files and the cache](@ref)). GadgetReader then reads only the header
of the first subfind file, to check that the saved files match. Snapshots that the files do not cover, e.g., ones
written later, still have their headers read.


## Merger trees

The merger tree manager of the config finds and reads the merger trees of a simulation:

- [`LHaloTreeManager`](@ref) reads the L-HaloTree tree with
  [LHaloTreeReader.jl](https://github.com/lucasvalenzuela/LHaloTreeReader.jl) from the directory `treedata` or
  `treedata.orig` of the simulation, or another directory. The tree is an [`LHaloMergerTree`](@ref) with nodes of
  the type [`LHaloMergerTreeNode`](@ref). The node properties are the fields of `LHaloTreeReader.LHaloNodeData`.
  The three halo masses have the units of their halo blocks, the other fields those of the matching subhalo blocks
  (see [`default_tree_config`](@ref)). Merger trees split over several files are not supported.
- [`PoorMansTreeManager`](@ref) reads the Poor Man's Tree created by `PoorMansTrees.jl` from the directory `auxdir`
  of the config, or another directory. The directory holds a file `poormanstree` and, for each snapshot, the files
  `sub_firstprog_144`, `sub_desc_144`, and `sub_nextprog_144` with the first progenitors, descendants, and next
  progenitors of the subhalos. The tree is a [`PoorMansTree`](@ref) with nodes of the type
  [`PoorMansTreeNode`](@ref), which have no properties.
- [`LHaloOrPoorMansTreeManager`](@ref), the default, uses the Poor Man's Tree if it exists and otherwise the L-HaloTree
  tree. `get_tree(sim)` chooses the tree when it first needs it and keeps the choice until [`clear_cache!`](@ref);
  `has_tree(sim)` looks for the files at each call. Pass `type=:lhalotree` or `type=:poormanstree` to choose the
  tree yourself.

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

L-HaloTree trees store three halo masses in the fields `m_mean200`, `m_crit200`, and `m_tophat`. Which masses
these are was chosen when the tree was built, so they need not be the ones that the field names say. By default,
GadgetReader takes them to be the blocks `MMEA`, `MCRI`, and `MTOP` of the halo config and gives them the identifiers
and units of these blocks. For a tree built with other masses, pass their identifiers to
[`default_tree_config`](@ref), together with the halo config as the first argument if it is not the default one. For
example, for a tree whose field `m_crit200` holds `M5CC`:
```julia
tree_config = GadgetReader.default_tree_config(; m_crit200=:m5cc)
manager = GadgetReader.LHaloOrPoorMansTreeManager(;
    lhalotree_manager=GadgetReader.LHaloTreeManager(; tree_config),
)
sim = GadgetSimulation("path/to/simulation"; mergertree_manager=manager)
```

All functions that traverse the trees are introduced in the
[Quick Start](@extref CosmoReaderBase Working-with-Merger-Trees) of CosmoReaderBase.


## Units

The reading functions return physical values by default: masses in M☉, lengths in kpc, and velocities in km/s,
without factors of h. Pass `units=:comoving` for comoving values or `units=:sim` for the values as stored in the
files, in the internal units of OpenGadget3 (simulation units). Pass `unitful=true` to attach the units, see the
[Quick Start](@extref CosmoReaderBase Quick-Start) of CosmoReaderBase. The tables in [Properties](@ref) list the unit
of each property.

For the conversion, the default configs assume these simulation units: masses in 1e10 M☉/h, comoving
lengths in kpc/h, and velocities in km/s. The particle velocities in the snapshots are the peculiar velocities divided
by √a. Subfind writes some quantities in physical units, and the default configs take this into account: the
velocities, radii, velocity dispersions, and angular momenta of the subhalos, and the velocity dispersions `DMEA`,
`DCRI`, and `DTOP` of the halos. The specific internal energy `U` is in physical (km/s)^2, without factors of h or a.
The conversions use the Hubble parameter in the snapshot headers.

The box of a simulation, `boxlengths(sim)` and `boxcorners(sim)`, is given in comoving units (the default) or with
`units=:sim`. Its physical size depends on the redshift, so use `boxlengths(snapshot)` for physical units. For a
non-cosmological simulation, whose redshift is 0, `units=:physical` also works for the box of the simulation.

Some units depend on the options with which OpenGadget3 was compiled:
- The magnetic field `BFLD` is read in Gauss. For simulations compiled with `MU0_UNITY`, set its units with
  `ConfigManager.set_units!` (see [Adapting the config](@ref)). In non-cosmological simulations, OpenGadget3 writes
  the field divided by h, and the default config multiplies it by h.
- With `OUTPUT_IN_FP16`, the block `Z` holds the base-10 logarithm of the metallicity as `Float16`.


## Properties

Gadget stores each quantity in a block with a short name, e.g., `POS` or `MCRI`. The particle, halo, and subhalo configs
map each block to identifiers, the `Symbol`s that you pass to the reading functions. All identifiers of a block read
the same data.
Each block has:
- a lowercase identifier, e.g., `:pos`;
- where they exist, the dataset name in the HDF5 output of OpenGadget3 and the name in the output of Arepo as used in
  IllustrisTNG, e.g., `:Coordinates`;
- further aliases;
- the block name itself, e.g., `:POS`.

The tables below list the blocks of the default configs with their identifiers, their physical units, and the row
names of blocks with several values per particle or halo. The identifiers of the spherical overdensity masses and
radii of the halos are described in [`default_halo_config`](@ref).
[`particle_properties(snapshot)`](@extref CosmoReaderBase.particle_properties),
[`halo_properties(snapshot)`](@extref CosmoReaderBase.halo_properties), and
[`subhalo_properties(snapshot)`](@extref CosmoReaderBase.subhalo_properties) list the identifiers whose blocks are in
the files of a given snapshot.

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

### Particles
```@example tables
proptable(particle_properties(config)) # hide
```

### Halos
```@example tables
proptable(halo_properties(config)) # hide
```

### Subhalos
```@example tables
proptable(subhalo_properties(config)) # hide
```

### Nodes of L-HaloTree trees
The blocks are the fields of `LHaloTreeReader.LHaloNodeData`, see [`default_tree_config`](@ref).
```@example tables
proptable(ConfigManager.properties(GadgetReader.default_tree_config()); name="Field") # hide
```


## Adapting the config

The particle, halo, and subhalo configs map identifiers to blocks and give their units. Change them with the
functions of [`ConfigManager`](@extref CosmoReaderBase.ConfigManager), e.g.,
[`add_property!`](@extref CosmoReaderBase.ConfigManager.add_property!),
[`add_identifier!`](@extref CosmoReaderBase.ConfigManager.add_identifier!),
[`set_units!`](@extref CosmoReaderBase.ConfigManager.set_units!), and
[`set_rownames!`](@extref CosmoReaderBase.ConfigManager.set_rownames!), and pass them to `GadgetSimulation`. The
config of the simulation stores copies, so later changes to your objects have no effect on it. To change the config
of an existing simulation, change its fields, e.g., `CosmoReaderBase.get_config(sim).particle_config`. The checks of
the constructor do not run for such changes.
```julia
using GadgetReader

pc = GadgetReader.default_particle_config()
# a block that the default config does not have, read in simulation units
ConfigManager.add_property!(pc, "DIVB", (nothing, nothing), :divb)
# another identifier of a block
ConfigManager.add_identifier!(pc, "TEMP", :T)
# element names of the metal masses Zs, in the order of the simulation, instead of those in metals.dat
ConfigManager.set_rownames!(pc, "Zs", (:He, :C, :Ca, :O, :N, :Ne, :Mg, :S, :Si, :Fe, :Ej))
# a simulation whose internal unit of length is Mpc/h instead of kpc/h
for block in ("POS", "HSML", "HSMS", "ACRS", "ACRB")
    ConfigManager.set_units!(pc, block, (p -> 1000 / p.h0, u"kpc"))
end
ConfigManager.set_units!(pc, "RHO", (p -> 10 * p.h0^2, u"Msun/kpc^3"))

sim = GadgetSimulation("path/to/simulation"; particle_config=pc)
```
The halo and subhalo configs have their own units, which you set in the same way, e.g., for the positions `GPOS` and
`SPOS` and the radii of the halos and subhalos.

The units of a block are a tuple `(factor, unit)`:
- `factor` converts the values in the files into comoving values in `unit`. It is `nothing` if the files already
  store the values in `unit`, or else a function of the snapshot parameters `p`, with the Hubble parameter `p.h0`
  and the redshift `p.z`.
- Blocks with the units `(nothing, nothing)` are always returned as stored in the files.

Physical values are the comoving values times a^d, where a is the scale factor and d is the distance exponent of the
block (1 for lengths, -3 for densities), an optional argument of `add_property!`.

Some blocks of the subfind output have different names depending on how OpenGadget3 was compiled. The keyword
argument `subfind_block_alternatives` of the config lists such names. If the subfind output does not have a block of
the halo or subhalo config, GadgetReader reads it under the first of its other names that the output has. The
defaults are given by [`default_subfind_block_alternatives`](@ref), e.g., the mass `MMEA`, which is `M200` with
`SO_BAR_INFO`, and the velocity dispersion `DMEA`, which is `D200`.


## Other file layouts and format 1

The keyword arguments of [`SnapshotManager`](@ref) set the prefixes of the file names and the number of digits of the
snapshot IDs. Particle files directly in the simulation directory, such as `snap_144.0`, `snap_144.1`, …, need a
snapshot manager of your own; the example in [`AbstractSnapshotManager`](@ref) shows one.

Files in format 1 are read with [`GadgetFormat1`](@ref), whose keyword arguments describe the blocks of the files:
```julia
sim = GadgetSimulation(
    "path/to/simulation";
    snapshot_manager=GadgetReader.SnapshotManager(; snapprefix="snapshot_", padding=4),
    format=GadgetFormat1(; has_bh=true),
)
```
Gadget format 1 files have no info block, so GadgetReader has to know the order of the blocks. The default info lines
follow the order of Gadget only up to the blocks that [`GadgetFormat1`](@ref) lists. Files with further blocks, such
as the black hole output of OpenGadget3, need their info lines given with `GadgetFormat1(; infolines)`. OpenGadget3
can also write format 1 files with an info block after the header; GadgetReader does not read these.


## Auxiliary files and the cache

The keyword argument `auxdir` of the config is a directory for files created for the simulation: the first indices of
[`write_first_indices`](@ref) and the Poor Man's Tree of `PoorMansTrees.jl`. It is `nothing` by default, so no such
files are used. A relative path is relative to the current working directory, and the config stores the absolute
path. If `auxdir` is set, the directory has to exist when GadgetReader reads from it, that is, when a halo is first
looked up and when the Poor Man's Tree is looked for. A mistyped path then throws an error instead of looking like a
simulation without these files. `GadgetReader.write_first_indices(sim)` creates the directory.

The objects of a simulation that are read once, such as headers, snapshots, and merger trees, are kept in memory and
removed with [`GadgetReader.clear_cache!(sim)`](@ref clear_cache!).


## Updating from GadgetReader 0.5

GadgetReader 0.6 requires CosmoReaderBase 0.5.2.

- The directory of a simulation has to exist, and the simulation holds it as an absolute path without symbolic links,
  which `CosmoReaderBase.get_dir(sim)` returns.
- The config is created from keyword arguments with defaults for OpenGadget3, `GadgetReaderConfig(; name, kwargs...)`
  or `GadgetSimulation(dir; kwargs...)`, instead of from all of its fields.
- The field `iszoom` is `centered`, which `kind=:zoom` sets, see [Kinds of simulations](@ref).
- A config belongs to the directory of its first simulation, see [Creating a simulation](@ref). A config cannot be
  created from another config; each simulation needs its own.
- The units of the time of non-cosmological simulations are the keyword argument `time_units`, not the property
  `:simulation_time` of the particle config.
- The units of non-cosmological simulations are converted with the Hubble parameter of the headers, as in
  OpenGadget3, and not with h = 1.
- GadgetReader 0.5 had no default configs. The defaults of 0.6 number the disk 2 and the bulge 3, as OpenGadget3
  does, and name the formation times of non-cosmological simulations `:t_form`. If your 0.5 config differs, pass its
  `particle_types` and `particle_config`.
- The default configs differ from configs written for 0.5 in these blocks: `:StellarHsml` reads the block `HSMS`
  and `:ChemicalSpreading` the block `ACRS`, which has the units of a length; `:GFM_Metals` and
  `:SubhaloStellarPhotometrics` are not identifiers; `NE` and `NH` have no distance exponent; and `DSUB`, `VMAX`,
  `RMAX`, `RHMS`, `SHMR`, `SPIN`, and `SANG`, with the corresponding fields of the tree config, are converted as the
  physical quantities that subfind writes, see [Units](@ref).
- `ConfigManager` and `Not` are exported by GadgetReader.
- The config holds copies of the particle types and the configs that it is given. To change them after its creation,
  change its fields, e.g., `CosmoReaderBase.get_config(sim).particle_config`, with the functions of `ConfigManager`.
  The checks of the constructor, e.g., of the formation times, do not run for such changes.
- [`LHaloTreeManager`](@ref) takes its default tree config from the halo config when the tree is first read.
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
  read from it: when a halo is first looked up, and when `has_tree(sim)` and `get_tree(sim)` look for the Poor Man's
  Tree, see [Auxiliary files and the cache](@ref).
- The files of `create_halo_subhalo_start_indices` are written by [`write_first_indices`](@ref), with the same names
  and format. If the files do not match the subfind output, looking up a halo throws an error, and you write them
  again with `write_first_indices`.
- `GadgetCache` and `clear_cache!(::GadgetCache)` are removed; [`clear_cache!`](@ref) takes the simulation.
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
