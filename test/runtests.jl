using GadgetReader
using Test
using Aqua
using CodecZlib: GzipCompressorStream
using ExplicitImports
using JET
using GadgetIO: read_header, read_subfind_header, write_header, write_block
import GadgetIO
using OffsetArrays: OffsetVector
using FilePathsBase: Path

include("mockdata.jl")

const GR = GadgetReader
const CRB = GadgetReader.CosmoReaderBase

# A new temporary directory as its real path: simulations hold their directory with symbolic links resolved, and the
# temporary directory is behind a symbolic link on macOS and has a short name on Windows.
realtempdir() = realpath(mktempdir())

const MOCK = write_mockdata(realtempdir())

# A copy of the mock data in a new directory, so that its files can be moved away.
function mock_copy(names...)
    dir = realtempdir()
    for name in names
        cp(joinpath(MOCK.dir, name), joinpath(dir, name))
    end
    return dir
end

# A snapshot manager without the padding of the snapshot IDs.
struct OtherSnapshotManager <: GR.AbstractSnapshotManager end

# A snapshot manager with the files of a `SnapshotManager` and the snapshot IDs `ids`.
struct IDsSnapshotManager{T} <: GR.AbstractSnapshotManager
    ids::T
end
GR.snapshot_ids(manager::IDsSnapshotManager, dir) = manager.ids
GR.snapbase(::IDsSnapshotManager, dir, id::Integer) = GR.snapbase(GR.SnapshotManager(), dir, id)
GR.subbase(::IDsSnapshotManager, dir, id::Integer) = GR.subbase(GR.SnapshotManager(), dir, id)

# A snapshot manager with the files of a `SnapshotManager`, whose paths are relative to the current working directory.
struct RelativeSnapshotManager <: GR.AbstractSnapshotManager end
GR.snapshot_ids(::RelativeSnapshotManager, dir) = GR.snapshot_ids(GR.SnapshotManager(), dir)
_relative(path) = isnothing(path) ? nothing : relpath(path)
GR.snapbase(::RelativeSnapshotManager, dir, id::Integer) =
    _relative(GR.snapbase(GR.SnapshotManager(), dir, id))
GR.subbase(::RelativeSnapshotManager, dir, id::Integer) = _relative(GR.subbase(GR.SnapshotManager(), dir, id))

# The masses of the dark matter particles are in the header; they are read in the testset "Masses from the header".
const TYPEPROPS = [:gas => [:id, :pos, :vel, :mass], :dm => [:id, :pos, :vel]]

# The factors from simulation units to the requested units for a snapshot at redshift `z`, for positions, velocities,
# and masses.
function mock_factors(z, units)
    a = 1 / (1 + z)
    units === :sim && return (; pos=1.0, vel=1.0, mass=1.0)
    comoving = (; pos=1 / MOCK_H0, vel=sqrt(1 + z), mass=1e10 / MOCK_H0)
    units === :comoving && return comoving
    return (; pos=comoving.pos * a, vel=comoving.vel * a, mass=comoving.mass)
end

# The keys `(snapshot ID, subhalo ID)` of a merger tree node and of its related nodes.
nodekey(::Nothing) = nothing
nodekey(node) = (get_snapshotid(node), CRB.get_id(get_subhalo(node)))

@testset "GadgetReader.jl" begin
    @testset "Code quality" begin
        Aqua.test_all(GadgetReader)
        @test check_no_stale_explicit_imports(GadgetReader) === nothing
        @test check_no_self_qualified_accesses(GadgetReader) === nothing
        if JET.JET_AVAILABLE
            JET.test_package(GadgetReader; target_modules=(GadgetReader,))
        end
    end

    @testset "CosmoReaderBase interface" begin
        cat = MOCK.catalogs[1]
        subhaloid = 16
        # the subhalo is not the first progenitor of its descendant and has progenitors
        @test MOCK.rel[MOCK.rel[(1, subhaloid)][:desc]][:firstprog] != (1, subhaloid)
        @test !isnothing(MOCK.rel[(1, subhaloid)][:firstprog])
        typeprops = [:gas => [:mass, :vel], :dm => [:vel]]
        @testset "L-HaloTree" begin
            sim = mock_simulation(MOCK.dir)
            CRB.test_interface(
                sim;
                snapshotid=1,
                typeprops,
                haloid=9,
                subhaloid,
                haloprops=[:m200, :fsub, :nsub, :len],
                subhaloprops=[:mass, :massbytype, :grnr, :len],
                nodeprops=[:pos, :m200, :len],
                fof=true,
                cuboid_kwargs=(; use_keys=false),
            )
        end
        @testset "Poor Man's Tree" begin
            sim = mock_simulation(MOCK.dir; auxdir=MOCK.pmtdir)
            @test get_tree(sim) isa GR.PoorMansTree
            CRB.test_interface(
                sim;
                snapshotid=1,
                typeprops,
                haloid=9,
                subhaloid,
                cuboid_kwargs=(; use_keys=false),
            )
        end
        @testset "Default config" begin
            # the default configs have several identifiers of the positions and IDs
            sim = GadgetSimulation(
                MOCK.dir;
                name="Default",
                mergertree_manager=GR.LHaloTreeManager(; tree_config=mock_tree_config()),
            )
            CRB.test_interface(
                sim;
                snapshotid=1,
                typeprops=[:gas => [:mass, :Coordinates, :ParticleIDs], :dm => [:vel]],
                haloid=9,
                subhaloid,
                haloprops=[:m200_crit, :fsub, :nsub, :glen, :GroupPos],
                subhaloprops=[:msub, :grnr, :slen, :smst, :SubhaloPos],
                nodeprops=[:pos],
                fof=true,
                cuboid_kwargs=(; use_keys=false),
            )
        end
    end

    @testset "Simulation" begin
        sim = mock_simulation(MOCK.dir; name="Mock simulation")
        @test CRB.get_name(sim) == "Mock simulation"
        @test isperiodic(sim)
        @test is_cosmological(sim)
        c = cosmology(sim)
        @test c.h == MOCK_H0
        @test c.Ω_m ≈ MOCK_OMEGA_0
        L = MOCK_BOXSIZE / MOCK_H0
        @test boxlengths(sim) ≈ fill(L, 3)
        @test boxlengths(sim; units=:sim) == fill(MOCK_BOXSIZE, 3)
        @test_throws "use boxlengths(snapshot) for physical units" boxlengths(sim; units=:physical)
        @test_throws "the box corners of a simulation are given in units=:sim or units=:comoving, not units=:physical; use boxcorners(snapshot)" boxcorners(
            sim;
            units=:physical,
        )
        @test boxlengths(sim; unitful=true) ≈ fill(L * u"kpc", 3)
        @test boxcorners(sim) == (zeros(3), boxlengths(sim))
        # the physical and comoving boxes of a non-cosmological simulation are the same
        isim = mock_simulation(set_mock_h0!(mock_copy("snapdir_001"), 1.0); cosmological=false)
        @test boxcorners(isim; units=:physical) == boxcorners(isim)
        @test boxlengths(isim; units=:physical) == boxlengths(isim)
        # the units are converted with the Hubble parameter of the header
        hsim = mock_simulation(set_mock_h0!(mock_copy("snapdir_001"), 0.0))
        @test_throws "the header of the first snapshot gives the Hubble parameter 0.0; the Hubble parameter has to be positive" boxlengths(
            hsim,
        )
        @test_throws "the header of snapshot 1 gives the Hubble parameter 0.0; the Hubble parameter has to be positive" read_particles(
            get_snapshot(hsim, 1),
            [:gas => [:pos]],
        )
        @test_throws "gives the Hubble parameter -0.5" boxlengths(
            mock_simulation(set_mock_h0!(mock_copy("snapdir_001"), -0.5)),
        )
        zoomsim = mock_simulation(MOCK.dir; centered=true)
        @test boxcorners(zoomsim; units=:sim) == (fill(-MOCK_BOXSIZE / 2, 3), fill(MOCK_BOXSIZE / 2, 3))
        @test boxlengths(get_snapshot(sim, 2)) ≈ fill(L / 2, 3)
        @test sprint(show, MIME"text/plain"(), sim) == "Simulation: Mock simulation"
        @test sprint(show, MIME"text/plain"(), CRB.get_config(sim)) == "Config for Mock simulation"
        @test particle_types(CRB.get_config(sim)) == [:gas, :dm]
        @test "POS" in [row.prop for row in particle_properties(CRB.get_config(sim))]
        @test "GPOS" in [row.prop for row in halo_properties(CRB.get_config(sim))]
        @test "SPOS" in [row.prop for row in subhalo_properties(CRB.get_config(sim))]

        # paths of FilePathsBase are converted to strings
        psim = GadgetSimulation(
            Path(MOCK.dir);
            auxdir=Path(MOCK.pmtdir),
            mergertree_manager=GR.PoorMansTreeManager(; dir=Path(MOCK.pmtdir)),
        )
        @test psim.dir == MOCK.dir
        @test CRB.get_name(psim) == basename(MOCK.dir)
        @test CRB.get_config(psim).auxdir == MOCK.pmtdir
        @test has_tree(psim)
        @test GadgetSimulation(GadgetReaderConfig(; name="Box"), Path(MOCK.dir)).dir == MOCK.dir

        # the directory is a normalized absolute path, relative to the current working directory
        @test GadgetSimulation(MOCK.dir * "/").dir == MOCK.dir
        @test cd(() -> GadgetSimulation(".").dir, MOCK.dir) == MOCK.dir
        @test cd(
            () -> GadgetSimulation(GadgetReaderConfig(; name="Box"), basename(MOCK.dir)).dir,
            dirname(MOCK.dir),
        ) == MOCK.dir
        sameconfig = GadgetReaderConfig(; name="Same")
        get_snapshot(GadgetSimulation(sameconfig, MOCK.dir), 1)
        @test get_snapshot(GadgetSimulation(sameconfig, MOCK.dir * "/"), 1).id == 1
        # the name is the one of the directory, also for a path that ends with a slash
        @test CRB.get_name(GadgetSimulation(MOCK.dir * "/")) == basename(MOCK.dir)
        @test CRB.get_name(cd(() -> GadgetSimulation("."), MOCK.dir)) == basename(MOCK.dir)
        # the directory has to exist
        missingdir = joinpath(MOCK.dir, "missing")
        @test_throws "the directory of the simulation, $missingdir, does not exist" GadgetSimulation(
            missingdir,
        )
        @test_throws "the directory of the simulation, $missingdir, does not exist" get_snapshot(
            GadgetSimulation(GadgetReaderConfig(; name="Missing"), missingdir),
            1,
        )
        # auxdir has to exist to be read from
        asim = mock_simulation(MOCK.dir; auxdir=missingdir)
        @test_throws "the directory auxdir of the config, $missingdir, does not exist" has_tree(
            asim,
            GR.PoorMansTreeManager(),
        )
        @test_throws "the directory auxdir of the config, $missingdir, does not exist" GR.get_haloid(
            Halo(get_snapshot(asim, 1), 0),
        )
        @test_throws "the directory auxdir of the config, $missingdir, does not exist" has_tree(asim)
        # the snapshots and particles do not need auxdir
        @test [s.id for s in snapshots(asim)] == MOCK_SNAPSHOTS
        @test !isempty(read_particles(get_snapshot(asim, 1), [:gas => [:id]])[:gas][:id])
        @test get_tree(asim; type=:lhalotree) isa GR.LHaloMergerTree
        boundconfig = GadgetReaderConfig(; name="Bound")
        GadgetSimulation(boundconfig, MOCK.dir)
        @test_throws "the config belongs to the simulation in $(MOCK.dir), so it cannot be used for the simulation in $(dirname(MOCK.dir))" GadgetSimulation(
            boundconfig,
            dirname(MOCK.dir),
        )
        # a directory reached through a symbolic link is the same simulation
        link = joinpath(realtempdir(), "link")
        symlink(MOCK.dir, link)
        @test GadgetSimulation(boundconfig, link).dir == realpath(MOCK.dir)
        # CosmoSimulation with a config of GadgetReader creates a GadgetSimulation
        @test CRB.CosmoSimulation(GadgetReaderConfig(; name="Cosmo"), MOCK.dir * "/").dir == MOCK.dir
        @test CRB.CosmoSimulation(GadgetReaderConfig(; name="Cosmo"), MOCK.dir) isa GadgetSimulation
        # paths cannot be empty
        @test_throws "the directory of the simulation cannot be an empty path" GadgetSimulation("")
        @test_throws "auxdir cannot be an empty path" GadgetReaderConfig(; name="Box", auxdir="")
        @test_throws "the directory of the merger tree cannot be an empty path" GR.LHaloTreeManager(; dir="")
        # snapshot managers can return relative paths, which are made absolute
        rsim = cd(() -> mock_simulation(MOCK.dir; snapshot_manager=RelativeSnapshotManager()), MOCK.dir)
        rs = cd(() -> get_snapshot(rsim, 1), MOCK.dir)
        @test rs.snapbase == get_snapshot(sim, 1).snapbase
        @test !isempty(read_particles(rs, [:gas => [:id]])[:gas][:id])
        @test_throws "the directory of the simulation, $missingdir, does not exist" snapshots(
            GadgetSimulation(GadgetReaderConfig(; name="Missing"), missingdir),
        )
        # the compact forms of the objects leave out their configs
        @test repr(sim) == "Simulation: Mock simulation"
        @test repr(CRB.get_config(sim)) == "Config for Mock simulation"
        @test repr(get_snapshot(sim, 1)) == "Snapshot 1 of Mock simulation"
        @test repr(get_tree(sim)) == "Merger Tree of Mock simulation"
    end

    @testset "Config" begin
        config = GadgetReaderConfig(; name="Box")
        @test config.isperiodic && !config.centered && config.is_cosmological
        @test config.format isa GadgetFormat2
        @test config.snapshot_manager == GR.SnapshotManager()
        @test config.mergertree_manager isa GR.LHaloOrPoorMansTreeManager
        @test isnothing(config.auxdir)
        @test particle_types(config) == [:gas, :dm, :stars, :bh]
        @test collect(config.subhalo_config.rownames[:smst]) == [:gas, :dm, :bound1, :bound2, :stars, :bh]

        @testset "Kinds of simulations" begin
            zoom = GadgetReaderConfig(; name="Zoom", kind=:zoom)
            @test particle_types(zoom) == [:gas, :dm, :bound1, :bound2, :stars, :bh]
            @test zoom.centered && zoom.isperiodic && zoom.is_cosmological
            isolated = GadgetReaderConfig(; name="Isolated", kind=:isolated)
            @test particle_types(isolated) == [:gas, :dm, :disk, :bulge, :stars, :bh]
            @test collect(isolated.subhalo_config.rownames[:smst]) == [:gas, :dm, :disk, :bulge, :stars, :bh]
            @test isolated.centered && !isolated.isperiodic && !isolated.is_cosmological
            # the other keyword arguments override the defaults of the kind
            @test !GadgetReaderConfig(; name="Zoom", kind=:zoom, centered=false).centered
            @test_throws "the kind of simulation has to be :cosmological, :zoom, or :isolated, but is :foo" GR.default_particle_types(
                :foo,
            )
            @test_throws "the kind of simulation has to be :cosmological, :zoom, or :isolated, but is :foo" GadgetReaderConfig(;
                name="Box",
                kind=:foo,
                particle_types=GR.default_particle_types(),
                subhalo_config=GR.default_subhalo_config(),
            )
        end

        @testset "Config copies" begin
            # the config holds copies of the particle types and of the property configs that it is given
            types = GR.default_particle_types()
            pc = GR.default_particle_config()
            hc = GR.default_halo_config()
            sc = GR.default_subhalo_config()
            copied = GadgetReaderConfig(;
                name="Copies",
                particle_types=types,
                particle_config=pc,
                halo_config=hc,
                subhalo_config=sc,
            )
            @test copied.particle_types !== types
            @test copied.particle_config !== pc
            @test copied.halo_config !== hc
            @test copied.subhalo_config !== sc
            CRB.ConfigManager.add_identifier!(pc, "TEMP", :mytemp)
            CRB.ConfigManager.add_identifier!(hc, "MTOT", :mymtot)
            CRB.ConfigManager.add_identifier!(sc, "SPOS", :myspos)
            CRB.ConfigManager.add_particle_type!(types, 6, :extra, 7)
            @test !haskey(copied.particle_config, :mytemp) && !haskey(copied.halo_config, :mymtot)
            @test !haskey(copied.subhalo_config, :myspos) && !haskey(copied.particle_types, :extra)
            # a config cannot be created from another config
            @test_throws MethodError GadgetReaderConfig(copied; name="Other")
            # the tree config of the manager and the info lines of the format are copies
            tc = mock_tree_config()
            manager = GR.LHaloTreeManager(; tree_config=tc)
            @test manager.tree_config !== tc
            CRB.ConfigManager.add_identifier!(tc, :len, :mylen)
            @test !haskey(manager.tree_config, :mylen)
            infolines = GR._get_default_infolines_format1(
                read_header(joinpath(MOCK.dir, "snapdir_001", "snap_001.0")),
                [1, 1, 0, 0, 0, 0],
                false,
                false,
                false,
            )
            format = GadgetFormat1(; infolines)
            n = length(infolines)
            pop!(infolines)
            @test length(format.infolines) == n
        end

        @testset "Halo config" begin
            # the alternatives of blocks that the halo and subhalo configs do not have are not kept
            hc = GR.default_halo_config()
            CRB.ConfigManager.delete!(hc, :mtop)
            nomtop = GadgetReaderConfig(; name="No MTOP", halo_config=hc)
            @test !haskey(nomtop.subfind_block_alternatives, "MTOP")
            @test haskey(nomtop.subfind_block_alternatives, "MMEA")
        end

        @testset "Particle type indices" begin
            types = GR.default_particle_types()
            gtypes = GR.default_particle_types()
            CRB.ConfigManager.add_particle_type!(gtypes, 7, :extra, 8)
            @test_throws "the Gadget type of the particle type :extra has to be between 0 and 5, but is 7" GadgetReaderConfig(;
                name="Box",
                particle_types=gtypes,
            )
            CRB.ConfigManager.add_particle_type!(types, 2, :disk, 4)
            @test_throws "the index of the particle type :disk has to be its Gadget type 2 plus one, but is 4" GadgetReaderConfig(;
                name="Box",
                particle_types=types,
            )
        end

        @test config.particle_config[:Coordinates] == "POS"
        @test config.halo_config[:m500_crit] == "M5CC"
        @test config.halo_config[:m200_mean] == config.halo_config[:mmea] == "MMEA"
        @test config.halo_config[:mvir] == "MTOP"
        @test config.subfind_block_alternatives == GR.default_subfind_block_alternatives()
        # the alternatives of blocks that are neither in the configs nor default blocks throw
        @test_throws "the subfind block alternatives have the block XXXX, which is not a block of the halo or subhalo config" GadgetReaderConfig(;
            name="Box",
            subfind_block_alternatives=Dict("XXXX" => ["YYYY"]),
        )
        hc = GR.default_halo_config()
        CRB.ConfigManager.delete!(hc, :mtop)
        @test !haskey(
            GadgetReaderConfig(;
                name="Box",
                halo_config=hc,
                subfind_block_alternatives=GR.default_subfind_block_alternatives(),
            ).subfind_block_alternatives,
            "MTOP",
        )
        # the blocks of the metallicity, magnetic field, shock Mach number, and halo velocity dispersions
        pc = GR.default_particle_config()
        @test pc[:Metallicity] == "Z" && pc[:GFM_Metallicity] == "Z" && pc[:z] == "Z"
        @test pc[:MagneticField] == "BFLD" && pc[:bfld] == "BFLD"
        @test pc[:MachNumber] == "MACH" && pc[:Machnumber] == "MACH" && pc[:mach] == "MACH"
        @test pc.units[:BFLD][2] == u"Gauss"
        @test pc.units[:U] == (nothing, u"km^2/s^2") && !haskey(pc.dist_exponents, :U)
        # OpenGadget3 writes the field of non-cosmological simulations divided by h
        @test pc.units[:BFLD][1]((; h0=0.7, z=1.0)) == 1 / 4
        @test pc.dist_exponents[:BFLD] == -2
        npc = GR.default_particle_config(:isolated)
        @test npc.units[:BFLD][1]((; h0=0.7, z=0.0)) == 0.7 && npc.units[:BFLD][2] == u"Gauss"
        @test npc.dist_exponents[:BFLD] == -2
        @test GR.default_particle_config(; is_cosmological=false).units[:BFLD][1]((; h0=0.5, z=0.0)) == 0.5
        # the velocity dispersion and its alternative names with SO_BAR_INFO
        alts = GR.default_subfind_block_alternatives()
        @test alts["DMEA"] == ["D200"] && alts["DTOP"] == ["DVIR"]
        @test alts["MMEA"] == ["M200"] && alts["MTOP"] == ["MVIR"]
        hc = GR.default_halo_config()
        @test hc[:Group_VelDisp_Mean200] == "DMEA" && hc[:dcri] == "DCRI" && hc[:VelDisp_TopHat200] == "DTOP"
        @test hc.units[:DMEA] == GR._PHYSVEL
        # the masses of the merger tree have the identifiers of the halo masses that they hold
        @test GR.default_tree_config()[:mmea] == :m_mean200
        tc = GR.default_tree_config(; m_mean200=:m500_mean, m_crit200=:m5cc, m_tophat=:mvir)
        @test tc[:m500_mean] == :m_mean200 && tc[:Group_M_Crit500] == :m_crit200 && tc[:mtop] == :m_tophat
        @test tc[:m_crit200] == :m_crit200
        @test_throws "the mass :foo of the field m_crit200 is not in the halo config" GR.default_tree_config(;
            m_crit200=:foo,
        )
        @test_throws "the masses of the fields m_mean200, m_crit200, and m_tophat have to be different blocks of the halo config, but are the blocks MCRI, MCRI, MTOP" GR.default_tree_config(;
            m_mean200=:mcri,
            m_crit200=:mcri,
        )
        # the masses have the identifiers and units of the halo config
        hc = GR.default_halo_config()
        CRB.ConfigManager.add_identifier!(hc, "MCRI", :mymass)
        CRB.ConfigManager.set_units!(hc, "MCRI", (nothing, u"Msun"))
        tc = GR.default_tree_config(hc)
        @test tc[:mymass] == :m_crit200 && tc.units[:m_crit200] == (nothing, u"Msun")
        @test config.subhalo_config[:SubhaloMassType] == "SMST"
        @test isnothing(config.mergertree_manager.lhalotree_manager.tree_config)
        # the directories of the managers and auxdir are relative to the current working directory
        @test cd(() -> GR.LHaloTreeManager(; dir="trees").dir, MOCK.dir) == joinpath(MOCK.dir, "trees")
        @test cd(() -> GR.PoorMansTreeManager(; dir="pmt").dir, MOCK.dir) == joinpath(MOCK.dir, "pmt")
        @test cd(() -> GadgetReaderConfig(; name="Box", auxdir="aux").auxdir, MOCK.dir) ==
              joinpath(MOCK.dir, "aux")
        @test GR.LHaloOrPoorMansTreeManager(; poormanstree_manager=GR.PoorMansTreeManager(; padding=4)).poormanstree_manager.padding ==
              4
        @test_throws "the padding of the snapshot IDs has to be positive, but is 0" GR.PoorMansTreeManager(;
            padding=0,
        )
        # each config has its own property configs
        @test GadgetReaderConfig(; name="Box").particle_config !== config.particle_config
        @test_throws UndefKeywordError GadgetReaderConfig()
        @test_throws "the particle config has to have the positions :pos" GadgetReaderConfig(;
            name="Box",
            particle_config=CRB.ConfigManager.PropertyConfig(),
        )
        @test_throws "the time units have to be a tuple of the conversion factor and the unit" GadgetReaderConfig(;
            name="Box",
            time_units=u"Gyr",
        )
        @test_throws "the conversion factor of the time units has to be nothing or a function of the parameters of a snapshot, but is 2.0" GadgetReaderConfig(;
            name="Box",
            time_units=(2.0, u"Gyr"),
        )
        @test_throws "the unit of the time units has to be a unit of time" GadgetReaderConfig(;
            name="Box",
            time_units=(p -> 1.0, u"kpc"),
        )
        @test GadgetReaderConfig(; name="Box", time_units=(nothing, u"Myr")).time_units == (nothing, u"Myr")
        # the subfind block alternatives are copied, and they map names of blocks to vectors of names
        alternatives = Dict("MCRI" => ["M2CR"])
        aconfig = GadgetReaderConfig(; name="Box", subfind_block_alternatives=alternatives)
        @test aconfig.subfind_block_alternatives == alternatives &&
              aconfig.subfind_block_alternatives !== alternatives
        @test_throws "the subfind block alternatives have to map names of blocks to vectors of names, but map \"MTOP\" to \"MVIR\"" GadgetReaderConfig(;
            name="Box",
            subfind_block_alternatives=Dict("MTOP" => "MVIR"),
        )
        # the prefixes of the snapshot manager are converted to Strings
        @test GR.SnapshotManager(; snapprefix=SubString("snap_x", 1, 5)).snapprefix === "snap_"
        # the formation times of non-cosmological simulations are times
        iconfig = GadgetReaderConfig(; name="Isolated", kind=:isolated)
        @test iconfig.particle_config[:t_form] == "AGE" && !haskey(iconfig.particle_config, :a_form)
        @test iconfig.particle_config.units[:t_form] == iconfig.time_units
        @test GadgetReaderConfig(; name="Box", is_cosmological=false).particle_config[:t_form] == "AGE"
        @test GadgetReaderConfig(; name="Box").particle_config[:a_form] == "AGE"
        @test !haskey(GadgetReaderConfig(; name="Box").particle_config, :t_form)
        # the formation times of a config with other time units are in them
        myr = (p -> 977.7922216807892 / p.h0, u"Myr")
        @test GadgetReaderConfig(; name="Isolated", kind=:isolated, time_units=myr).particle_config.units[:t_form] ==
              myr
        # the formation times have to be times in non-cosmological simulations and scale factors in cosmological ones
        @test_throws "the formation times, the block AGE, of a non-cosmological simulation are times" GadgetReaderConfig(;
            name="Isolated",
            kind=:isolated,
            particle_config=GR.default_particle_config(),
        )
        # and their unit is the one of the time units
        @test_throws "the unit of the formation times, the block AGE, of a non-cosmological simulation has to be the unit of the time units, Myr, but is Gyr" GadgetReaderConfig(;
            name="Isolated",
            kind=:isolated,
            time_units=(nothing, u"Myr"),
            particle_config=GR.default_particle_config(
                :isolated;
                is_cosmological=false,
                time_units=(nothing, u"Gyr"),
            ),
        )
        @test_throws "the formation times, the block AGE, of a cosmological simulation are scale factors without units" GadgetReaderConfig(;
            name="Box",
            particle_config=GR.default_particle_config(:isolated),
        )
        @test_throws "the unit of the time units has to be a unit of time" GR.default_particle_config(;
            time_units=(nothing, u"kpc"),
        )
        # keyword arguments of the wrong types
        @test_throws TypeError GadgetReaderConfig(; name="Box", format=:format1)
        @test_throws TypeError GadgetReaderConfig(; name="Box", isperiodic="yes")
        @test_throws TypeError GR.LHaloOrPoorMansTreeManager(; lhalotree_manager=GR.PoorMansTreeManager())
        # names and paths of the wrong types
        @test_throws "the name of the simulation has to be a string, but is :Box" GadgetReaderConfig(;
            name=:Box,
        )
        @test_throws "auxdir has to be a path, such as a string, but is :aux" GadgetReaderConfig(;
            name="Box",
            auxdir=:aux,
        )
        @test_throws "the directory of the merger tree has to be a path, such as a string, but is :trees" GR.LHaloTreeManager(;
            dir=:trees,
        )
        @test_throws "the directory of the Poor Man's Tree has to be a path, such as a string, but is :pmt" GR.PoorMansTreeManager(;
            dir=:pmt,
        )

        # the simulation with the config created from the keyword arguments
        dsim = GadgetSimulation(MOCK.dir; centered=true, particle_types=GR.default_particle_types())
        @test CRB.get_name(dsim) == basename(normpath(MOCK.dir))
        @test CRB.get_config(dsim).centered
        @test redshift(get_snapshot(dsim, 1)) == 2.0
        @test CRB.get_name(GadgetSimulation(MOCK.dir; name="Named")) == "Named"
        # subfind computes the radii, velocities, and angular momenta of the subhalos in physical units
        params = CRB.SnapParams(0.5, 1.0)
        physical(c, prop) =
            CRB.convert_sim_to(1.0, prop, c.units, params; units=:physical, propexp=c.dist_exponents)
        sc = GR.default_subhalo_config()
        @test physical(sc, :pos) == 1.0
        @test physical(sc, :vmax) == physical(sc, :vel) == physical(sc, :dsub) == 1.0
        @test physical(sc, :rhms) == physical(sc, :rmax) == physical(sc, :reff) == 2.0
        @test physical(sc, :spin) == 2.0 && physical(sc, :sang) == 1.0
        tc = GR.default_tree_config()
        @test physical(tc, :subhalf_mass) == 2.0 && physical(tc, :pos) == 1.0
        @test physical(tc, :vel) == physical(tc, :vmax) == physical(tc, :veldisp) == 1.0
        @test physical(GR.default_particle_config(), :bhmd) ≈ 10.22712165045695
        f, unit = GR.default_time_units()
        @test f((; h0=0.5, z=0.0)) == 2 * 0.9777922216807892 && unit == u"Gyr"
    end

    @testset "Snapshot manager" begin
        sim = mock_simulation(MOCK.dir)
        @testset "get_snapshot" begin
            s1 = get_snapshot(sim, 1)
            @test s1 isa GadgetSnapshot
            @test s1.snapbase == joinpath(MOCK.dir, "snapdir_001", "snap_001")
            @test s1.subbase == joinpath(MOCK.dir, "groups_001", "sub_001")
            @test has_snapdata(s1) && has_subdata(s1)
            s4 = get_snapshot(sim, 4)
            @test has_snapdata(s4) && !has_subdata(s4)
            @test_throws "snapshot 3 of Mock has no particle or subfind files" get_snapshot(sim, 3)
            # snapshots of integer IDs are cached
            @test get_snapshot(sim, Int32(1)) === s1
            @test get_snapshotid(s1) == 1
        end

        @testset "First, last, and all snapshots" begin
            @test get_first_snapshot(sim).id == 0
            @test get_first_snapshot(sim; forcesnap=true, forcesub=true).id == 0
            @test get_last_snapshot(sim).id == 4
            @test get_last_snapshot(sim; forcesnap=true).id == 4
            @test get_last_snapshot(sim; forcesub=true).id == 2
            @test get_last_snapshot(sim; forcesnap=true, forcesub=true).id == 2
            @test [s.id for s in snapshots(sim)] == MOCK_SNAPSHOTS
            @test [s.id for s in snapshots(sim; rev=true)] == reverse(MOCK_SNAPSHOTS)
            @test [s.id for s in snapshots(sim; forcesub=true)] == MOCK_SUBSNAPSHOTS
            @test [s.id for s in snapshots(sim; forcesnap=true)] == MOCK_SNAPSHOTS
            @test [s.id for s in snapshots(sim; forcesnap=true, forcesub=true)] == MOCK_SUBSNAPSHOTS
            @test nsnapshots(sim) == 4

            # directories without files, e.g., of outputs that are being written, are not snapshots
            dir = mock_copy("snapdir_000", "snapdir_001", "groups_000", "groups_001")
            mkdir(joinpath(dir, "snapdir_002"))
            mkdir(joinpath(dir, "groups_002"))
            mkdir(joinpath(dir, "groups_003"))
            esim = mock_simulation(dir)
            @test get_last_snapshot(esim).id == 1
            @test get_last_snapshot(esim; forcesnap=true, forcesub=true).id == 1
            @test [s.id for s in snapshots(esim)] == [0, 1]
            @test nsnapshots(esim) == 2
            @test isnothing(next_snapshot(get_snapshot(esim, 1)))
            # snapshots without files are not cached, so they are found once their files are written
            @test_throws "snapshot 2 of Mock has no particle or subfind files" get_snapshot(esim, 2)
            touch(joinpath(dir, "snapdir_002", "snap_002.0"))
            @test get_last_snapshot(esim).id == 2
            @test has_snapdata(get_snapshot(esim, 2))
            # snapshots with files are cached
            @test get_snapshot(esim, 1) === only(filter(s -> s.id == 1, snapshots(esim)))
            emptydir = realtempdir()
            mkdir(joinpath(emptydir, "snapdir_000"))
            @test_throws "the simulation has no snapshots with particle or subfind files" get_last_snapshot(
                mock_simulation(emptydir),
            )
        end

        @testset "Previous and next snapshots" begin
            @test next_snapshot(get_snapshot(sim, 2)).id == 4
            @test prev_snapshot(get_snapshot(sim, 4)).id == 2
            @test prev_snapshot(get_snapshot(sim, 1)).id == 0
            @test isnothing(prev_snapshot(get_snapshot(sim, 0)))
            @test isnothing(next_snapshot(get_snapshot(sim, 4)))
            @test isnothing(next_snapshot(get_snapshot(sim, 2); forcesub=true))
            @test next_snapshot(get_snapshot(sim, 1); forcesub=true).id == 2
            @test prev_snapshot(get_snapshot(sim, 4); forcesub=true).id == 2
        end

        @testset "Nearest snapshot" begin
            @test get_nearest_snapshot(sim, 1.6).id == 1
            @test get_nearest_snapshot(sim, 1.2).id == 2
            @test get_nearest_snapshot(sim, 10.0).id == 0
            @test get_nearest_snapshot(sim, -0.5).id == 4
            @test get_nearest_snapshot(sim, 0.0; forcesub=true).id == 2
            noncosmo = mock_simulation(set_mock_h0!(mock_copy("snapdir_001"), 1.0); cosmological=false)
            @test_throws "a non-cosmological simulation has no redshifts" get_nearest_snapshot(noncosmo, 1.0)
            @test redshift(get_snapshot(noncosmo, 1)) == 0
            @test_throws "the simulation is not cosmological, so it has no cosmology" cosmology(noncosmo)
        end

        @testset "Snapshot IDs of other snapshot managers" begin
            @test_throws "the snapshot IDs of the snapshot manager have to be sorted without repeated IDs, but are [2, 0, 1]" snapshots(
                mock_simulation(MOCK.dir; snapshot_manager=IDsSnapshotManager([2, 0, 1])),
            )
            @test_throws "the snapshot IDs of the snapshot manager have to be sorted without repeated IDs, but are [0, 1, 1]" get_last_snapshot(
                mock_simulation(MOCK.dir; snapshot_manager=IDsSnapshotManager([0, 1, 1])),
            )
            @test_throws "the snapshot IDs of the snapshot manager have to be a Vector{Int}, but are 0:2" snapshots(
                mock_simulation(MOCK.dir; snapshot_manager=IDsSnapshotManager(0:2)),
            )
            @test [
                s.id for
                s in snapshots(mock_simulation(MOCK.dir; snapshot_manager=IDsSnapshotManager([0, 2])))
            ] == [0, 2]
            @test_throws "the prefixes of the snapshot manager have to be strings, but one is :snap_" GR.SnapshotManager(;
                snapprefix=:snap_,
            )
        end

        @testset "Snapshot manager with prefixes" begin
            psim = mock_simulation(MOCK.dir; snapshot_manager=GR.SnapshotManager(; padding=3))
            @test get_snapshot(psim, 1).subbase == get_snapshot(sim, 1).subbase
            @test get_first_snapshot(psim).id == 0
            @test get_last_snapshot(psim; forcesub=true).id == 2
            @test [s.id for s in snapshots(psim)] == MOCK_SNAPSHOTS
            @test get_nearest_snapshot(psim, 1.6).id == 1
            @test next_snapshot(get_snapshot(psim, 2)).id == 4
            @test prev_snapshot(get_snapshot(psim, 2)).id == 1
            # a snapshot without a snapshot directory
            flatdir = realtempdir()
            cp(joinpath(MOCK.dir, "snapdir_004", "snap_004.0"), joinpath(flatdir, "snap_004"))
            flatsim = mock_simulation(flatdir)
            @test get_snapshot(flatsim, 4).snapbase == joinpath(flatdir, "snap_004")
            @test get_last_snapshot(flatsim).id == 4

            # the IDs follow the prefixes, which need not end in an underscore
            nounderscore = realtempdir()
            for (name, file) in (("snapdir002", "snap002.0"), ("groups002", "sub002.0"))
                mkdir(joinpath(nounderscore, name))
                touch(joinpath(nounderscore, name, file))
            end
            mkdir(joinpath(nounderscore, "snapdir00x"))
            snapshot_manager = GR.SnapshotManager(;
                snapdirprefix="snapdir",
                snapprefix="snap",
                subdirprefix="groups",
                subprefix="sub",
            )
            @test GR.snapshot_ids(snapshot_manager, nounderscore) == [2]
            nsim = mock_simulation(nounderscore; snapshot_manager)
            @test get_last_snapshot(nsim).snapbase == joinpath(nounderscore, "snapdir002", "snap002")
            @test get_last_snapshot(nsim).subbase == joinpath(nounderscore, "groups002", "sub002")
            @test_throws "the prefixes of the snapshot manager cannot be empty" GR.SnapshotManager(;
                snapprefix="",
            )
            @test_throws "the padding of the snapshot IDs has to be positive" GR.SnapshotManager(; padding=0)
        end

        @testset "Config used for another directory" begin
            config = CRB.get_config(mock_simulation(MOCK.dir))
            s = get_snapshot(GadgetSimulation(config, MOCK.dir), 1)
            # another simulation of the same directory uses the cache
            @test get_snapshot(GadgetSimulation(config, MOCK.dir), 1) === s
            otherdir = realtempdir()
            @test_throws "the config belongs to the simulation in $(MOCK.dir), so it cannot be used for the simulation in $otherdir; create a new config" get_snapshot(
                GadgetSimulation(config, otherdir),
                1,
            )
            @test isempty(snapshots(GadgetSimulation(GadgetReaderConfig(; name="New"), otherdir)))
        end

        @testset "Snapshot IDs with other padding" begin
            pdir = realtempdir()
            for name in ("snapdir_0002", "snapdir_003", "snap_01000", "snap_1000", "groups_5")
                mkdir(joinpath(pdir, name))
            end
            @test GR.snapshot_ids(GR.SnapshotManager(), pdir) == [3, 1000]
            @test GR.snapshot_ids(GR.SnapshotManager(; padding=4), pdir) == [2, 1000]
        end

        @testset "Directories without snapshots" begin
            emptysim = mock_simulation(realtempdir())
            @test_throws "the simulation has no snapshots with particle or subfind files" get_last_snapshot(
                emptysim,
            )
            @test_throws "the simulation has no snapshots with particle files" get_last_snapshot(
                emptysim;
                forcesnap=true,
            )
            @test_throws "the simulation has no snapshots with subfind files" get_last_snapshot(
                emptysim;
                forcesub=true,
            )
            @test_throws "the simulation has no snapshots with both particle and subfind files" get_last_snapshot(
                emptysim;
                forcesnap=true,
                forcesub=true,
            )
            @test isempty(collect(snapshots(emptysim)))
            @test_throws "the simulation has no snapshots" get_nearest_snapshot(emptysim, 1.0)
            @test_throws "the simulation has no snapshots" get_nearest_snapshot(emptysim, 1.0; forcesub=true)
            @test_throws "the simulation has no snapshots with particle or subfind files" get_first_snapshot(
                emptysim,
            )
            @test_throws "the simulation has no snapshots with particle files" get_first_snapshot(
                emptysim;
                forcesnap=true,
            )
            @test_throws "the simulation has no snapshots with subfind files" get_first_snapshot(
                emptysim;
                forcesub=true,
            )
            @test_throws "the simulation has no snapshots with both particle and subfind files" get_first_snapshot(
                emptysim;
                forcesnap=true,
                forcesub=true,
            )
        end
    end

    @testset "Snapshots" begin
        sim = mock_simulation(MOCK.dir)
        s1 = get_snapshot(sim, 1)
        @testset "== and hash" begin
            copy1 = GadgetSnapshot(sim, 1, s1.snapbase, s1.subbase)
            @test copy1 == s1
            @test hash(copy1) == hash(s1)
            @test get_snapshot(sim, 2) != s1
            @test GR.snapbase(s1) == s1.snapbase && GR.subbase(s1) == s1.subbase
            @test get_snapshot(mock_simulation(MOCK.dir), 1) != s1
            # the constructor requires the paths that the snapshot manager finds
            @test_throws "the paths of snapshot 1 of Mock are" GadgetSnapshot(sim, 1, s1.snapbase, nothing)
            @test_throws "the paths of snapshot 2 of Mock are" GadgetSnapshot(sim, 2, s1.snapbase, s1.subbase)
            @test_throws MethodError GadgetSnapshot(sim, 1.0, s1.snapbase, s1.subbase)
            @test Dict(s1 => 1)[copy1] == 1
            @test length(Set(snapshots(sim))) == 4
        end

        @testset "Redshift and time" begin
            for snap in MOCK_SNAPSHOTS
                @test redshift(get_snapshot(sim, snap)) == MOCK_REDSHIFTS[snap]
            end
            @test issorted([simulation_time(s) for s in snapshots(sim)])
            noncosmo = mock_simulation(set_mock_h0!(mock_copy("snapdir_001"), 1.0); cosmological=false)
            s = get_snapshot(noncosmo, 1)
            @test CRB.simulation_time_isolated(s; units=:sim) == 1 / 3
            # the time of a cosmological snapshot is not the one of the header
            @test_throws "the time of a snapshot of a cosmological simulation is given by its scale factor" CRB.simulation_time_isolated(
                get_snapshot(sim, 1),
            )
            # the units of non-cosmological simulations are converted with the Hubble parameter of the headers
            hs = get_snapshot(mock_simulation(MOCK.dir; cosmological=false), 1)
            @test redshift(hs) == 0
            timefactor = first(CRB.get_config(get_simulation(hs)).time_units)
            @test CRB.simulation_time_isolated(hs) ≈ timefactor(CRB.SnapParams(MOCK_H0, 0.0)) / 3
            @test boxlengths(hs) ≈ fill(MOCK_BOXSIZE / MOCK_H0, 3)
            @test simulation_time(s; units=:sim) == 1 / 3
            @test CRB.simulation_time_isolated(s; unitful=true) isa Unitful.Time
            @test contains(sprint(show, MIME"text/plain"(), s), "at t = ")
        end

        @testset "show" begin
            @test sprint(show, MIME"text/plain"(), s1) ==
                  "Snapshot 1 of Mock at z = 2.0\n available: particle and subfind data"
            @test endswith(sprint(show, MIME"text/plain"(), get_snapshot(sim, 4)), "available: particle data")
            subonly = get_snapshot(mock_simulation(mock_copy("groups_001")), 1)
            @test endswith(sprint(show, MIME"text/plain"(), subonly), "available: subfind data")
        end

        @testset "Properties" begin
            props = particle_properties(s1)
            @test issetequal([row.prop for row in props if row.available], ["POS", "VEL", "ID", "MASS"])
            @test all(row -> row.available, props)
            @test all(row -> row.available, halo_properties(s1))
            @test all(row -> row.available, subhalo_properties(s1))
            s4 = get_snapshot(sim, 4)
            @test !any(row -> row.available, halo_properties(s4))
            @test !any(row -> row.available, subhalo_properties(s4))
            @test !any(row -> row.available, particle_properties(GadgetSnapshot(sim, 3, nothing, nothing)))
            # the masses in the header of a snapshot without the block MASS
            mdir = realtempdir()
            Logging.with_logger(Logging.NullLogger()) do
                return write_mock_partly_empty_snapshot(mdir)
            end
            ms = get_snapshot(GadgetSimulation(mdir; name="Empty"), 0)
            @test "MASS" in [row.prop for row in particle_properties(ms) if row.available]
            @test haskey(read_particles(ms, :dm)[:dm], :mass)
        end
    end

    @testset "Headers" begin
        sim = mock_simulation(MOCK.dir)
        s1 = get_snapshot(sim, 1)
        h = read_header(s1)
        @test h.z == 2.0
        @test h.num_files == MOCK_NSNAPFILES
        @test h.nall[1] == length(MOCK.catalogs[1].gas.id)
        @test h.massarr[2] == MOCK_DM_MASS
        sh = read_subfind_header(s1)
        @test sh.num_files == MOCK_NSUBFILES
        @test sh.tothalos == MOCK.catalogs[1].nhalos
        @test sh.totsubhalos == MOCK.catalogs[1].nsubhalos
        @test read_subfind_header(s1) === sh
        # the header of a snapshot without particle data is the one of the subfind output
        subonly = get_snapshot(mock_simulation(mock_copy("groups_001")), 1)
        @test read_header(subonly).num_files == MOCK_NSUBFILES
        @test read_header(get_snapshot(sim, 4)).z == 0.0
        @test_throws "snapshot 3 of Mock has no particle or subfind files" read_header(
            GadgetSnapshot(sim, 3, nothing, nothing),
        )
        @test_throws "snapshot 4 has no subfind output" read_subfind_header(get_snapshot(sim, 4))
        @test_throws "snapshot 3 has no subfind output" read_subfind_header(
            GadgetSnapshot(sim, 3, nothing, nothing),
        )
    end

    @testset "Particles" begin
        sim = mock_simulation(MOCK.dir)
        @testset "read_particles of snapshot $snap" for snap in (1, 4)
            s = get_snapshot(sim, snap)
            cat = MOCK.catalogs[snap]
            for (units, unitful) in ((:sim, false), (:physical, false), (:comoving, false), (:physical, true))
                pc = read_particles(s, TYPEPROPS; units, unitful)
                @test CRB.get_units(pc) == (; units, unitful)
                f = mock_factors(cat.z, units)
                lengthunit = unitful ? u"kpc" : 1
                velunit = unitful ? u"km/s" : 1
                massunit = unitful ? u"Msun" : 1
                for (type, p) in ((:gas, mock_file_order(cat.gas)), (:dm, mock_file_order(cat.dm)))
                    @test pc[type][:id] == p.id
                    @test pc[type][:pos] ≈ p.pos .* f.pos .* lengthunit
                    @test pc[type][:vel] ≈ p.vel .* f.vel .* velunit
                end
                @test pc[:gas][:mass] ≈ mock_file_order(cat.gas).mass .* f.mass .* massunit
            end
        end

        s = get_snapshot(sim, 1)
        cat = MOCK.catalogs[1]
        @testset "Subfiles" begin
            gas = mock_file_order(cat.gas)
            ngas0 = length(mock_snapfile_indices(length(cat.gas.id), 0))
            @test read_particles(s, [:gas => [:id]]; files=1)[:gas][:id] == gas.id[1:ngas0]
            @test read_particles(s, [:gas => [:id]]; files=[1])[:gas][:id] == gas.id[(ngas0 + 1):end]
            @test read_particles(s, [:gas => [:id]]; files=Set([1]))[:gas][:id] == gas.id[(ngas0 + 1):end]
            @test read_particles(s, [:gas => [:id]]; files=Set([0, 1]))[:gas][:id] ==
                  read_particles(s, [:gas => [:id]]; files=[0, 1])[:gas][:id]
            @test_throws "the keyword argument `files` has to be an integer or a collection of integers" read_particles(
                s,
                [:gas => [:id]];
                files=true,
            )
            @test_throws "the keyword argument `files` has to be an integer or a collection of integers" read_particles(
                s,
                [:gas => [:id]];
                files=[1.0],
            )
            @test_throws "the keyword argument `files` has to be an integer or a collection of integers" read_particles(
                s,
                [:gas => [:id]];
                files=[true],
            )
            # verbose logs the blocks as they are read
            @test_logs (:info, "Reading block ID of :gas from snap_001") read_particles(
                s,
                [:gas => [:id]];
                verbose=true,
            )
            @test_logs (:info, "Reading block ID of :gas from snap_001.1") read_particles(
                s,
                [:gas => [:id]];
                files=[1],
                verbose=true,
            )
            @test_logs read_particles(s, [:gas => [:id]])
            pc = read_particles(s, TYPEPROPS; files=5, units=:sim)
            @test pc[:gas][:id] == gas.id
            @test pc[:gas][:pos] == gas.pos
            @test pc[:dm][:id] == mock_file_order(cat.dm).id
            # properties with row names
            config = mock_config()
            CRB.ConfigManager.set_rownames!(config.particle_config, "POS", (:x, :y, :z))
            rs = get_snapshot(GadgetSimulation(config, MOCK.dir), 1)
            rpos = read_particles(rs, [:gas => [:pos]]; files=MOCK_NSNAPFILES, units=:sim)[:gas][:pos]
            @test rpos isa GR.NamedRowArrays.NamedRowArray
            @test rpos == read_particles(rs, [:gas => [:pos]]; units=:sim)[:gas][:pos]
            @test_throws "the keyword argument `files` selects no files of snapshot 1" read_particles(
                s,
                TYPEPROPS;
                files=0,
            )
            @test_throws "the keyword argument `files` selects no files of snapshot 1" read_particles(
                s,
                TYPEPROPS;
                files=UInt(0),
            )
            @test read_particles(s, TYPEPROPS; files=UInt(2), units=:sim)[:gas][:id] ==
                  read_particles(s, TYPEPROPS; files=2, units=:sim)[:gas][:id]
            @test_throws "the keyword argument `files` selects no files" read_particles(
                s,
                TYPEPROPS;
                files=Int[],
            )
            @test_throws "the keyword argument `files` selects a file more than once: [0, 0]" read_particles(
                s,
                TYPEPROPS;
                files=[0, 0],
            )
            @test_throws "the keyword argument `files` selects the files [1, 5], but snapshot 1 has the files 0 to 1" read_particles(
                s,
                TYPEPROPS;
                files=[1, 5],
            )
        end

        @testset "Masses from the header" begin
            for (units, unitful) in ((:sim, false), (:physical, true))
                f = mock_factors(cat.z, units)
                massunit = unitful ? u"Msun" : 1
                pc = read_particles(s, [:dm => [:id, :mass]]; units, unitful)
                @test pc[:dm][:mass] isa GR.FillArrays.Fill
                # isapprox of a Fill of quantities fails in FillArrays
                @test collect(pc[:dm][:mass]) ≈ fill(MOCK_DM_MASS * f.mass * massunit, length(cat.dm.id))
            end
            pc = read_particles(s, [:dm => [:id, :mass]], UInt32[1_000_001, 1_000_002])
            @test pc[:dm][:mass] ≈ fill(MOCK_DM_MASS * 1e10 / MOCK_H0, 2)
            pc = read_particles(s, [:dm => [:id, :mass]]; files=1)
            @test pc[:dm][:mass] ≈
                  fill(MOCK_DM_MASS * 1e10 / MOCK_H0, length(mock_snapfile_indices(length(cat.dm.id), 0)))
            # the mass alone, as the only requested property
            n = length(cat.dm.id)
            @test read_particles(s, [:dm => [:mass]]; units=:sim)[:dm][:mass] ≈ fill(MOCK_DM_MASS, n)
            @test read_particles(s, [:dm => [:mass]]; units=:sim, files=1)[:dm][:mass] ≈
                  fill(MOCK_DM_MASS, length(mock_snapfile_indices(n, 0)))
            # the masses of several files stay a Fill
            allfiles = read_particles(s, [:dm => [:mass]]; units=:sim, files=MOCK_NSNAPFILES)[:dm][:mass]
            @test allfiles isa GR.FillArrays.Fill
            @test collect(allfiles) == fill(MOCK_DM_MASS, n)
            @test read_particles(s, [:dm => [:mass]], UInt32[1_000_001, 1_000_002]; units=:sim)[:dm][:mass] ≈
                  fill(MOCK_DM_MASS, 2)
            box = fill(MOCK_BOXSIZE, 3)
            pc = CRB.read_particles_in_cuboid(s, [:dm => [:mass]], zero(box), box; units=:sim, use_keys=false)
            @test pc[:dm][:mass] ≈ fill(MOCK_DM_MASS, n)
        end

        @testset "Particles by ID" begin
            ids = UInt32[1_000_005, 7, 3, 1_000_001]
            pc = read_particles(s, TYPEPROPS, ids; units=:sim)
            @test issetequal(pc[:gas][:id], [7, 3])
            @test issetequal(pc[:dm][:id], [1_000_005, 1_000_001])
            for (type, p) in ((:gas, cat.gas), (:dm, cat.dm))
                for (j, id) in pairs(pc[type][:id])
                    k = findfirst(==(id), p.id)
                    @test pc[type][:pos][:, j] == p.pos[:, k]
                end
            end
            @test pc[:gas][:mass] == cat.gas.mass[[findfirst(==(id), cat.gas.id) for id in pc[:gas][:id]]]
            # IDs in other vectors than `Vector`
            @test read_particles(s, [:gas => [:id]], 3:7)[:gas][:id] ==
                  read_particles(s, [:gas => [:id]], collect(3:7))[:gas][:id]
            @test read_particles(s, [:gas => [:id]], OffsetVector([3, 7], 0:1))[:gas][:id] ==
                  read_particles(s, [:gas => [:id]], [3, 7])[:gas][:id]
            # each particle is read once, in the order of the files, however often and in which order its ID is given
            for ids in ([7, 3, 7], [3, 7, 7], [7, 7, 3, 3])
                @test read_particles(s, [:gas => [:id]], ids)[:gas][:id] ==
                      filter(in([3, 7]), mock_file_order(cat.gas).id)
            end
        end

        @testset "Particles in a cuboid" begin
            f = mock_factors(cat.z, :physical)
            lower, upper = [40.0, 230.0, 140.0], [200.0, 300.0, 210.0]
            insidecuboid(pos) = all(lower .<= pos .* f.pos .<= upper)
            expected = cat.gas.id[[insidecuboid(cat.gas.pos[:, i]) for i in eachindex(cat.gas.id)]]
            @test !isempty(expected)
            # without key files, the particles are selected by their positions
            pc = @test_logs CRB.read_particles_in_cuboid(s, TYPEPROPS, lower, upper)
            @test issetequal(pc[:gas][:id], expected)
            @test_throws "snapshot 1 does not have the key files snap_001.0.key and snap_001.key.index, which use_keys=true requires" CRB.read_particles_in_cuboid(
                s,
                TYPEPROPS,
                lower,
                upper;
                use_keys=true,
            )
            @test_throws DimensionMismatch(
                "the corners of the cuboid have to have 3 coordinates, but have 2 and 3",
            ) CRB.read_particles_in_cuboid(s, TYPEPROPS, lower[1:2], upper)
            @test_throws ArgumentError CRB.read_particles_in_cuboid(
                s,
                TYPEPROPS,
                OffsetVector(lower, 0:2),
                upper,
            )

            # the positions under another identifier select and shift the particles
            config = mock_config()
            CRB.ConfigManager.add_identifier!(config.particle_config, "POS", :Coordinates)
            isim = GadgetSimulation(config, MOCK.dir)
            is = get_snapshot(isim, 1)
            @test issetequal(CRB.property_identifiers(is, :pos), [:pos, :Coordinates])
            @test CRB.property_identifiers(is, :foo) == [:foo]
            @test CRB.property_identifiers(is, :pos, Halo) == [:pos]
            CRB.ConfigManager.add_identifier!(config.halo_config, "GPOS", :GroupPos)
            CRB.ConfigManager.add_identifier!(config.subhalo_config, "SPOS", :SubhaloPos)
            @test issetequal(CRB.property_identifiers(is, :pos, Halo), [:pos, :GroupPos])
            @test issetequal(CRB.property_identifiers(is, :pos, Subhalo), [:pos, :SubhaloPos])
            ipc = read_particles(
                is,
                [:gas => [:Coordinates, :id]],
                CosmoCuboid(lower, upper);
                shift_to_center=true,
            )
            @test issetequal(ipc[:gas][:id], expected)
            @test all(abs.(ipc[:gas][:Coordinates]) .<= (upper .- lower) ./ 2 .+ 1e-6)
            pc =
                CRB.read_particles_in_cuboid(s, TYPEPROPS, lower, upper; use_keys=false, shift_to_center=true)
            @test all(abs.(pc[:gas][:pos]) .<= (upper .- lower) ./ 2)

            # cuboids across the border of the periodic box, with the positions wrapped around the cuboid
            L = MOCK_BOXSIZE * f.pos
            image = [L, 0.0, 0.0]
            pc = CRB.read_particles_in_cuboid(s, TYPEPROPS, lower .+ image, upper .+ image; use_keys=false)
            @test issetequal(pc[:gas][:id], expected)
            @test all(lower[1] + L - 1e-3 .<= pc[:gas][:pos][1, :] .<= upper[1] + L + 1e-3)
            lower2, upper2 = [-50.0, 0.0, 0.0], [40.0, L, L]
            insidewrapped(pos) = all(mod.(pos .* f.pos .- lower2, L) .<= upper2 .- lower2)
            expected2 = cat.gas.id[[insidewrapped(cat.gas.pos[:, i]) for i in eachindex(cat.gas.id)]]
            @test any(<(L / 2), cat.gas.pos[1, indexin(expected2, cat.gas.id)] .* f.pos) &&
                  any(>(L / 2), cat.gas.pos[1, indexin(expected2, cat.gas.id)] .* f.pos)
            pc = CRB.read_particles_in_cuboid(s, TYPEPROPS, lower2, upper2; use_keys=false)
            @test issetequal(pc[:gas][:id], expected2)
            @test all(lower2[1] - 1e-3 .<= pc[:gas][:pos][1, :] .<= upper2[1] + 1e-3)

            # in a box that is not periodic, the positions are shifted to the center without wrapping
            nsim = GadgetSimulation(mock_config(; isperiodic=false), MOCK.dir)
            ns = get_snapshot(nsim, 1)
            pc = CRB.read_particles_in_cuboid(
                ns,
                TYPEPROPS,
                lower,
                upper;
                use_keys=false,
                shift_to_center=true,
            )
            @test issetequal(pc[:gas][:id], expected)
            for (j, id) in pairs(pc[:gas][:id])
                k = findfirst(==(id), cat.gas.id)
                @test pc[:gas][:pos][:, j] ≈ cat.gas.pos[:, k] .* f.pos .- (lower .+ upper) ./ 2
            end
        end

        @testset "Particles in a cuboid with key files" begin
            dir = realtempdir()
            keyed = Logging.with_logger(Logging.NullLogger()) do
                return write_mock_keyed_snapshot(dir)
            end
            ksim = mock_simulation(dir; centered=true)
            ks = get_snapshot(ksim, 0)
            # the cuboid is in the cell from -L/2 to -L/4 in x and from -L/4 to 0 in y and z, whose particles are read
            L = MOCK_BOXSIZE
            lower, upper = [-0.48L, -0.24L, -0.24L], [-0.27L, -0.01L, -0.01L]
            incell(pos) = -L / 2 <= pos[1] < -L / 4 && all(-L / 4 .<= pos[2:3] .< 0)
            expected = keyed.ids[[incell(keyed.pos[:, i]) for i in eachindex(keyed.ids)]]
            @test !isempty(expected)
            for use_keys in (nothing, true)
                pc = CRB.read_particles_in_cuboid(
                    ks,
                    [:gas => [:id, :pos]],
                    lower,
                    upper;
                    units=:sim,
                    use_keys,
                )
                @test issetequal(pc[:gas][:id], expected)
            end
            # without the key files, only the particles in the cuboid are read
            insidecuboid(pos) = all(lower .<= pos .<= upper)
            exact = keyed.ids[[insidecuboid(keyed.pos[:, i]) for i in eachindex(keyed.ids)]]
            pc = CRB.read_particles_in_cuboid(ks, [:gas => [:id]], lower, upper; units=:sim, use_keys=false)
            @test issetequal(pc[:gas][:id], exact)
            # without the index file, the key files are not used
            rm(string(ks.snapbase, ".key.index"))
            pc = CRB.read_particles_in_cuboid(ks, [:gas => [:id]], lower, upper; units=:sim)
            @test issetequal(pc[:gas][:id], exact)
            @test_throws "snapshot 0 does not have the key files snap_000.0.key and snap_000.key.index" CRB.read_particles_in_cuboid(
                ks,
                [:gas => [:id]],
                lower,
                upper;
                units=:sim,
                use_keys=true,
            )
        end

        @testset "Particles in a cuboid with integer corners and key files" begin
            dir = realtempdir()
            Logging.with_logger(Logging.NullLogger()) do
                return write_mock_keyed_snapshot(dir)
            end
            # half the box length is not an integer
            for i in 0:1
                f = joinpath(dir, "snapdir_000", "snap_000.$i")
                h = read_header(f)
                h.boxsize = 999.0
                open(io -> write_header(io, h), f, "r+")
            end
            ks = get_snapshot(mock_simulation(dir; centered=true), 0)
            kwargs = (; units=:sim, use_keys=true)
            fl = CRB.read_particles_in_cuboid(ks, [:gas => [:id]], fill(-100.0, 3), fill(100.0, 3); kwargs...)
            it = CRB.read_particles_in_cuboid(ks, [:gas => [:id]], fill(-100, 3), fill(100, 3); kwargs...)
            @test issetequal(it[:gas][:id], fl[:gas][:id])
            @test !isempty(fl[:gas][:id])
        end

        @testset "Particle types without particles" begin
            dir = realtempdir()
            Logging.with_logger(Logging.NullLogger()) do
                return write_mock_partly_empty_snapshot(dir)
            end
            es = get_snapshot(GadgetSimulation(dir; name="Empty"), 0)
            # the stars have no particles in the snapshot, the gas has none in the second file
            pc = read_particles(es, [:stars => [:id, :pos], :gas => [:id]])
            @test pc[:stars][:id] == UInt32[]
            @test size(pc[:stars][:pos]) == (3, 0)
            @test pc[:gas][:id] == 1:3
            @test read_particles(es, [:gas => [:id]]; files=[1])[:gas][:id] == UInt32[]
            @test read_particles(es, [:gas => [:id]]; files=2)[:gas][:id] == 1:3
            @test sort(read_particles(es, [:gas => [:id], :dm => [:id]], [2, 6, 3])[:dm][:id]) == [6]
            @test sort(read_particles(es, [:gas => [:id]], [3, 6, 1])[:gas][:id]) == [1, 3]
            @test isempty(read_particles(es, [:stars => [:id]], [1])[:stars][:id])
            box = boxlengths(es; units=:sim)
            pc = CRB.read_particles_in_cuboid(es, [:stars => [:pos]], zero(box), box; units=:sim)
            @test size(pc[:stars][:pos]) == (3, 0)
            # blocks that the files do not have for types without particles are empty
            @test read_particles(es, [:stars => [:a_form]]; units=:sim)[:stars][:a_form] == Float32[]
            @test size(read_particles(es, [:bh => [:pos, :bhma]]; units=:sim)[:bh][:pos]) == (3, 0)
            # the integer blocks of OpenGadget3 are integers, and the block MACH is known
            @test read_particles(es, [:bh => [:bhpc]]; units=:sim)[:bh][:bhpc] isa Vector{UInt32}
            @test read_particles(es, [:bh => [:tngb]]; units=:sim)[:bh][:tngb] isa Vector{UInt32}
            @test read_particles(es, [:bh => [:mach]]; units=:sim)[:bh][:mach] isa Vector{Float32}
            # the masses of a type without particles are empty also without the block MASS
            @test read_particles(es, [:stars => [:mass]]; units=:sim)[:stars][:mass] == Float32[]
            pc = CRB.read_particles_in_cuboid(es, [:stars => [:mass]], zero(box), box; units=:sim)
            @test pc[:stars][:mass] == Float32[]

            # the empty blocks of a type without particles in Gadget format 2 have the shapes of the files that have them
            zdir = realtempdir()
            Logging.with_logger(Logging.NullLogger()) do
                return write_mock_perfile_info_snapshot(zdir; files=([0, 2, 0, 0, 0, 0], [0, 2, 0, 0, 2, 0]))
            end
            zs = get_snapshot(GadgetSimulation(zdir; name="Zs"), 0)
            @test size(read_particles(zs, [:gas => [:zs]]; units=:sim)[:gas][:zs]) == (11, 0)
            @test size(read_particles(zs, [:gas => [:zs]], [201]; units=:sim)[:gas][:zs]) == (11, 0)
            zbox = boxlengths(zs; units=:sim)
            pc = CRB.read_particles_in_cuboid(zs, [:gas => [:zs]], zero(zbox), zbox; units=:sim)
            @test size(pc[:gas][:zs]) == (11, 0)
            elements = [:He, :C, :Ca, :O, :N, :Ne, :Mg, :S, :Si, :Fe, :Ej]
            write(joinpath(zdir, "metals.dat"), join(["$e 0.01" for e in [elements; :H]], "\n") * "\n")
            zs = get_snapshot(GadgetSimulation(zdir; name="Zs names"), 0)
            gaszs = read_particles(zs, [:gas => [:zs]]; units=:sim)[:gas][:zs]
            @test size(gaszs) == (11, 0)
            @test size(gaszs[:Fe, :]) == (0,)

            # the empty blocks in Gadget format 1 have the element types and numbers of values of the given info lines
            f1dir = realtempdir()
            ng, nd = 3, 2
            h = _mock_header(
                0.0,
                [ng, nd, 0, 0, 0, 0],
                [ng, nd, 0, 0, 0, 0],
                1,
                [0, MOCK_DM_MASS, 0, 0, 0, 0],
            )
            Logging.with_logger(Logging.NullLogger()) do
                open(joinpath(f1dir, "snap_000"), "w") do f
                    write_header(f, h; snap_format=1)
                    write_block(f, rand(Float32, 3, ng + nd); snap_format=1)
                    write_block(f, UInt32.(1:(ng + nd)); snap_format=1)
                    write_block(f, ones(Float32, ng); snap_format=1)
                    write_block(f, ones(Float32, 11, ng); snap_format=1)
                end
            end
            infolines = [
                InfoLine("POS", Float32, Int32(3), Int32[1, 1, 1, 1, 1, 1]),
                InfoLine("ID", UInt32, Int32(1), Int32[1, 1, 1, 1, 1, 1]),
                InfoLine("MASS", Float32, Int32(1), Int32[1, 0, 0, 0, 1, 1]),
                InfoLine("Zs", Float32, Int32(11), Int32[1, 0, 0, 0, 1, 0]),
                InfoLine("BHMA", Float64, Int32(1), Int32[0, 0, 0, 0, 0, 1]),
                InfoLine("BHPC", Int64, Int32(1), Int32[0, 0, 0, 0, 0, 1]),
                InfoLine("SPEC", Float32, Int32(4), Int32[0, 0, 0, 0, 1, 0]),
            ]
            pconfig = GR.default_particle_config()
            CRB.ConfigManager.add_property!(pconfig, "SPEC", (nothing, nothing), :spec)
            f1 = get_snapshot(
                GadgetSimulation(
                    f1dir;
                    name="F1",
                    format=GadgetFormat1(; infolines),
                    particle_config=pconfig,
                ),
                0,
            )
            pc = read_particles(f1, [:bh => [:bhma, :bhpc], :stars => [:spec, :zs]]; units=:sim)
            @test pc[:bh][:bhma] isa Vector{Float64} && isempty(pc[:bh][:bhma])
            @test pc[:bh][:bhpc] isa Vector{Int64} && isempty(pc[:bh][:bhpc])
            @test pc[:stars][:spec] isa Matrix{Float32} && size(pc[:stars][:spec]) == (4, 0)
            @test size(pc[:stars][:zs]) == (11, 0)
            pc = read_particles(f1, [:bh => [:bhma, :bhpc], :stars => [:spec]], [1, 2]; units=:sim)
            @test pc[:bh][:bhma] isa Vector{Float64} && pc[:bh][:bhpc] isa Vector{Int64}
            @test size(pc[:stars][:spec]) == (4, 0)
        end

        @testset "Info blocks of each file" begin
            dir = realtempdir()
            Logging.with_logger(Logging.NullLogger()) do
                return write_mock_perfile_info_snapshot(dir)
            end
            ps = get_snapshot(GadgetSimulation(dir; name="Per file"), 0)
            # the stars are only in the second file, whose info block has their blocks
            pc = read_particles(ps, [:stars => [:id, :pos, :mass, :a_form]]; units=:sim)
            @test pc[:stars][:id] == [205, 206] && size(pc[:stars][:pos]) == (3, 2)
            @test pc[:stars][:mass] == [1, 1] && pc[:stars][:a_form] == [0.5, 0.5]
            @test read_particles(ps, [:stars => [:id]]; files=[1])[:stars][:id] == [205, 206]
            @test issetequal(keys(read_particles(ps, :stars)[:stars]), [:pos, :id, :mass, :a_form, :zs])
            @test "AGE" in [row.prop for row in particle_properties(ps) if row.available]
            @test read_particles(ps, [:stars => [:id, :mass]], [206, 101]; units=:sim)[:stars][:id] == [206]
            box = boxlengths(ps; units=:sim)
            pc = CRB.read_particles_in_cuboid(ps, [:stars => [:id]], zero(box), box; units=:sim)
            @test sort(pc[:stars][:id]) == [205, 206]
            # the names of the elements of the metals are the ones of metals.dat, without the last one, hydrogen, and are
            # set in the particle config when the simulation is created
            @test !(read_particles(ps, [:stars => [:zs]])[:stars][:zs] isa GR.NamedRowArrays.NamedRowArray)
            @test !haskey(CRB.get_config(CRB.get_simulation(ps)).particle_config.rownames, :zs)
            elements = [:He, :C, :Ca, :O, :N, :Ne, :Mg, :S, :Si, :Fe, :Ej]
            write(
                joinpath(dir, "metals.dat"),
                join(["$e 0.01" for e in [elements; :H]], "\n") * "\n\nfurther text\n",
            )
            msim = GadgetSimulation(dir; name="Metals")
            @test CRB.get_config(msim).particle_config.rownames[:zs] == Tuple(elements)
            mps = get_snapshot(msim, 0)
            zs = read_particles(mps, [:stars => [:zs]]; units=:sim)[:stars][:zs]
            @test zs isa GR.NamedRowArrays.NamedRowArray && collect(zs.rownames) == elements
            @test zs[:Fe, :] == ones(2)
            @test only(row.rownames for row in particle_properties(msim) if row.prop == "Zs") ==
                  Tuple(elements)
            @test only(row.rownames for row in particle_properties(mps) if row.prop == "Zs") ==
                  Tuple(elements)
            # a simulation in another directory has its own config, which takes the names from its metals.dat
            otherdir = realtempdir()
            Logging.with_logger(Logging.NullLogger()) do
                return write_mock_perfile_info_snapshot(otherdir)
            end
            nosim = GadgetSimulation(otherdir; name="No metals")
            @test !haskey(CRB.get_config(nosim).particle_config.rownames, :zs)
            write(
                joinpath(otherdir, "metals.dat"),
                join(["$e 0.01" for e in [reverse(elements); :H]], "\n") * "\n",
            )
            othersim = GadgetSimulation(otherdir; name="Other")
            @test CRB.get_config(othersim).particle_config.rownames[:zs] == Tuple(reverse(elements))
            # the first config keeps its names
            @test CRB.get_config(msim).particle_config.rownames[:zs] == Tuple(elements)
            # the row names of the config are taken instead
            pconfig = GR.default_particle_config()
            CRB.ConfigManager.set_rownames!(pconfig, "Zs", Tuple(Symbol.("E", 1:11)))
            rsim = GadgetSimulation(dir; name="Rows", particle_config=pconfig)
            rzs = read_particles(get_snapshot(rsim, 0), [:stars => [:zs]])
            @test rzs[:stars][:zs].rownames[1] == :E1
            @test CRB.get_config(rsim).particle_config.rownames[:zs][1] == :E1
            # the particle config that is passed to a config is not changed
            pcopy = GR.default_particle_config()
            GadgetSimulation(dir; name="Copy", particle_config=pcopy)
            @test !haskey(pcopy.rownames, :zs)
            # metals.dat has to have the elements of the block
            write(joinpath(dir, "metals.dat"), "He 0.1\nH 0.7\n")
            @test_throws "has 2 lines, but the block Zs has 11 values per particle; to read the block Zs without the names in this file, give its row names in the particle config" GadgetSimulation(
                dir;
                name="Few metals",
            )
            write(joinpath(dir, "metals.dat"), join(["He 0.1"; fill("1 0.1", 11)], "\n"))
            @test_throws "line 2 of metals.dat does not start with the name of an element" GadgetSimulation(
                dir;
                name="No element",
            )
            # a line with leading whitespace has no element
            write(joinpath(dir, "metals.dat"), join(["He 0.1"; fill(" C 0.1", 11)], "\n"))
            @test_throws "line 2 of metals.dat does not start with the name of an element" GadgetSimulation(
                dir;
                name="Indented",
            )
            write(joinpath(dir, "metals.dat"), join(fill("He 0.1", 12), "\n"))
            @test_throws "the same element more than once" GadgetSimulation(dir; name="Same element")
            # a config whose simulation could not be created can be used again once the file is right
            failing = GadgetReaderConfig(; name="Failing")
            @test_throws ArgumentError GadgetSimulation(failing, dir)
            @test isnothing(failing.cache.dir)
            @test isempty(failing.cache.snapshots) && isempty(failing.cache.headers)
            @test isempty(failing.cache.infolines) && isempty(failing.cache.typeinfolines)
            rm(joinpath(dir, "metals.dat"))
            @test !haskey(CRB.get_config(GadgetSimulation(failing, dir)).particle_config.rownames, :zs)
            # tasks that use the same config at the same time all see the names of the elements
            write(joinpath(dir, "metals.dat"), join(["$e 0.01" for e in [elements; :H]], "\n") * "\n")
            shared = GadgetReaderConfig(; name="Shared")
            names = fetch.([Threads.@spawn(begin
                GadgetSimulation(shared, dir)
                get(shared.particle_config.rownames, :zs, nothing)
            end) for _ in 1:8])
            @test all(==(Tuple(elements)), names)
            rm(joinpath(dir, "metals.dat"))
            # a gzip-compressed metals.dat.gz is read like metals.dat, which is used if both exist
            write_gz(file, text) = open(io -> write(io, text), GzipCompressorStream, file, "w")
            gzelements = [:He, :C, :Ca, :O, :N, :Ne, :Mg, :S, :Si, :Fe, :Zn]
            write_gz(joinpath(dir, "metals.dat.gz"), join(["$e 0.01" for e in [gzelements; :H]], "\n") * "\n")
            gzsim = GadgetSimulation(dir; name="Gzip metals")
            @test CRB.get_config(gzsim).particle_config.rownames[:zs] == Tuple(gzelements)
            gzs = read_particles(get_snapshot(gzsim, 0), [:stars => [:zs]]; units=:sim)[:stars][:zs]
            @test collect(gzs.rownames) == gzelements
            write(joinpath(dir, "metals.dat"), join(["$e 0.01" for e in [elements; :H]], "\n") * "\n")
            bothsim = GadgetSimulation(dir; name="Both metals")
            @test CRB.get_config(bothsim).particle_config.rownames[:zs] == Tuple(elements)
            rm(joinpath(dir, "metals.dat"))
            write_gz(joinpath(dir, "metals.dat.gz"), "He 0.1\nH 0.7\n")
            @test_throws "metals.dat.gz in the directory of the simulation has 2 lines, but the block Zs has 11" GadgetSimulation(
                dir;
                name="Few gzip metals",
            )
            rm(joinpath(dir, "metals.dat.gz"))
            # only the last snapshot with particle files gives the number of values per particle of the block Zs
            lastdir = realtempdir()
            Logging.with_logger(Logging.NullLogger()) do
                write_mock_perfile_info_snapshot(lastdir)
                nozs = realtempdir()
                write_mock_perfile_info_snapshot(nozs; files=([3, 2, 0, 0, 0, 0], [2, 2, 0, 0, 0, 0]))
                mkpath(joinpath(lastdir, "snapdir_001"))
                for f in readdir(joinpath(nozs, "snapdir_000"))
                    cp(
                        joinpath(nozs, "snapdir_000", f),
                        joinpath(lastdir, "snapdir_001", replace(f, "000" => "001")),
                    )
                end
                return nothing
            end
            write(joinpath(lastdir, "metals.dat"), "He 0.1\nH 0.7\n")
            lastsim = GadgetSimulation(lastdir; name="Last", particle_config=pconfig)
            @test [s.id for s in snapshots(lastsim)] == [0, 1]
            # without the block Zs in the last snapshot with particle files, metals.dat is not used
            nozs = GadgetSimulation(lastdir; name="Last")
            @test !haskey(CRB.get_config(nozs).particle_config.rownames, :zs)
            # a file that cannot be read is an error naming the snapshot
            truncdir = realtempdir()
            Logging.with_logger(Logging.NullLogger()) do
                return write_mock_perfile_info_snapshot(truncdir)
            end
            write(joinpath(truncdir, "metals.dat"), join(["$e 0.01" for e in [elements; :H]], "\n"))
            for f in readdir(joinpath(truncdir, "snapdir_000"); join=true)
                open(f, "r+") do io
                    return truncate(io, 100)
                end
            end
            @test_throws "metals.dat exists, but reading the block Zs of the snapshot $(joinpath(truncdir, "snapdir_000", "snap_000")) failed with" GadgetSimulation(
                truncdir;
                name="Truncated",
            )
            # without a snapshot with particle files, metals.dat is not read
            nosnapdir = realtempdir()
            write(joinpath(nosnapdir, "metals.dat"), "He 0.1\nH 0.7\n")
            nosnap = GadgetSimulation(nosnapdir; name="No snapshots")
            @test !haskey(CRB.get_config(nosnap).particle_config.rownames, :zs)
            # files without the stars have empty values with the shape of the blocks of the stars
            @test size(read_particles(ps, [:stars => [:zs]]; files=[0, 1])[:stars][:zs]) == (11, 2)
            # each file is read with its own info block, also if a lower type is only in the second file
            mixdir = realtempdir()
            Logging.with_logger(Logging.NullLogger()) do
                return write_mock_perfile_info_snapshot(
                    mixdir;
                    files=([2, 0, 0, 0, 2, 0], [2, 3, 0, 0, 2, 0]),
                )
            end
            mix = get_snapshot(GadgetSimulation(mixdir; name="Mixed"), 0)
            mpc = read_particles(mix, [:stars => [:id, :mass], :dm => [:id]]; units=:sim)
            @test mpc[:stars][:id] == [103, 104, 206, 207] && mpc[:stars][:mass] == ones(4)
            @test mpc[:dm][:id] == 203:205
        end

        @testset "Gadget format 1" begin
            dir = realtempdir()
            c = MOCK.catalogs[0]
            Logging.with_logger(Logging.NullLogger()) do
                return write_mock_format1(dir, c)
            end
            fsim = mock_simulation(dir; format=GadgetFormat1())
            # the default info lines of snapshots with gas
            h = read_header(joinpath(dir, "snap_000"))
            h.nall[1] = 1
            h.flag_sfr = 1
            h.flag_stellarage = 1
            blocknames(counts, args...) =
                [line.block_name for line in GR._get_default_infolines_format1(h, counts, args...)]
            counts = [1, 1, 0, 0, 1, 1]
            @test blocknames(counts, false, false, false) ==
                  ["POS", "VEL", "ID", "MASS", "U", "RHO", "HSML", "SFR", "AGE"]
            @test blocknames(counts, false, true, true) ==
                  ["POS", "VEL", "ID", "MASS", "U", "RHO", "NE", "NH", "HSML", "SFR", "AGE", "BHMA", "BHMD"]
            @test blocknames(counts, true, true, true) == ["POS", "VEL", "ID", "MASS", "U"]
            # the blocks of types without particles are left out: the gas blocks without gas, and AGE without stars
            @test blocknames([0, 1, 0, 0, 1, 0], false, true, true) == ["POS", "VEL", "ID", "MASS", "AGE"]
            @test blocknames([1, 1, 0, 0, 0, 0], false, false, true) ==
                  ["POS", "VEL", "ID", "MASS", "U", "RHO", "HSML", "SFR"]
            # with black holes, AGE has their formation times too
            @test "AGE" in blocknames([0, 1, 0, 0, 0, 1], false, false, true)
            @test !("AGE" in blocknames([0, 1, 0, 0, 0, 1], false, false, false))
            # the blocks of each file of a snapshot in several files
            mfdir = realtempdir()
            Logging.with_logger(Logging.NullLogger()) do
                return write_mock_format1_files(mfdir)
            end
            mfs = get_snapshot(GadgetSimulation(mfdir; format=GadgetFormat1()), 0)
            # info lines of the format, which list the stars, have only the blocks of each file
            h0 = read_header(joinpath(mfdir, "snapdir_000", "snap_000.0"))
            infolines = GR._get_default_infolines_format1(h0, h0.npart, false, false, false)
            cfs = get_snapshot(GadgetSimulation(mfdir; name="Custom", format=GadgetFormat1(; infolines)), 0)
            @test read_particles(cfs, [:gas => [:u, :hsml]]; units=:sim)[:gas][:u] == fill(1, 4)
            mpc = read_particles(mfs, [:gas => [:u, :hsml, :mass], :stars => [:mass, :a_form]]; units=:sim)
            @test mpc[:gas][:u] == fill(1, 4) &&
                  mpc[:gas][:hsml] == fill(3, 4) &&
                  mpc[:gas][:mass] == fill(0.01, 4)
            @test mpc[:stars][:mass] == fill(7, 2) && mpc[:stars][:a_form] == fill(0.5, 2)
            mbox = boxlengths(mfs; units=:sim)
            mcpc = CRB.read_particles_in_cuboid(mfs, [:gas => [:rho]], zero(mbox), mbox; units=:sim)
            @test mcpc[:gas][:rho] == fill(2, 4)
            gdir = realtempdir()
            Logging.with_logger(Logging.NullLogger()) do
                return write_mock_format1_gas(gdir, c)
            end
            gs = get_snapshot(GadgetSimulation(gdir; format=GadgetFormat1()), 0)
            ng = length(c.gas.id)
            gpc = read_particles(gs, [:gas => [:id, :mass, :u, :rho, :hsml], :dm => [:id]]; units=:sim)
            @test gpc[:gas][:id] == c.gas.id
            @test gpc[:gas][:mass] == c.gas.mass
            @test gpc[:gas][:u] == 1:ng
            @test gpc[:gas][:rho] == 2 .* (1:ng)
            @test gpc[:gas][:hsml] == 3 .* (1:ng)
            @test gpc[:dm][:id] == c.dm.id
            # a block without values of the type throws
            @test_throws "the block U of snapshot 0 has no values of the particle type :dm" read_particles(
                gs,
                [:dm => [:u]],
            )
            box = boxlengths(gs; units=:sim)
            @test_throws "the block U of snapshot 0 has no values of the particle type :dm" CRB.read_particles_in_cuboid(
                gs,
                [:dm => [:u]],
                zero(box),
                box;
                units=:sim,
            )
            # the block MASS has only the masses that are not in the header
            for massblock in (false, true)
                mdir = realtempdir()
                Logging.with_logger(Logging.NullLogger()) do
                    return write_mock_format1_masses(mdir; massblock)
                end
                ms = get_snapshot(GadgetSimulation(mdir; format=GadgetFormat1()), 0)
                mpc = read_particles(ms, [:gas => [:mass, :u, :rho, :hsml]]; units=:sim)
                if massblock
                    @test mpc[:gas][:mass] == 1:2
                    @test read_particles(ms, [:stars => [:mass]]; units=:sim)[:stars][:mass] == 7:8
                    @test (mpc[:gas][:u], mpc[:gas][:rho], mpc[:gas][:hsml]) == (1:2, 3:4, 5:6)
                else
                    @test mpc[:gas][:mass] == fill(0.01, 4)
                    @test (mpc[:gas][:u], mpc[:gas][:rho], mpc[:gas][:hsml]) == (1:4, 10:10:40, 100:100:400)
                    # given info lines are filtered by the particle types of the snapshot, here without stars
                    dinfo = GadgetIO.default_info_lines
                    ginfolines = [
                        GadgetIO.get_info(dinfo, b) for
                        b in ["POS", "VEL", "ID", "MASS", "U", "RHO", "HSML", "AGE"]
                    ]
                    gs1 =
                        get_snapshot(GadgetSimulation(mdir; format=GadgetFormat1(; infolines=ginfolines)), 0)
                    @test !("AGE" in [row.prop for row in particle_properties(gs1) if row.available])
                end
            end
            fs = get_snapshot(fsim, 0)
            @test issetequal(
                [row.prop for row in particle_properties(fs) if row.available],
                ["POS", "VEL", "ID", "MASS"],
            )
            @test_throws "snapshot 0 is a single file, so the keyword argument files cannot select some of its files" read_particles(
                fs,
                [:dm => [:id]];
                files=1,
            )
            @test_throws "the particles of Gadget format 1 are read without the key files, so use_keys cannot be true" CRB.read_particles_in_cuboid(
                fs,
                [:dm => [:id]],
                zeros(3),
                ones(3);
                use_keys=true,
            )
            allpc = read_particles(fs; units=:sim)
            @test issetequal(keys(allpc[:dm]), [:pos, :vel, :id, :mass])
            @test allpc[:dm][:id] == c.dm.id
            pc = read_particles(fs, [:dm => [:id, :pos, :vel, :mass]]; units=:sim)
            @test pc[:dm][:id] == c.dm.id
            @test pc[:dm][:pos] == c.dm.pos
            @test pc[:dm][:vel] == c.dm.vel
            @test pc[:dm][:mass] == fill(Float32(MOCK_DM_MASS), length(c.dm.id))
            lower, upper = [0.0, 0.0, 0.0], [1000.0, 1000.0, 1000.0]
            pc = CRB.read_particles_in_cuboid(
                fs,
                [:dm => [:id, :pos]],
                lower,
                upper;
                use_keys=false,
                units=:sim,
            )
            @test pc[:dm][:id] == c.dm.id
            # the particles are selected by their positions
            pc = CRB.read_particles_in_cuboid(
                fs,
                [:dm => [:id, :mass]],
                lower,
                [500.0, 1000.0, 1000.0];
                units=:sim,
            )
            @test pc[:dm][:id] == c.dm.id[c.dm.pos[1, :] .<= 500]
            @test 0 < length(pc[:dm][:id]) < length(c.dm.id)
            @test pc[:dm][:mass] == fill(Float32(MOCK_DM_MASS), length(pc[:dm][:id]))
            # a snapshot without particles has empty arrays
            edir = realtempdir()
            open(
                io -> write_header(io, _mock_header(0.0, zeros(6), zeros(6), 1); snap_format=1),
                joinpath(edir, "snap_000"),
                "w",
            )
            es0 = get_snapshot(GadgetSimulation(edir; format=GadgetFormat1()), 0)
            @test size(read_particles(es0, [:gas => [:pos], :dm => [:mass]])[:gas][:pos]) == (3, 0)
            # a type without particles has empty arrays, also for blocks that the files do not have
            epc = read_particles(
                get_snapshot(GadgetSimulation(dir; format=GadgetFormat1()), 0),
                [:gas => [:pos, :u]],
            )
            @test size(epc[:gas][:pos]) == (3, 0) && epc[:gas][:u] == Float32[]
            # particles by their IDs, from each file of the snapshot
            ids = [c.dm.id[3], c.dm.id[1], 999_999_999]
            ipc = read_particles(fs, [:dm => [:id, :pos, :mass]], ids; units=:sim)
            @test ipc[:dm][:id] == c.dm.id[[1, 3]]
            @test ipc[:dm][:pos] == c.dm.pos[:, [1, 3]]
            @test ipc[:dm][:mass] == fill(Float32(MOCK_DM_MASS), 2)
            mfids = read_particles(
                mfs,
                [:gas => [:id, :u], :stars => [:id, :mass]],
                [101, 104, 201, 105];
                units=:sim,
            )
            @test mfids[:gas][:id] == [101, 201] && mfids[:gas][:u] == [1, 1]
            @test mfids[:stars][:id] == [105] && mfids[:stars][:mass] == [7]
            # the default info lines are kept in the cache, not in the format
            @test isnothing(CRB.get_config(fsim).format.infolines)
            infolines = GR._infolines_format1(fs, CRB.get_config(fsim).format)
            @test length(infolines) == 4
            @test GR._infolines_format1(fs, CRB.get_config(fsim).format) === infolines
            @test_throws "the block RHO is not in the info lines" GR._get_infoline_index("RHO", infolines)
            # a config with the same format uses the info lines of its own snapshots
            osim = GadgetSimulation(CRB.get_dir(fsim); name="Other", format=CRB.get_config(fsim).format)
            @test GR._infolines_format1(get_snapshot(osim, 0), CRB.get_config(osim).format) !== infolines

            # blocks that the default info lines do not describe throw: the black hole output of OpenGadget3 has the
            # block ABVC of the gas between the blocks of the black holes
            bhdir = realtempdir()
            npart = [2, 0, 0, 0, 1, 1]
            bhh = _mock_header(0.0, npart, npart, 1)
            bhh.flag_sfr = 1
            bhh.flag_stellarage = 1
            bhh.flag_metals = 1
            open(joinpath(bhdir, "snap_000"), "w") do io
                write_header(io, bhh; snap_format=1)
                for block in (
                    rand(Float32, 3, 4),
                    zeros(Float32, 3, 4),
                    UInt32.(1:4),
                    Float32[1, 1, 1, 1],
                    Float32[10, 11],
                    Float32[20, 21],
                    Float32[30, 31],
                    Float32[40, 41],
                    Float32[0.5, 0.6],
                    Float32[0.01, 0.02, 0.03],
                    Float32[777],
                    Float32[1.5, 1.6],
                    Float32[888],
                )
                    write_block(io, block; snap_format=1)
                end
            end
            bhsim = GadgetSimulation(bhdir; name="BH", format=GadgetFormat1(; has_bh=true))
            @test_throws "the record of the block 12 of the file" read_particles(
                get_snapshot(bhsim, 0),
                [:bh => [:bhma]],
            )
            @test_throws "GadgetFormat1(; infolines)" read_particles(get_snapshot(bhsim, 0), [:bh => [:bhma]])
            # the file is read with info lines that describe it
            bhinfos = GR._get_default_infolines_format1(bhh, bhh.npart, false, false, true)
            abvc = GR.GadgetIO.get_info(GR.GadgetIO.default_info_lines, "ABVC")
            insert!(bhinfos, findfirst(info -> info.block_name == "BHMD", bhinfos), abvc)
            bhsim = GadgetSimulation(bhdir; name="BH", format=GadgetFormat1(; infolines=bhinfos))
            bhpc = read_particles(
                get_snapshot(bhsim, 0),
                [:bh => [:bhma, :bhmd], :gas => [:hsml, :z]];
                units=:sim,
            )
            @test bhpc[:bh][:bhma] == Float32[777] && bhpc[:bh][:bhmd] == Float32[888]
            @test bhpc[:gas][:hsml] == Float32[30, 31] && bhpc[:gas][:z] == Float32[0.01, 0.02]

            # the blocks NE and NH are in the default info lines with cooling in the header, the block Z with metals
            cooldir = realtempdir()
            coolh = _mock_header(0.0, [3, 0, 0, 0, 0, 0], [3, 0, 0, 0, 0, 0], 1)
            coolh.flag_cooling = 1
            coolh.flag_metals = 1
            open(joinpath(cooldir, "snap_000"), "w") do io
                write_header(io, coolh; snap_format=1)
                for block in (
                    rand(Float32, 3, 3),
                    zeros(Float32, 3, 3),
                    UInt32.(1:3),
                    Float32[1, 1, 1],
                    Float32[10, 11, 12],
                    Float32[20, 21, 22],
                    Float32[1.1, 1.2, 1.3],
                    Float32[0.1, 0.2, 0.3],
                    Float32[30, 31, 32],
                    Float32[0.01, 0.02, 0.03],
                )
                    write_block(io, block; snap_format=1)
                end
            end
            coolsnap = get_snapshot(GadgetSimulation(cooldir; name="Cool", format=GadgetFormat1()), 0)
            coolpc = read_particles(coolsnap, [:gas => [:hsml, :u, :z]]; units=:sim)
            @test coolpc[:gas][:hsml] == Float32[30, 31, 32]
            @test coolpc[:gas][:u] == Float32[10, 11, 12]
            @test coolpc[:gas][:z] == Float32[0.01, 0.02, 0.03]
            coolnames(h, args...) = [
                line.block_name for line in GR._get_default_infolines_format1(h, [3, 0, 0, 0, 0, 0], args...)
            ]
            @test coolnames(coolh, false, false, false) ==
                  ["POS", "VEL", "ID", "MASS", "U", "RHO", "NE", "NH", "HSML", "Z"]
            coolh.flag_cooling = 0
            @test coolnames(coolh, false, false, false) ==
                  ["POS", "VEL", "ID", "MASS", "U", "RHO", "HSML", "Z"]
            @test coolnames(coolh, false, true, false) ==
                  ["POS", "VEL", "ID", "MASS", "U", "RHO", "NE", "NH", "HSML", "Z"]
        end

        @testset "All properties" begin
            s = get_snapshot(sim, 1)
            pc = read_particles(s; units=:sim)
            @test collect(keys(pc)) == [:gas, :dm]
            for type in (:gas, :dm)
                @test issetequal(keys(pc[type]), [:pos, :vel, :id, :mass])
            end
            full = read_particles(
                s,
                [:gas => [:pos, :vel, :id, :mass], :dm => [:pos, :vel, :id, :mass]];
                units=:sim,
            )
            @test pc[:gas][:pos] == full[:gas][:pos]
            @test pc[:dm][:mass] == full[:dm][:mass] && pc[:dm][:mass] isa GR.FillArrays.Fill
            dm = read_particles(s, :dm)
            @test collect(keys(dm)) == [:dm]
            @test issetequal(keys(dm[:dm]), [:pos, :vel, :id, :mass])
            @test CRB.get_units(dm) == (; units=:physical, unitful=false)

            # a type without particles in the snapshot has no properties
            config = mock_config()
            add_particle_type!(config.particle_types, 4, :stars, 5)
            starsim = GadgetSimulation(config, MOCK.dir)
            spc = read_particles(get_snapshot(starsim, 1))
            @test collect(keys(spc)) == [:gas, :dm, :stars]
            @test isempty(keys(spc[:stars]))
            @test isempty(keys(read_particles(get_snapshot(starsim, 1), :stars)[:stars]))
            @test_throws "snapshot 3 has no particle data" read_particles(
                GadgetSnapshot(sim, 3, nothing, nothing),
            )
        end

        @testset "Blocks requested under several identifiers" begin
            config = mock_config()
            CRB.ConfigManager.add_identifier!(config.particle_config, "POS", :coordinates)
            CRB.ConfigManager.add_identifier!(config.particle_config, "MASS", :m)
            asim = GadgetSimulation(config, MOCK.dir)
            s = get_snapshot(asim, 1)
            typeprops = [:gas => [:pos, :coordinates, :mass, :m], :dm => [:id, :mass, :m]]
            ids = UInt32[1, 2, 1_000_001]
            box = fill(MOCK_BOXSIZE, 3)
            for pc in (
                read_particles(s, typeprops),
                read_particles(s, typeprops; files=MOCK_NSNAPFILES),
                read_particles(s, typeprops, ids),
                CRB.read_particles_in_cuboid(s, typeprops, zero(box), box; units=:sim, use_keys=false),
            )
                @test pc[:gas][:coordinates] == pc[:gas][:pos]
                @test pc[:gas][:m] == pc[:gas][:mass]
                @test pc[:dm][:m] == pc[:dm][:mass]
            end
            pc = read_particles(s, typeprops)
            @test pc[:gas][:coordinates] === pc[:gas][:pos]
            @test pc[:gas][:pos] == read_particles(get_snapshot(sim, 1), [:gas => [:pos]])[:gas][:pos]
        end

        @testset "Errors" begin
            @test_throws "snapshot 3 has no particle data" read_particles(
                GadgetSnapshot(sim, 3, nothing, nothing),
                TYPEPROPS,
            )
            @test_throws "snapshot 3 has no particle data" read_particles(
                GadgetSnapshot(sim, 3, nothing, nothing),
                TYPEPROPS,
                [1],
            )
            @test_throws "the property :foo is not in the config of the simulation" read_particles(
                s,
                [:gas => [:foo]],
            )
            @test_throws "the property :foo is not in the config of the simulation" read_particles(
                s,
                [:gas => [:foo]],
                [1],
            )
            @test_throws "the properties of a particle type are given as a vector, e.g., :gas => [:pos], but the ones of :gas are :pos" read_particles(
                s,
                [:gas => :pos],
            )
            @test_throws "the particle type :stars is not in the config of the simulation, whose particle types are :gas, :dm" read_particles(
                s,
                :stars,
            )
            # format 2 without an info block
            ndir = realtempdir()
            Logging.with_logger(Logging.NullLogger()) do
                open(joinpath(ndir, "snap_000"), "w") do f
                    write_header(f, _mock_header(0.0, [2, 0, 0, 0, 0, 0], [2, 0, 0, 0, 0, 0], 1))
                    return write_block(f, rand(Float32, 3, 2), "POS")
                end
            end
            Logging.with_logger(Logging.NullLogger()) do
                @test_throws "the particle files of snapshot 0 have no info block, which is needed to read Gadget format 2" read_particles(
                    get_snapshot(GadgetSimulation(ndir; name="No info"), 0),
                    [:gas => [:pos]],
                )
            end
            @test_throws "the IDs of the particles have to be integers, but are [1.0]" read_particles(
                s,
                [:gas => [:id]],
                [1.0],
            )
            # blocks that the files do not have, or not for the type
            ds = get_snapshot(GadgetSimulation(MOCK.dir; name="Default"), 1)
            @test_throws "the block SFR is not in the particle files of snapshot 1" read_particles(
                ds,
                [:gas => [:sfr]],
            )
            @test_throws "the particle type :stars is not in the config of the simulation, whose particle types are :gas, :dm" read_particles(
                s,
                [:stars => [:id]],
            )
            for args in ((), ([1],))
                @test_throws "the particle type :gas appears more than once in typeprops" read_particles(
                    s,
                    [:gas => [:pos], :gas => [:id]],
                    args...,
                )
            end
            box = boxlengths(s; units=:sim)
            @test_throws "the particle type :gas appears more than once in typeprops" CRB.read_particles_in_cuboid(
                s,
                [:gas => [:pos], :gas => [:id]],
                zero(box),
                box;
                units=:sim,
            )
            @test_throws "the coordinates of the lower left corner of the cuboid have to be at most the ones of the upper right corner" CRB.read_particles_in_cuboid(
                s,
                [:gas => [:pos]],
                box,
                zero(box);
                units=:sim,
            )
        end
    end

    @testset "Halos and subhalos" begin
        sim = mock_simulation(MOCK.dir)
        s = get_snapshot(sim, 1)
        cat = MOCK.catalogs[1]
        @testset "read_halos with units=$(repr(units)), unitful=$unitful" for (units, unitful) in (
            (:sim, false),
            (:physical, false),
            (:comoving, true),
        )
            f = mock_factors(cat.z, units)
            lengthunit = unitful ? u"kpc" : 1
            massunit = unitful ? u"Msun" : 1
            halos = read_halos(s, [:pos, :m200, :fsub, :nsub, :len]; units, unitful)
            @test halos isa Halos
            @test halos[:id] == 0:(cat.nhalos - 1)
            @test halos[:haloid] == [mock_halo_haloid(cat, id) for id in 0:(cat.nhalos - 1)]
            @test halos[:pos] ≈ cat.gpos .* f.pos .* lengthunit
            @test halos[:m200] ≈ cat.mcri .* f.mass .* massunit
            @test halos[:fsub] == cat.fsub
            @test halos[:nsub] == cat.nsub
            @test halos[:len] == cat.glen

            subhalos = read_subhalos(s, [:pos, :mass, :massbytype, :grnr, :ssub]; units, unitful)
            @test subhalos isa Subhalos
            @test subhalos[:id] == 0:(cat.nsubhalos - 1)
            @test subhalos[:haloid] == [mock_subhalo_haloid(cat, id) for id in 0:(cat.nsubhalos - 1)]
            @test subhalos[:pos] ≈ cat.spos .* f.pos .* lengthunit
            @test subhalos[:mass] ≈ cat.msub .* f.mass .* massunit
            @test subhalos[:massbytype] isa GR.NamedRowArrays.NamedRowArray
            @test subhalos[:massbytype][:dm, :] ≈ cat.smst[2, :] .* f.mass .* massunit
            @test subhalos[:grnr] == cat.grnr
            @test subhalos[:ssub] == cat.ssub
        end

        @testset "read_halos and read_subhalos with IDs" begin
            # the IDs are Ints, and they have to be integers
            @test read_halos(s, [:m200], Int32[3, 1])[:id] == [3, 1]
            @test read_halos(s, [:m200], Int32[3, 1])[:id] isa Vector{Int}
            @test read_subhalos(s, [:mass], UInt32[2])[:id] isa Vector{Int}
            @test_throws "the IDs of the halos have to be integers, but are [1.0]" read_halos(
                s,
                [:m200],
                [1.0],
            )
            @test_throws "the IDs of the subhalos have to be integers, but are Bool[1]" read_subhalos(
                s,
                [:mass],
                [true],
            )
            for ids in ([5, 1, 5, 12], [0, 3, 13], [7], Int[])
                halos = read_halos(s, [:pos, :m200], ids; units=:sim)
                @test halos[:id] == ids
                @test halos[:haloid] == [mock_halo_haloid(cat, id) for id in ids]
                @test halos[:pos] == cat.gpos[:, ids .+ 1]
                @test halos[:m200] == cat.mcri[ids .+ 1]
            end
            for ids in ([22, 0, 9, 9], [1, 2, 3], Int[])
                subhalos = read_subhalos(s, [:mass, :massbytype], ids; units=:sim)
                @test subhalos[:id] == ids
                @test subhalos[:haloid] == [mock_subhalo_haloid(cat, id) for id in ids]
                @test subhalos[:mass] == cat.msub[ids .+ 1]
                @test subhalos[:massbytype] == cat.smst[:, ids .+ 1]
            end
            # only the IDs
            @test read_subhalos(s, [:id], [4, 2])[:haloid] == mock_subhalo_haloid.((cat,), [4, 2])
            @test read_halos(s, [:id, :haloid], [3])[:id] == [3]
            # the values of IDs with other indices are vectors in the order of the IDs
            subhalos = read_subhalos(s, [:mass], OffsetVector([20, 3], 0:1); units=:sim)
            @test subhalos[:id] == [20, 3]
            @test subhalos[:mass] == cat.msub[[21, 4]]
            @test subhalos[:haloid] == mock_subhalo_haloid.((cat,), [20, 3])
        end

        @testset "Halos and subhalos of Halos and Subhalos" begin
            halos = read_halos(s, [:m200], [4, 2])
            @test halos[1] == Halo(s, 4)
            @test [h.id for h in halos] == [4, 2]
            @test GR.get_haloid(halos[2]) == mock_halo_haloid(cat, 2)
            @test GR.get_haloid(Halo(s, 3)) == mock_halo_haloid(cat, 3)
            subhalos = read_subhalos(s, [:mass])
            @test collect(subhalos) == Subhalo.((s,), 0:(cat.nsubhalos - 1))
        end

        @testset "read_prop" begin
            f = mock_factors(cat.z, :physical)
            halo = Halo(s, 9)
            @test read_prop(halo, :m200) ≈ cat.mcri[10] * f.mass
            @test read_prop(halo, :pos; units=:comoving, unitful=true) ≈ cat.gpos[:, 10] ./ MOCK_H0 .* u"kpc"
            @test read_prop(halo, :fsub) == cat.fsub[10]
            @test has_prop(halo, :m200)
            @test !has_prop(halo, :mass)
            # blocks of the subfind output by their names
            @test has_prop(halo, "MCRI") && !has_prop(halo, "SPOS")
            @test has_prop(Subhalo(s, 0), "SPOS") && !has_prop(Subhalo(s, 0), "MCRI")
            # the default config has MTOP, but the subfind output has neither it nor its alternative MVIR
            ds = get_snapshot(GadgetSimulation(MOCK.dir; name="Default"), 1)
            @test !has_prop(Halo(ds, 0), :mtop)
            @test has_prop(Halo(ds, 0), :mcri)
            @test has_prop(Subhalo(ds, 0), :smst)
            @test !has_prop(Subhalo(ds, 0), :mcri)
            # the halo has to be one of the snapshot
            @test_throws "the halo ID 100 is outside of the IDs 0:13 of snapshot 1" has_prop(
                Halo(ds, 100),
                :mcri,
            )
            @test_throws "snapshot 4 has no subfind output" has_prop(Halo(get_snapshot(sim, 4), 0), :m200)
            subhalo = Subhalo(s, 20)
            @test read_prop(subhalo, :massbytype; units=:sim) == cat.smst[:, 21]
            @test read_prop(subhalo, :massbytype; units=:sim) isa GR.NamedRowArrays.NamedRowArray
            @test read_prop(subhalo, :pos) ≈ cat.spos[:, 21] .* f.pos
            # blocks by their names
            @test read_prop(halo, "MCRI") == cat.mcri[10]
            @test read_prop(subhalo, "SPOS") == cat.spos[:, 21]
            @test read_prop(subhalo, "SLEN"; units=:sim) == 4
            @test_throws "the block MCRI can only be read in simulation units, not with units=:physical" read_prop(
                halo,
                "MCRI";
                units=:physical,
            )
            @test_throws "the block MCRI can only be read without units, not with unitful=true" read_prop(
                halo,
                "MCRI";
                unitful=true,
            )
            # the blocks have to be blocks of the halos or subhalos
            @test_throws ArgumentError(
                "the block GPOS of the subfind output of snapshot 1 is not a block of subhalos",
            ) read_prop(subhalo, "GPOS")
            @test_throws "the block SPOS of the subfind output of snapshot 1 is not a block of halos" read_prop(
                halo,
                "SPOS",
            )
            @test_throws "the block XPOS is not in the subfind output of snapshot 1" read_prop(halo, "XPOS")
            wsim = mock_simulation(MOCK.dir)
            CRB.ConfigManager.add_property!(
                CRB.get_config(wsim).subhalo_config,
                "MCRI",
                (nothing, nothing),
                :mcri,
            )
            ws = get_snapshot(wsim, 1)
            msg = "the block MCRI of the subfind output of snapshot 1 is not a block of subhalos"
            @test_throws msg read_subhalos(ws, [:mcri], [0, 5])
            @test_throws msg read_subhalos(ws, [:mcri])
        end

        @testset "Particle IDs" begin
            for h in (0, 9, cat.nhalos - 1)
                range = (cat.goff[h + 1] + 1):(cat.goff[h + 1] + cat.glen[h + 1])
                @test read_particle_ids(Halo(s, h)) == cat.pids[range]
            end
            for i in (0, 16, cat.nsubhalos - 1)
                range = (cat.soff[i + 1] + 1):(cat.soff[i + 1] + cat.slen[i + 1])
                @test read_particle_ids(Subhalo(s, i)) == cat.pids[range]
            end
            halo = read_particles!(Halo(s, 9), [:gas => [:id, :pos], :dm => [:id]]; units=:sim)
            @test issetequal(halo[:gas][:id], filter(<(1_000_000), read_particle_ids(Halo(s, 9))))
        end

        @testset "Subhalos and halos" begin
            for h in 0:(cat.nhalos - 1)
                halo = Halo(s, h)
                fsub, nsub = cat.fsub[h + 1], cat.nsub[h + 1]
                @test get_subhalos(halo) == Subhalo.((s,), fsub:(fsub + nsub - 1))
                @test get_main_subhalo(halo) == (iszero(nsub) ? nothing : Subhalo(s, fsub))
                @test all(sub -> get_halo(sub) == halo, get_subhalos(halo))
            end
            # the parent of the third subhalo of a halo is the second one
            i = findfirst(==(2), cat.rank) - 1
            @test get_parent_subhalo(Subhalo(s, i)) == Subhalo(s, i - 1)
            @test get_parent_subhalo(Subhalo(s, i - 1)) == Subhalo(s, i - 2)
            @test is_main_subhalo(Subhalo(s, i - 2))
            @test !is_main_subhalo(Subhalo(s, i))
            # the main subhalo has no parent
            @test isnothing(get_parent_subhalo(Subhalo(s, i - 2)))
            # halo 1 has no subhalos
            @test cat.nsub[2] == 0
            @test isempty(get_subhalos(Halo(s, 1)))
            @test isnothing(get_main_subhalo(Halo(s, 1)))
            # the IDs of the related halos are Ints, although the subfind files store them as unsigned integers
            @test read_prop(Halo(s, 0), "FSUB") isa UInt32
            @test all(sub -> sub.id isa Int, get_subhalos(Halo(s, 0)))
            @test get_main_subhalo(Halo(s, 0)).id isa Int
            @test get_halo(Subhalo(s, i)).id isa Int
            @test get_parent_subhalo(Subhalo(s, i)).id isa Int
        end

        @testset "Snapshots without halos" begin
            dir = mock_copy("snapdir_000")
            Logging.with_logger(Logging.NullLogger()) do
                return write_mock_subfind_without_halos(dir, 0)
            end
            es = get_snapshot(mock_simulation(dir), 0)
            halos = read_halos(es, [:m200, :pos])
            @test halos[:m200] == Float32[] && size(halos[:pos]) == (3, 0)
            @test halos[:id] == Int[] && halos[:haloid] == GR.GadgetIO.HaloID[]
            @test read_subhalos(es, [:mass])[:mass] == Float32[]
            @test read_halos(es, [:m200], Int[])[:m200] == Float32[]
            @test read_halos(s, [:m200], Int[])[:m200] == Float32[]
        end

        @testset "Errors" begin
            @test_throws "invalid units :foo" read_halos(s, [:id]; units=:foo)
            @test_throws "invalid units :foo" read_subhalos(s, [:id], [1]; units=:foo)
            @test_throws "the halo ID 14 is outside of the IDs 0:13 of snapshot 1" read_halos(
                s,
                [:m200],
                [1, 14],
            )
            @test_throws "the subhalo ID -1 is outside of the IDs 0:22 of snapshot 1" read_subhalos(
                s,
                [:mass],
                [-1],
            )
            @test_throws "the halo ID 14 is outside of the IDs 0:13 of snapshot 1" GR.get_haloid(Halo(s, 14))
            @test_throws "the subhalo ID 23 is outside of the IDs 0:22 of snapshot 1" GR.get_haloid(
                Subhalo(s, 23),
            )
            @test_throws "snapshot 4 has no subfind output" read_halos(get_snapshot(sim, 4), [:m200])
            @test_throws "snapshot 4 has no subfind output" GR.get_haloid(Subhalo(get_snapshot(sim, 4), 0))
            @test_throws "the property :foo is not in the config of the simulation" read_halos(s, [:foo])
            # unknown keyword arguments are rejected by the public methods
            @test_throws MethodError read_halos(s, [:m200]; foo=1)
            @test_throws MethodError read_subhalos(s, [:mass], [0]; foo=1)
            @test_throws "the property :foo is not in the config of the simulation" read_subhalos(
                s,
                [:foo],
                [0],
            )
            @test_throws "the property :foo is not in the config of the simulation" read_prop(
                Halo(s, 0),
                :foo,
            )
            @test_throws "the property :foo is not in the config of the simulation" read_prop(
                Subhalo(s, 0),
                :foo,
            )
            # blocks that are missing or belong to different types of halos
            badsim = mock_simulation(MOCK.dir)
            hc = CRB.get_config(badsim).halo_config
            add_property!(hc, "R200", (nothing, nothing), :r200)
            add_property!(hc, "MSUB", (nothing, nothing), :msub)
            bs = get_snapshot(badsim, 1)
            @test_throws "the block R200 is not in the subfind output of snapshot 1" read_halos(
                bs,
                [:r200],
                [1],
            )
            @test_throws "the block MSUB of the subfind output of snapshot 1 is not a block of halos" read_halos(
                bs,
                [:m200, :msub],
                [1],
            )
        end

        @testset "Blocks requested under several identifiers" begin
            config = mock_config()
            CRB.ConfigManager.add_identifier!(config.halo_config, "GPOS", :GroupPos)
            as = get_snapshot(GadgetSimulation(config, MOCK.dir), 1)
            expected = read_halos(s, [:pos])[:pos]
            for hs in
                (read_halos(as, [:pos, :GroupPos]), read_halos(as, [:pos, :GroupPos], 0:(cat.nhalos - 1)))
                @test hs[:pos] ≈ expected
                @test hs[:GroupPos] === hs[:pos]
            end
        end

        @testset "Alternative block names" begin
            # the blocks of the config that the output does not have are read under their alternatives
            config = mock_config()
            add_property!(config.halo_config, "XCRI", (p -> 1e10 / p.h0, u"Msun"), :mxcri)
            add_property!(config.halo_config, "XSUB", (nothing, nothing), :xsub)
            add_property!(config.subhalo_config, "XMSB", (p -> 1e10 / p.h0, u"Msun"), :xmass)
            config.subfind_block_alternatives["XCRI"] = ["YCRI", "MCRI"]
            config.subfind_block_alternatives["XSUB"] = ["MSUB"]
            config.subfind_block_alternatives["XMSB"] = ["MSUB"]
            asim = GadgetSimulation(config, MOCK.dir)
            as = get_snapshot(asim, 1)
            @test read_halos(as, [:mxcri]; units=:sim)[:mxcri] == read_halos(s, [:m200]; units=:sim)[:m200]
            @test read_halos(as, [:mxcri], [2, 0])[:mxcri] == read_halos(s, [:m200], [2, 0])[:m200]
            @test read_prop(Halo(as, 3), :mxcri) == read_prop(Halo(s, 3), :m200)
            @test read_prop(Halo(as, 3), "XCRI") == read_prop(Halo(s, 3), "MCRI")
            @test read_prop(Subhalo(as, 2), :xmass) == read_prop(Subhalo(s, 2), :mass)
            @test "XCRI" in [row.prop for row in halo_properties(as) if row.available]
            @test "XMSB" in [row.prop for row in subhalo_properties(as) if row.available]
            @test "XSUB" ∉ [row.prop for row in halo_properties(as) if row.available]
            @test_throws "the block XSUB or MSUB of the subfind output of snapshot 1 is not a block of halos" read_halos(
                as,
                [:xsub],
            )
            delete!(config.subfind_block_alternatives, "XCRI")
            @test_throws "the block XCRI is not in the subfind output of snapshot 1" read_halos(as, [:mxcri])
        end
    end

    @testset "Halo IDs" begin
        cat = MOCK.catalogs[1]
        @testset "Lookups" begin
            sim = mock_simulation(MOCK.dir)
            s = get_snapshot(sim, 1)
            for id in 0:(cat.nsubhalos - 1)
                haloid = mock_subhalo_haloid(cat, id)
                @test GR.get_haloid(Subhalo(s, id)) == haloid
                @test GR._get_subhalo(haloid, s) == Subhalo(s, id)
            end
            for id in 0:(cat.nhalos - 1)
                haloid = mock_halo_haloid(cat, id)
                @test GR.get_haloid(Halo(s, id)) == haloid
                @test GR._first_id(s, haloid.file, Val(:halos)) + haloid.id - 1 == id
            end
            @test_throws "the file number 10 is outside of the 10 subfind files of snapshot 1" GR._get_subhalo(
                HaloID(10, 1),
                get_snapshot(mock_simulation(MOCK.dir), 1),
            )
        end

        @testset "Only the needed headers are read" begin
            dir = mock_copy("groups_001")
            subdir = joinpath(dir, "groups_001")
            stash = realtempdir()
            for file in 4:(MOCK_NSUBFILES - 1)
                mv(joinpath(subdir, "sub_001.$file"), joinpath(stash, "sub_001.$file"))
            end
            sim = mock_simulation(dir)
            s = get_snapshot(sim, 1)
            # the first IDs of the files up to file 3 need the headers of the files up to file 2
            @test GR._get_subhalo(HaloID(3, 1), s).id == findfirst(==(3), cat.subfile) - 1
            @test GR._first_id(s, 2, Val(:halos)) + 2 - 1 == findfirst(==(2), cat.halofile)
            @test GR._get_subhalo(HaloID(0, 2), s).id == 1
            # the subhalos of the first file are found from the header of the first file
            @test GR.get_haloid(Subhalo(s, 1)) == mock_subhalo_haloid(cat, 1)
            @test @atomic(GR._first_indices(s).nknown) == 4
            @test_throws "sub_001.4" GR._get_subhalo(HaloID(6, 1), s)
            # the headers are read in batches of one file per thread
            nfiles_needed = 2 + Threads.nthreads()
            if nfiles_needed <= 4
                @test GR.get_haloid(Subhalo(s, 4)) == mock_subhalo_haloid(cat, 4)
            end
            for file in 4:(MOCK_NSUBFILES - 1)
                mv(joinpath(stash, "sub_001.$file"), joinpath(subdir, "sub_001.$file"))
            end
            @test GR._get_subhalo(HaloID(6, 1), s).id == findfirst(==(6), cat.subfile) - 1
            @test GR.get_haloid(Subhalo(s, cat.nsubhalos - 1)) == mock_subhalo_haloid(cat, cat.nsubhalos - 1)
        end

        @testset "Concurrent lookups" begin
            sim = mock_simulation(MOCK.dir)
            s = get_snapshot(sim, 1)
            res = Vector{HaloID}(undef, cat.nsubhalos)
            Threads.@threads for id in reverse(0:(cat.nsubhalos - 1))
                res[id + 1] = GR.get_haloid(Subhalo(s, id))
            end
            @test res == [mock_subhalo_haloid(cat, id) for id in 0:(cat.nsubhalos - 1)]

            sim = mock_simulation(MOCK.dir)
            s = get_snapshot(sim, 1)
            ids = Vector{Int}(undef, cat.nhalos)
            Threads.@threads for id in 0:(cat.nhalos - 1)
                haloid = mock_halo_haloid(cat, id)
                ids[id + 1] = GR._first_id(s, haloid.file, Val(:halos)) + haloid.id - 1
            end
            @test ids == 0:(cat.nhalos - 1)

            # several snapshots and several kinds of cached values at once
            sim = mock_simulation(MOCK.dir)
            tasks = [
                Threads.@spawn read_subhalos(
                    get_snapshot(sim, snap),
                    [:mass],
                    [MOCK.catalogs[snap].nsubhalos - 1, 0],
                ) for snap in MOCK_SUBSNAPSHOTS for _ in 1:3
            ]
            results = fetch.(tasks)
            for (k, snap) in enumerate(repeat(MOCK_SUBSNAPSHOTS; inner=3))
                c = MOCK.catalogs[snap]
                @test results[k][:haloid] == mock_subhalo_haloid.((c,), [c.nsubhalos - 1, 0])
                @test redshift(get_snapshot(results[k])) == c.z
            end
        end

        @testset "write_first_indices" begin
            auxdir = joinpath(realtempdir(), "cache")
            sim = mock_simulation(MOCK.dir; auxdir)
            # auxdir has to exist when the first indices are read from it
            s = get_snapshot(sim, 1)
            @test_throws "the directory auxdir of the config, $auxdir, does not exist" GR.get_haloid(
                Subhalo(s, 3),
            )
            mkpath(auxdir)
            # the lookups before the files exist read the headers
            @test GR.get_haloid(Subhalo(s, 3)) == mock_subhalo_haloid(cat, 3)
            @test_logs (:info, "Reading snapshot 0") (:info, "Reading snapshot 1") (
                :info,
                "Reading snapshot 2",
            ) GR.write_first_indices(sim)
            for (filename, files) in
                (("first_indices_halos", :halofile), ("first_indices_subhalos", :subfile))
                inds = open(joinpath(auxdir, filename)) do io
                    nsnaps, nfiles = read(io, Int32), read(io, Int32)
                    read!(io, Matrix{Int32}(undef, nsnaps, nfiles))
                end
                @test size(inds) == (3, MOCK_NSUBFILES)
                for snap in MOCK_SUBSNAPSHOTS
                    filelist = getfield(MOCK.catalogs[snap], files)
                    @test inds[snap + 1, :] ==
                          [findfirst(==(file), filelist) - 1 for file in 0:(MOCK_NSUBFILES - 1)]
                end
            end
            # the simulation uses the new files
            @test @atomic(GR._first_indices(s).nknown) == MOCK_NSUBFILES
            @test GR.get_haloid(Subhalo(s, 21)) == mock_subhalo_haloid(cat, 21)

            # with the files, only the header of the first file is read
            dir = mock_copy("groups_001")
            for file in 1:(MOCK_NSUBFILES - 1)
                rm(joinpath(dir, "groups_001", "sub_001.$file"))
            end
            fsim = mock_simulation(dir; auxdir)
            fs = get_snapshot(fsim, 1)
            @test GR.get_haloid(Subhalo(fs, 21)) == mock_subhalo_haloid(cat, 21)
            @test GR._first_id(fs, 9, Val(:halos)) + 1 - 1 == cat.nhalos - 1

            # files in another directory
            otherdir = realtempdir()
            @test_logs (:info,) (:info,) (:info,) GR.write_first_indices(sim, otherdir)
            @test read(joinpath(otherdir, "first_indices_halos")) ==
                  read(joinpath(auxdir, "first_indices_halos"))

            @test_throws "the directory of the first indices cannot be an empty path" GR.write_first_indices(
                sim,
                "",
            )
            # write_first_indices creates auxdir
            newdir = joinpath(realtempdir(), "new")
            GR.write_first_indices(mock_simulation(MOCK.dir; auxdir=newdir); verbose=false)
            @test isfile(joinpath(newdir, "first_indices_halos"))
            @test_throws "the config of the simulation has no directory auxdir" GR.write_first_indices(
                mock_simulation(MOCK.dir),
            )

            # the rows of snapshots with fewer subfind files than the matrix has columns end in -1
            readinds(file) =
                open(io -> read!(io, Matrix{Int32}(undef, read(io, Int32), read(io, Int32))), file)
            paddir = realtempdir()
            for filename in ("first_indices_halos", "first_indices_subhalos")
                inds = readinds(joinpath(auxdir, filename))
                GR._write_first_index_file(
                    joinpath(paddir, filename),
                    [inds fill(Int32(-1), size(inds, 1), 2)],
                )
            end
            ps = get_snapshot(mock_simulation(MOCK.dir; auxdir=paddir), 0)
            cat0 = MOCK.catalogs[0]
            lastid = cat0.nsubhalos - 1
            @test GR.get_haloid(Subhalo(ps, lastid)) == mock_subhalo_haloid(cat0, lastid)
            @test read_subhalos(ps, [:mass]; units=:sim)[:mass] == cat0.msub
            # files that do not match the subfind output throw
            staledir = realtempdir()
            for filename in ("first_indices_halos", "first_indices_subhalos")
                inds = readinds(joinpath(auxdir, filename))
                inds[:, end] .= -1
                GR._write_first_index_file(joinpath(staledir, filename), inds)
            end
            ss = get_snapshot(mock_simulation(MOCK.dir; auxdir=staledir), 0)
            @test_throws "the first index files in the directory auxdir hold 9 subfind files for snapshot 0, which " *
                         "has 10 subfind files" GR.get_haloid(Subhalo(ss, 3))
            # files with the right number of subfind files but other first indices throw
            otherdir = realtempdir()
            for filename in ("first_indices_halos", "first_indices_subhalos")
                inds = readinds(joinpath(auxdir, filename))
                inds[:, 2:end] .+= 1
                GR._write_first_index_file(joinpath(otherdir, filename), inds)
            end
            os = get_snapshot(mock_simulation(MOCK.dir; auxdir=otherdir), 0)
            @test_throws "the first index files in the directory auxdir do not match the subfind output of snapshot 0" GR.get_haloid(
                Subhalo(os, 3),
            )

            # a relative auxdir is relative to the current working directory
            reldir = mock_copy("groups_000", "groups_001", "groups_002")
            rsim = cd(() -> mock_simulation(reldir; auxdir="aux"), reldir)
            @test_logs GR.write_first_indices(rsim; verbose=false)
            @test isfile(joinpath(reldir, "aux", "first_indices_halos"))
        end

        @testset "Values computed once" begin
            c = GR.CacheDict{Int,Int}()
            ncomputed = Threads.Atomic{Int}(0)
            vals = zeros(Int, 64)
            Threads.@threads for i in 1:64
                vals[i] = GR._cached!(c, i % 4) do
                    Threads.atomic_add!(ncomputed, 1)
                    sleep(0.01)
                    return 10(i % 4)
                end
            end
            @test ncomputed[] == 4
            @test vals == [10(i % 4) for i in 1:64]
            # a value whose computation throws is computed again
            @test_throws "failed" GR._cached!(() -> error("failed"), c, 5)
            @test GR._cached!(() -> 50, c, 5) == 50
            @test GR._cached!(() -> 0, c, 5) == 50
        end

        @testset "clear_cache!" begin
            auxdir = realtempdir()
            sim = mock_simulation(MOCK.dir; auxdir)
            s = get_snapshot(sim, 1)
            tree = get_tree(sim)
            @test GR.get_haloid(Subhalo(s, 1)) == mock_subhalo_haloid(cat, 1)
            @test redshift(s) == 2.0
            cache = CRB.get_config(sim).cache
            @test !isempty(cache.snapshots) && !isempty(cache.firstindices) && !isempty(cache.trees)
            # the first indices are read from the headers, since the directory auxdir has no files yet
            @test @atomic(GR._first_indices(s).nknown) < MOCK_NSUBFILES
            # files created through another simulation are used after the cache is cleared
            @test_logs (:info,) (:info,) (:info,) GR.write_first_indices(mock_simulation(MOCK.dir; auxdir))
            @test GR.clear_cache!(sim) === sim
            @test sprint(show, cache) == "GadgetCache()"
            for field in fieldnames(GR.GadgetCache)
                field in (:dir, :binding, :bindlock) || @test isempty(getfield(cache, field))
            end
            @test @atomic(GR._first_indices(s).nknown) == MOCK_NSUBFILES
            @test get_tree(sim) !== tree
            @test get_tree(sim) === get_tree(sim)
        end
    end

    @testset "Merger trees" begin
        @testset "has_tree and get_tree" begin
            sim = mock_simulation(MOCK.dir; auxdir=MOCK.pmtdir)
            @test has_tree(sim)
            @test has_tree(sim; type=:lhalotree)
            @test has_tree(sim; type=:poormanstree)
            @test_throws "the tree type has to be nothing, :poormanstree, or :lhalotree, but is :foo" has_tree(
                sim;
                type=:foo,
            )
            @test_throws "the tree type has to be nothing, :poormanstree, or :lhalotree, but is :foo" get_tree(
                sim;
                type=:foo,
            )
            lhalotree = get_tree(sim; type=:lhalotree)
            pmt = get_tree(sim; type=:poormanstree)
            @test lhalotree isa GR.LHaloMergerTree
            @test pmt isa GR.PoorMansTree
            @test get_tree(sim) === pmt
            @test get_tree(sim; type=:lhalotree) === lhalotree
            @test get_tree(sim; type=:poormanstree) === pmt
            @test get_simulation(lhalotree) == sim
            @test lhalotree.lhalotree == MOCK.lhalotree
            @test sprint(show, MIME"text/plain"(), lhalotree) ==
                  "Merger Tree of Mock\n $(length(MOCK.rel)) halo nodes"
            @test sprint(show, MIME"text/plain"(), pmt) == "Poor Man's Merger Tree of Mock"
            @test repr(pmt) == "Poor Man's Merger Tree of Mock"
            @test repr(CRB.get_tree_node(pmt, Subhalo(get_snapshot(sim, 2), 0))) ==
                  "PoorMansTreeNode(snapshot 2, subhalo 0)"

            # without the Poor Man's Tree, the L-HaloTree is used
            lsim = mock_simulation(MOCK.dir)
            @test get_tree(lsim) isa GR.LHaloMergerTree
            @test !has_tree(lsim; type=:poormanstree)
            @test_throws ArgumentError(
                "there is no directory of the Poor Man's Tree: neither the manager nor the config, with its auxdir, has one",
            ) get_tree(lsim; type=:poormanstree)
            # managers of a single kind of tree
            @test get_tree(mock_simulation(MOCK.dir; trees=:lhalotree)) isa GR.LHaloMergerTree
            psim = mock_simulation(MOCK.dir; trees=:poormanstree, auxdir=MOCK.pmtdir)
            @test has_tree(psim)
            @test get_tree(psim) isa GR.PoorMansTree
            @test get_tree(psim) === get_tree(psim)
            # all managers take the keyword argument type for the trees that they have
            lmanager = GR.LHaloTreeManager()
            pmanager = GR.PoorMansTreeManager()
            @test has_tree(psim, pmanager; type=:poormanstree) && has_tree(psim, pmanager; type=nothing)
            @test get_tree(psim, pmanager; type=:poormanstree) === get_tree(psim)
            @test has_tree(sim, lmanager; type=:lhalotree)
            @test get_tree(sim, lmanager; type=:lhalotree) isa GR.LHaloMergerTree
            @test !has_tree(sim, pmanager; type=:lhalotree)
            @test_throws "the merger tree manager is a PoorMansTreeManager, which has no trees of type :lhalotree" get_tree(
                sim,
                pmanager;
                type=:lhalotree,
            )
            @test !has_tree(sim, lmanager; type=:poormanstree)
            @test_throws "the merger tree manager is a LHaloTreeManager, which has no trees of type :poormanstree" get_tree(
                sim,
                lmanager;
                type=:poormanstree,
            )
            @test_throws "the tree type has to be nothing, :poormanstree, or :lhalotree, but is :foo" has_tree(
                sim,
                lmanager;
                type=:foo,
            )
            @test !has_tree(psim; type=:lhalotree)
            @test_throws "has no trees of type :lhalotree" get_tree(psim; type=:lhalotree)
            @test_throws "the tree type has to be nothing, :poormanstree, or :lhalotree, but is :foo" has_tree(
                sim,
                pmanager;
                type=:foo,
            )
            # the tree files are cached for new manager objects with the same directory
            msim = mock_simulation(MOCK.dir; auxdir=MOCK.pmtdir)
            t1 = get_tree(msim, GR.LHaloTreeManager(; tree_config=mock_tree_config()))
            t2 = get_tree(msim, GR.LHaloTreeManager(; tree_config=mock_tree_config()))
            @test t2.lhalotree === t1.lhalotree
            @test t2.tree_config !== t1.tree_config
            @test get_tree(msim, GR.PoorMansTreeManager()) === get_tree(msim, GR.PoorMansTreeManager())
            @test get_tree(msim, GR.LHaloOrPoorMansTreeManager()) === get_tree(msim, GR.PoorMansTreeManager())
            # the same directory given differently reads the files once
            t3 = get_tree(
                msim,
                cd(() -> GR.LHaloTreeManager(; tree_config=mock_tree_config(), dir="treedata/"), MOCK.dir),
            )
            t4 = get_tree(
                msim,
                GR.LHaloTreeManager(; tree_config=mock_tree_config(), dir=joinpath(MOCK.dir, "treedata")),
            )
            @test t3.lhalotree === t4.lhalotree === t1.lhalotree
            # the default tree config is the one of the halo config of the simulation
            hc = GR.default_halo_config()
            CRB.ConfigManager.add_identifier!(hc, "MCRI", :mymass)
            hsim = GadgetSimulation(MOCK.dir; name="Halo config", halo_config=hc)
            ht = get_tree(hsim, GR.LHaloTreeManager())
            @test ht.tree_config[:mymass] == :m_crit200
            @test get_tree(hsim, GR.LHaloTreeManager()).tree_config === ht.tree_config
            # the default tree config leaves out the fields whose block the halo config does not have
            mt = get_tree(mock_simulation(MOCK.dir), GR.LHaloTreeManager())
            @test haskey(mt.tree_config, :m_crit200) && !haskey(mt.tree_config, :m_mean200)
            @test !haskey(mt.tree_config, :m_tophat)
            @test !isnothing(first_progenitor(Subhalo(get_snapshot(mt.simulation, 2), 0)))

            # the default tree config links the fields to the blocks, whatever their identifiers are
            hc = GR.default_halo_config()
            mmea_units = hc.units[:mmea]
            delete!(hc, "MMEA")
            add_property!(hc, "MMEA", mmea_units, :mmea, :Group_M_Mean200, :M_Mean200)
            CRB.ConfigManager.add_identifier!(hc, "MCRI", :m200)
            usim = GadgetSimulation(MOCK.dir; name="User halo config", halo_config=hc)
            ut = get_tree(usim, GR.LHaloTreeManager())
            @test ut.tree_config[:m200] == ut.tree_config[:mcri] == :m_crit200
            @test ut.tree_config[:mmea] == ut.tree_config[:M_Mean200] == :m_mean200
            @test !haskey(ut.tree_config, :m200_mean)
            ucat = MOCK.catalogs[1]
            unode = get_tree_node(ut, Subhalo(get_snapshot(usim, 1), 16))
            uf = mock_factors(ucat.z, :comoving)
            @test isapprox(read_prop(unode, :m200; units=:comoving), ucat.msub[17] * uf.mass; rtol=1e-6)
            @test isapprox(read_prop(unode, :mmea; units=:comoving), ucat.msub[17] * uf.mass; rtol=1e-6)
            # a halo config without MTOP gives no identifiers of the field m_tophat
            hc = GR.default_halo_config()
            delete!(hc, "MTOP")
            nsim = GadgetSimulation(MOCK.dir; name="No MTOP", halo_config=hc)
            nt = get_tree(nsim, GR.LHaloTreeManager())
            @test !haskey(nt.tree_config, :m_tophat) &&
                  !haskey(nt.tree_config, :mtop) &&
                  !haskey(nt.tree_config, :mvir)
            @test haskey(nt.tree_config, :m_mean200) && haskey(nt.tree_config, :m_crit200)

            # managers with the directories of their files
            dsim = mock_simulation(
                MOCK.dir;
                trees=GR.LHaloTreeManager(;
                    tree_config=mock_tree_config(),
                    dir=joinpath(MOCK.dir, "treedata"),
                ),
            )
            @test has_tree(dsim)
            @test get_tree(dsim).lhalotree == MOCK.lhalotree
            nsim = mock_simulation(
                MOCK.dir;
                trees=GR.LHaloTreeManager(; tree_config=mock_tree_config(), dir=joinpath(MOCK.dir, "trees")),
            )
            @test !has_tree(nsim)
            @test_throws "there is no merger tree directory $(joinpath(MOCK.dir, "trees"))" get_tree(nsim)
            pdsim = mock_simulation(MOCK.dir; trees=GR.PoorMansTreeManager(; dir=MOCK.pmtdir))
            @test has_tree(pdsim)
            @test get_tree(pdsim).dir == MOCK.pmtdir
            pnsim = mock_simulation(MOCK.dir; trees=GR.PoorMansTreeManager(; dir=joinpath(MOCK.dir, "pmt")))
            @test !has_tree(pnsim)
            @test_throws "there is no Poor Man's Tree, a file poormanstree, in $(joinpath(MOCK.dir, "pmt"))" get_tree(
                pnsim,
            )
            # the padding of the snapshot IDs is the one of the snapshot manager only for a SnapshotManager
            osim = mock_simulation(MOCK.dir; auxdir=MOCK.pmtdir, snapshot_manager=OtherSnapshotManager())
            @test_throws "the padding of the snapshot IDs of the Poor Man's Tree is the one of the snapshot manager only for a SnapshotManager; pass it to the PoorMansTreeManager" get_tree(
                osim,
                GR.PoorMansTreeManager(),
            )
            @test get_tree(osim, GR.PoorMansTreeManager(; padding=3)).padding == 3
        end

        @testset "Simulations without merger trees" begin
            dir = realtempdir()
            sim = mock_simulation(dir)
            @test !has_tree(sim)
            @test_throws ArgumentError get_tree(sim)
            @test_throws "there is no merger tree directory treedata or treedata.orig" get_tree(sim)
            mkdir(joinpath(dir, "treedata"))
            @test !has_tree(sim)
            @test_throws ArgumentError get_tree(sim)
            @test_throws "there are no merger tree files trees_<snapnum>.<filenr>" get_tree(sim)
            # merger trees over several files are not supported
            cp(joinpath(MOCK.dir, "treedata", "trees_002.0"), joinpath(dir, "treedata", "trees_002.0"))
            cp(joinpath(MOCK.dir, "treedata", "trees_002.0"), joinpath(dir, "treedata", "trees_002.1"))
            @test has_tree(sim)
            @test_throws "only merger trees in a single file are supported" get_tree(sim)
            # the merger tree in treedata.orig
            origdir = realtempdir()
            mkdir(joinpath(origdir, "treedata.orig"))
            cp(
                joinpath(MOCK.dir, "treedata", "trees_002.0"),
                joinpath(origdir, "treedata.orig", "trees_002.0"),
            )
            @test get_tree(mock_simulation(origdir)).lhalotree == MOCK.lhalotree
            # the kind of tree is chosen once a tree exists
            adir = realtempdir()
            asim = mock_simulation(realtempdir(); auxdir=adir)
            @test_throws "there is no merger tree directory treedata or treedata.orig" get_tree(asim)
            cp(MOCK.pmtdir, adir; force=true)
            @test get_tree(asim) isa GR.PoorMansTree
        end

        @testset "Relations of the $name" for (name, auxdir) in
                                              (("L-HaloTree", nothing), ("Poor Man's Tree", MOCK.pmtdir))
            sim = mock_simulation(MOCK.dir; auxdir)
            tree = get_tree(sim)
            fof = isnothing(auxdir)
            for ((snap, id), rel) in MOCK.rel
                s = get_snapshot(sim, snap)
                subhalo = Subhalo(s, id)
                node = get_tree_node(tree, subhalo)
                @test get_subhalo(node) == subhalo
                @test get_snapshot(node) == s
                @test get_tree(node) === tree
                @test nodekey(first_progenitor(node)) == rel[:firstprog]
                @test nodekey(descendant(node)) == rel[:desc]
                @test nodekey(next_progenitor_sibling(node)) == rel[:nextprog]
                if fof
                    @test nodekey(first_halo_in_fof(node)) == rel[:firstfof]
                    @test nodekey(next_halo_in_fof(node)) == rel[:nextfof]
                end
                @test get_tree_node(tree, subhalo) == node
                @test hash(get_tree_node(tree, subhalo)) == hash(node)
            end
        end

        @testset "Nodes of the L-HaloTree" begin
            sim = mock_simulation(MOCK.dir)
            tree = get_tree(sim)
            s = get_snapshot(sim, 1)
            cat = MOCK.catalogs[1]
            node = get_tree_node(tree, Subhalo(s, 16))
            @test CRB.get_tree_subhalo_identifiers(node) == (; filenr=5, subhalo_index=0)
            @test CRB.get_tree_subhalo_identifiers(tree, Subhalo(s, 16)) == (; filenr=5, subhalo_index=0)
            @test get_subhalo(tree, s, (; filenr=5, subhalo_index=0)) == Subhalo(s, 16)
            @testset "Properties with units=$(repr(units)), unitful=$unitful" for (units, unitful) in (
                (:sim, false),
                (:physical, false),
                (:comoving, true),
            )
                f = mock_factors(cat.z, units)
                lengthunit = unitful ? u"kpc" : 1
                massunit = unitful ? u"Msun" : 1
                # the merger tree holds single-precision values
                @test isapprox(
                    read_prop(node, :pos; units, unitful),
                    cat.spos[:, 17] .* f.pos .* lengthunit;
                    rtol=1e-6,
                )
                @test isapprox(
                    read_prop(node, :m200; units, unitful),
                    cat.msub[17] * f.mass * massunit;
                    rtol=1e-6,
                )
                @test read_prop(node, :len; units, unitful) == 4
                nodes = [get_tree_node(tree, Subhalo(s, id)) for id in (3, 16, 0)]
                @test isapprox(
                    read_prop(nodes, :pos; units, unitful),
                    cat.spos[:, [4, 17, 1]] .* f.pos .* lengthunit;
                    rtol=1e-6,
                )
                @test isapprox(
                    read_prop(nodes, :m200; units, unitful),
                    cat.msub[[4, 17, 1]] .* f.mass .* massunit;
                    rtol=1e-6,
                )
            end
            @test has_prop(node, :m200)
            @test !has_prop(node, :mass)
            @test !has_prop(node, "m200")
            @test_throws "the properties of the nodes are given as Symbols, but \"m200\" is not one" read_prop(
                node,
                "m200",
            )
            @test_throws "the nodes of the merger tree have no property :mass" CRB.read_prop_simunits(
                node,
                :mass,
            )
            # nodes of different merger trees
            othertree = get_tree(mock_simulation(MOCK.dir))
            othernode = get_tree_node(othertree, Subhalo(get_snapshot(get_simulation(othertree), 1), 3))
            @test othernode != get_tree_node(tree, Subhalo(s, 3))
            @test_throws "the nodes have to be nodes of the same merger tree" CRB.read_prop_simunits(
                [node, othernode],
                :pos,
            )
            @test_throws "the values of no nodes cannot be read" CRB.read_prop_simunits(typeof(node)[], :pos)
            # subhalos and snapshots of other simulations
            othersub = Subhalo(get_snapshot(mock_simulation(MOCK.dir), 1), 3)
            @test_throws "the snapshot is not a snapshot of the simulation of the merger tree" get_tree_node(
                tree,
                othersub,
            )
            @test_throws "the snapshot is not a snapshot of the simulation of the merger tree" get_subhalo(
                tree,
                get_snapshot(othersub),
                (; filenr=0, subhalo_index=0),
            )
        end

        @testset "Nodes of the Poor Man's Tree" begin
            sim = mock_simulation(MOCK.dir; auxdir=MOCK.pmtdir)
            tree = get_tree(sim)
            s = get_snapshot(sim, 1)
            node = get_tree_node(tree, Subhalo(s, 16))
            @test node == GR.PoorMansTreeNode(1, 16, tree)
            @test hash(node) == hash(GR.PoorMansTreeNode(1, 16, tree))
            @test node != GR.PoorMansTreeNode(1, 15, tree)
            othertree = get_tree(mock_simulation(MOCK.dir; auxdir=MOCK.pmtdir))
            @test node != GR.PoorMansTreeNode(1, 16, othertree)
            @test CRB.get_tree_subhalo_identifiers(node) == (; subhaloid=16)
            @test !has_prop(node, :pos)
            @test !has_prop(node, "pos")
            @test_throws "the nodes of a Poor Man's Tree have no properties" CRB.read_prop_simunits(
                node,
                :pos,
            )
            @test_throws "the nodes of a Poor Man's Tree have no properties" CRB.convert_halonode_prop(
                1,
                :pos,
                tree,
                1;
                units=:physical,
                unitful=false,
            )
            @test sprint(show, MIME"text/plain"(), node) == "Poor Man's Merger Tree Node at z = 2.0 in Mock"
            # the time of a non-cosmological simulation is printed instead of the redshift
            isim = mock_simulation(
                set_mock_h0!(mock_copy("snapdir_001"), 1.0);
                cosmological=false,
                auxdir=MOCK.pmtdir,
            )
            inode = GR.PoorMansTreeNode(1, 0, get_tree(isim))
            t = simulation_time(get_snapshot(isim, 1); unitful=true)
            @test sprint(show, MIME"text/plain"(), inode) ==
                  "Poor Man's Merger Tree Node at t = $(round(ustrip(t); sigdigits=4) * unit(t)) in Mock"
            othersub = Subhalo(get_snapshot(mock_simulation(MOCK.dir), 1), 3)
            @test_throws "the subhalo is not a subhalo of the simulation of the merger tree" get_tree_node(
                tree,
                othersub,
            )
            # nodes outside of the files
            @test_throws "is not one of the 23 subhalos" first_progenitor(GR.PoorMansTreeNode(1, 23, tree))
            @test_throws "of the Poor Man's Tree does not exist" descendant(GR.PoorMansTreeNode(4, 0, tree))
            # the subhalos of the last snapshot have no descendants and no file sub_desc
            @test tree.lastsnapshotid == 2
            @test !isfile(joinpath(MOCK.pmtdir, "sub_desc_002"))
            @test isnothing(descendant(GR.PoorMansTreeNode(2, 0, tree)))
            mktempdir() do dir
                cp(MOCK.pmtdir, dir; force=true)
                rm(joinpath(dir, "sub_desc_001"))
                dtree = get_tree(mock_simulation(MOCK.dir; auxdir=dir))
                @test_throws "the file $(joinpath(dir, "sub_desc_001")) of the Poor Man's Tree does not exist" descendant(
                    GR.PoorMansTreeNode(1, 0, dtree),
                )
                foreach(f -> startswith(f, "sub_firstprog") && rm(joinpath(dir, f)), readdir(dir))
                @test_throws "the Poor Man's Tree in $dir has no files sub_firstprog of first progenitors" get_tree(
                    mock_simulation(MOCK.dir; auxdir=dir),
                )
            end
        end
    end
end
