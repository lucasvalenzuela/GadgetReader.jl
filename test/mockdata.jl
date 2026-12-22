# Mock output of a Gadget simulation, written at test time into a directory:
# - particle snapshots in Gadget format 2 in `snapdir_XXX/snap_XXX.N`, with gas (MASS block) and dark matter (mass in
#   the header), for the snapshots 0, 1, 2, and 4 (snapshot 3 does not exist);
# - subfind output in `groups_XXX/sub_XXX.N` for the snapshots 0, 1, and 2 (not 4), with `MOCK_NSUBFILES` files each;
# - an L-HaloTree file `treedata/trees_002.0` of the subhalos of the subfind output, with friends-of-friends groups;
# - the files of a Poor Man's Tree with the same relations in a separate directory.
#
# All values follow from the functions below, so the tests compare the values read by GadgetReader with the
# catalogs returned by `mock_catalog`.

using GadgetIO: GadgetIO, HaloID, InfoLine, SnapshotHeader, write_block, write_header, write_info_block
using LHaloTreeReader: LHaloTreeReader, LHaloNodeData, LHaloTree, write_tree
using Logging: Logging
using StaticArrays: SVector
using GadgetReader.CosmoReaderBase.ConfigManager:
    PropertyConfig, ParticleTypeConfig, add_particle_type!, add_property!

const MOCK_H0 = 0.7
const MOCK_OMEGA_0 = 0.3
const MOCK_BOXSIZE = 1000.0
const MOCK_DM_MASS = 0.05
const MOCK_REDSHIFTS = Dict(0 => 3.0, 1 => 2.0, 2 => 1.0, 4 => 0.0)
const MOCK_SNAPSHOTS = [0, 1, 2, 4]
const MOCK_SUBSNAPSHOTS = [0, 1, 2]
const MOCK_NSNAPFILES = 2
const MOCK_NSUBFILES = 10
const MOCK_ROWNAMES = (:gas, :dm, :type2, :type3, :stars, :bh)

# The number of halos at a snapshot and the number of subhalos of the halo `h` (0-based). The numbers of halos and
# subhalos decrease with time, so that subhalos have several progenitors. Halo 1 has no subhalos; it shares the first
# subfind file with halo 0, since a file cannot have empty blocks.
mock_nhalos(snap) = 16 - 2 * min(snap, 2)
mock_nsub(h) = h == 0 ? 3 : h == 1 ? 0 : h % 3 == 1 ? 2 : h % 5 == 3 ? 3 : 1

# The rank of a subhalo in its halo determines its offset from the halo center and its parent subhalo.
const MOCK_SUBHALO_OFFSET = 8.0f0

"""
    mock_catalog(snap)

The halos, subhalos, and particles of the snapshot in simulation units. Halo and subhalo IDs are 0-based, and the
arrays are indexed by `id + 1`. The halos are distributed over the subfind files, at least one per file, and the
subhalos of a halo are in its file. Each subhalo has two gas and two dark matter particles placed symmetrically
around its center, each halo has one further particle of each type, and the snapshot has three gas and three dark
matter particles outside of halos, which are the first particles.
"""
function mock_catalog(snap)
    nh = mock_nhalos(snap)
    nfiles = MOCK_NSUBFILES
    halofile = [f for f in 0:(nfiles - 1) for _ in 1:(1 + (f < nh - nfiles))]
    nsub = [mock_nsub(h) for h in 0:(nh - 1)]
    fsub = [0; cumsum(nsub)[1:(end - 1)]]
    ns = sum(nsub)
    gpos = Float32[
        j == 1 ? 50 + 55h + 2snap : j == 2 ? 500 + 20 * (h % 7) : 300 + 30 * (h % 5) for
        j in 1:3, h in 0:(nh - 1)
    ]
    mcri = Float32[1 + h + snap / 10 for h in 0:(nh - 1)]
    glen = 4 .* nsub .+ 2
    goff = [0; cumsum(glen)[1:(end - 1)]]

    grnr = [h for h in 0:(nh - 1) for _ in 1:nsub[h + 1]]
    rank = [k for h in 0:(nh - 1) for k in 0:(nsub[h + 1] - 1)]
    ssub = [k == 2 ? 1 : 0 for k in rank]
    spos =
        Float32[gpos[j, grnr[i] + 1] + (j == 1 ? MOCK_SUBHALO_OFFSET * rank[i] : 0) for j in 1:3, i in 1:ns]
    msub = Float32[0.5 + i / 10 + snap / 100 for i in 0:(ns - 1)]
    smst = Float32[j == 1 ? msub[i] / 5 : j == 2 ? 4msub[i] / 5 : 0 for j in 1:6, i in 1:ns]
    slen = fill(4, ns)
    soff = [goff[grnr[i] + 1] + 4rank[i] for i in 1:ns]
    subfile = halofile[grnr .+ 1]

    gaspos = Vector{Vector{Float32}}()
    dmpos = Vector{Vector{Float32}}()
    gasid(n) = n
    dmid(n) = 1_000_000 + n
    for j in 1:3
        push!(gaspos, Float32[900 + 10j, 900, 100j])
        push!(dmpos, Float32[100j, 950, 900 + 10j])
    end
    pids = Int[]
    dgas = Float32[1, 0.5, 0.25]
    ddm = Float32[0.5, 1, 0.75]
    for h in 0:(nh - 1)
        for i in fsub[h + 1]:(fsub[h + 1] + nsub[h + 1] - 1)
            sp = spos[:, i + 1]
            push!(gaspos, sp .+ dgas, sp .- dgas)
            push!(dmpos, sp .+ ddm, sp .- ddm)
            append!(
                pids,
                [
                    gasid(length(gaspos) - 1),
                    gasid(length(gaspos)),
                    dmid(length(dmpos) - 1),
                    dmid(length(dmpos)),
                ],
            )
        end
        push!(gaspos, gpos[:, h + 1] .+ Float32[0, 3, 0])
        push!(dmpos, gpos[:, h + 1] .+ Float32[0, 0, 3])
        append!(pids, [gasid(length(gaspos)), dmid(length(dmpos))])
    end
    ngas, ndm = length(gaspos), length(dmpos)
    gas = (;
        id=UInt32.(gasid.(1:ngas)),
        pos=reduce(hcat, gaspos),
        vel=reduce(hcat, gaspos) ./ 10 .- 50.0f0,
        mass=Float32[0.01 * (1 + n % 3) for n in 1:ngas],
    )
    dm = (; id=UInt32.(dmid.(1:ndm)), pos=reduce(hcat, dmpos), vel=reduce(hcat, dmpos) ./ 20 .+ 10.0f0)

    return (;
        snap,
        z=MOCK_REDSHIFTS[snap],
        nhalos=nh,
        nsubhalos=ns,
        halofile,
        nsub,
        fsub,
        gpos,
        mcri,
        glen,
        goff,
        grnr,
        rank,
        ssub,
        spos,
        msub,
        smst,
        slen,
        soff,
        subfile,
        pids,
        gas,
        dm,
    )
end

# The HaloID of the halo or subhalo with the 0-based ID `id`, given the files of all halos or subhalos.
function mock_haloid(files, id)
    file = files[id + 1]
    return HaloID(file, id - findfirst(==(file), files) + 2)
end

mock_halo_haloid(cat, id) = mock_haloid(cat.halofile, id)
mock_subhalo_haloid(cat, id) = mock_haloid(cat.subfile, id)

function _mock_header(z, npart, nall, num_files, massarr=zeros(6))
    h = SnapshotHeader()
    h.npart = Int32.(npart)
    h.nall = UInt32.(nall)
    h.massarr = Float64.(massarr)
    h.time = 1 / (1 + z)
    h.z = z
    h.num_files = num_files
    h.boxsize = MOCK_BOXSIZE
    h.omega_0 = MOCK_OMEGA_0
    h.omega_l = 1 - MOCK_OMEGA_0
    h.h0 = MOCK_H0
    return h
end

function write_mock_snapshot(dir, cat)
    padded = lpad(cat.snap, 3, '0')
    snapdir = joinpath(dir, "snapdir_$padded")
    mkpath(snapdir)
    info = [
        InfoLine("POS", Float32, Int32(3), Int32[1, 1, 0, 0, 0, 0]),
        InfoLine("VEL", Float32, Int32(3), Int32[1, 1, 0, 0, 0, 0]),
        InfoLine("ID", UInt32, Int32(1), Int32[1, 1, 0, 0, 0, 0]),
        InfoLine("MASS", Float32, Int32(1), Int32[1, 0, 0, 0, 0, 0]),
    ]
    (; gas, dm) = cat
    nall = [length(gas.id), length(dm.id), 0, 0, 0, 0]
    for file in 0:(MOCK_NSNAPFILES - 1)
        ig = mock_snapfile_indices(length(gas.id), file)
        id = mock_snapfile_indices(length(dm.id), file)
        h = _mock_header(
            cat.z,
            [length(ig), length(id), 0, 0, 0, 0],
            nall,
            MOCK_NSNAPFILES,
            [0, MOCK_DM_MASS, 0, 0, 0, 0],
        )
        open(joinpath(snapdir, "snap_$padded.$file"), "w") do f
            write_header(f, h)
            write_info_block(f, info)
            write_block(f, hcat(gas.pos[:, ig], dm.pos[:, id]), "POS")
            write_block(f, hcat(gas.vel[:, ig], dm.vel[:, id]), "VEL")
            write_block(f, vcat(gas.id[ig], dm.id[id]), "ID")
            write_block(f, gas.mass[ig], "MASS")
        end
    end
    return nothing
end

"""
    write_mock_format1(dir, cat)

Writes the dark matter particles of the catalog in Gadget format 1 into the single file `snap_XXX` in `dir`, with
the blocks POS, VEL, ID, and MASS of the default info lines of format 1.
"""
function write_mock_format1(dir, cat)
    (; dm) = cat
    n = length(dm.id)
    h = _mock_header(cat.z, [0, n, 0, 0, 0, 0], [0, n, 0, 0, 0, 0], 1)
    open(joinpath(dir, "snap_$(lpad(cat.snap, 3, '0'))"), "w") do f
        write_header(f, h; snap_format=1)
        write_block(f, dm.pos; snap_format=1)
        write_block(f, dm.vel; snap_format=1)
        write_block(f, dm.id; snap_format=1)
        write_block(f, fill(Float32(MOCK_DM_MASS), n); snap_format=1)
    end
    return nothing
end

"""
    set_mock_h0!(dir, h0)

Sets the Hubble parameter in the headers of the particle and subfind files in the directory `dir` and its
subdirectories to `h0`.
"""
function set_mock_h0!(dir, h0)
    for (root, _, files) in walkdir(dir), file in files
        contains(file, r"^(snap|sub)_\d+(\.\d+)?$") || continue
        path = joinpath(root, file)
        h = GadgetIO.read_header(path)
        h.h0 = h0
        Logging.with_logger(Logging.NullLogger()) do
            return open(io -> write_header(io, h), path, "r+")
        end
    end
    return dir
end

"""
    write_mock_perfile_info_snapshot(dir; files=([3, 2, 0, 0, 0, 0], [2, 2, 0, 0, 2, 0]))

Writes snapshot 0 into the files `dir/snapdir_000/snap_000.0` and `snap_000.1` with info blocks as Gadget writes
them: the info block of each file marks only the types that the file has particles of. `files` gives the numbers of
particles of each type in the two files, whose IDs are `101:n` and `201:n`. The dark matter has its mass in the
header, and the gas and the stars have the masses 1 in the block MASS. The stars have the blocks AGE = 0.5 and Zs with
11 values per star, which only the files with stars have. By default, the first file has 3 gas and 2 dark matter
particles, and the second file 2 gas, 2 dark matter, and 2 star particles.
"""
function write_mock_perfile_info_snapshot(dir; files=([3, 2, 0, 0, 0, 0], [2, 2, 0, 0, 2, 0]))
    snapdir = joinpath(dir, "snapdir_000")
    mkpath(snapdir)
    for (i, npart) in enumerate(files)
        h = _mock_header(0.0, npart, sum(files), 2, [0, MOCK_DM_MASS, 0, 0, 0, 0])
        present = Int32.(npart .> 0)
        info = [
            InfoLine("POS", Float32, Int32(3), present),
            InfoLine("ID", UInt32, Int32(1), present),
            InfoLine("MASS", Float32, Int32(1), present .* Int32[1, 0, 1, 1, 1, 1]),
        ]
        nstars = npart[5]
        nstars > 0 && push!(info, InfoLine("AGE", Float32, Int32(1), Int32[0, 0, 0, 0, 1, 0]))
        nstars > 0 && push!(info, InfoLine("Zs", Float32, Int32(11), Int32[0, 0, 0, 0, 1, 0]))
        n = sum(npart)
        open(joinpath(snapdir, "snap_000.$(i - 1)"), "w") do f
            write_header(f, h)
            write_info_block(f, info)
            write_block(f, Float32.(MOCK_BOXSIZE .* rand(3, n)), "POS")
            write_block(f, UInt32.((1:n) .+ 100i), "ID")
            npart[1] + nstars > 0 && write_block(f, ones(Float32, npart[1] + nstars), "MASS")
            nstars > 0 && write_block(f, fill(0.5f0, nstars), "AGE")
            nstars > 0 && write_block(f, ones(Float32, 11, nstars), "Zs")
        end
    end
    return nothing
end

"""
    write_mock_format1_files(dir)

Writes snapshot 0 in Gadget format 1 into the files `dir/snapdir_000/snap_000.0` and `snap_000.1`, as Gadget writes
them: a block is in a file only if the file has particles of its types. The first file has 2 gas, 2 dark matter, and
2 star particles, the second file 2 gas and 2 dark matter particles. The gas and the dark matter have their masses in
the header, so that the block MASS has the masses 7 of the stars and only the first file has it. The gas has the
blocks U = 1, RHO = 2, HSML = 3, and SFR = 4, and the stars the block AGE = 0.5.
"""
function write_mock_format1_files(dir)
    snapdir = joinpath(dir, "snapdir_000")
    mkpath(snapdir)
    files = ([2, 2, 0, 0, 2, 0], [2, 2, 0, 0, 0, 0])
    for (i, npart) in enumerate(files)
        h = _mock_header(0.0, npart, sum(files), 2, [0.01, MOCK_DM_MASS, 0, 0, 0, 0])
        h.flag_sfr = 1
        h.flag_stellarage = 1
        n, ngas, nstars = sum(npart), npart[1], npart[5]
        open(joinpath(snapdir, "snap_000.$(i - 1)"), "w") do f
            write_header(f, h; snap_format=1)
            write_block(f, Float32.(MOCK_BOXSIZE .* rand(3, n)); snap_format=1)
            write_block(f, zeros(Float32, 3, n); snap_format=1)
            write_block(f, UInt32.((1:n) .+ 100i); snap_format=1)
            nstars > 0 && write_block(f, fill(7.0f0, nstars); snap_format=1)
            for value in 1:4
                write_block(f, fill(Float32(value), ngas); snap_format=1)
            end
            nstars > 0 && write_block(f, fill(0.5f0, nstars); snap_format=1)
        end
    end
    return nothing
end

"""
    write_mock_subfind_without_halos(dir, snap)

Writes the subfind output of snapshot `snap` without halos and subhalos into the single file
`dir/groups_<snap>/sub_<snap>`, which has the header and the info block of the mock subfind output.
"""
function write_mock_subfind_without_halos(dir, snap)
    subdir = joinpath(dir, "groups_$(lpad(snap, 3, '0'))")
    mkpath(subdir)
    open(joinpath(subdir, "sub_$(lpad(snap, 3, '0'))"), "w") do f
        write_header(f, _mock_header(0.0, zeros(6), zeros(6), 1))
        write_info_block(f, MOCK_SUBFIND_INFO)
    end
    return nothing
end

"""
    write_mock_format1_masses(dir; massblock)

Writes snapshot 0 in Gadget format 1 with gas into `dir/snap_000`. For `massblock=false`, the 4 gas and 3 dark matter
particles have their masses in the header, so that the file has no block MASS, and the gas has the blocks U = 1:4,
RHO = 10:40, and HSML = 100:400. For `massblock=true`, the 2 gas, 3 dark matter, and 2 star particles are written,
the dark matter with its mass in the header and the gas and the stars with the masses 1:2 and 7:8 in the block MASS,
and the gas has the blocks U = 1:2, RHO = 3:4, and HSML = 5:6.
"""
function write_mock_format1_masses(dir; massblock::Bool)
    npart = massblock ? [2, 3, 0, 0, 2, 0] : [4, 3, 0, 0, 0, 0]
    massarr = massblock ? [0, MOCK_DM_MASS, 0, 0, 0, 0] : [0.01, MOCK_DM_MASS, 0, 0, 0, 0]
    h = _mock_header(0.0, npart, npart, 1, massarr)
    n, ngas = sum(npart), npart[1]
    open(joinpath(dir, "snap_000"), "w") do f
        write_header(f, h; snap_format=1)
        write_block(f, Float32.(MOCK_BOXSIZE .* rand(3, n)); snap_format=1)
        write_block(f, zeros(Float32, 3, n); snap_format=1)
        write_block(f, UInt32.(1:n); snap_format=1)
        massblock && write_block(f, Float32[1, 2, 7, 8]; snap_format=1)
        for values in (massblock ? (1:2, 3:4, 5:6) : (1:4, 10:10:40, 100:100:400))
            write_block(f, Float32.(values); snap_format=1)
        end
    end
    return nothing
end

"""
    write_mock_partly_empty_snapshot(dir)

Writes snapshot 0 into `dir/snapdir_000/snap_000.0` and `snap_000.1` with the blocks POS and ID: the first file has
3 gas particles with the IDs 1:3 and 2 dark matter particles with the IDs 4:5, the second file has no gas and 2 dark
matter particles with the IDs 6:7, and there are no other particles. The dark matter has its mass in the header.
"""
function write_mock_partly_empty_snapshot(dir)
    snapdir = joinpath(dir, "snapdir_000")
    mkpath(snapdir)
    info = [
        InfoLine("POS", Float32, Int32(3), Int32[1, 1, 0, 0, 0, 0]),
        InfoLine("ID", UInt32, Int32(1), Int32[1, 1, 0, 0, 0, 0]),
    ]
    nall = [3, 4, 0, 0, 0, 0]
    firstid = 0
    for (file, (ngas, ndm)) in enumerate(((3, 2), (0, 2)))
        n = ngas + ndm
        h = _mock_header(0.0, [ngas, ndm, 0, 0, 0, 0], nall, 2, [0, MOCK_DM_MASS, 0, 0, 0, 0])
        open(joinpath(snapdir, "snap_000.$(file - 1)"), "w") do f
            write_header(f, h)
            write_info_block(f, info)
            write_block(f, Float32.(MOCK_BOXSIZE .* rand(3, n)), "POS")
            write_block(f, UInt32.(firstid .+ (1:n)), "ID")
        end
        firstid += n
    end
    return nothing
end

"""
    write_mock_keyed_snapshot(dir; bits=2)

Writes snapshot 0 of a centered simulation, with gas particles whose positions are in the box from `-L/2` to `L/2`
for `L = MOCK_BOXSIZE`, into `dir/snapdir_000/snap_000.N`, together with the Peano-Hilbert key files of the
particles. The keys are those of a grid of `2^bits` cells per dimension over the box shifted to the corner, from
`0` to `L`, as OpenGadget3 writes them for centered simulations. Each cell has three particles, which are sorted by
their keys; the first file has the particles of the first half of the keys. Returns the IDs and positions of the particles.
"""
function write_mock_keyed_snapshot(dir; bits=2)
    snapdir = joinpath(dir, "snapdir_000")
    mkpath(snapdir)
    L = MOCK_BOXSIZE
    ncells = 2^bits
    # three particles in each cell, away from its borders
    cells = [[i, j, k] for i in 0:(ncells - 1) for j in 0:(ncells - 1) for k in 0:(ncells - 1) for _ in 1:3]
    n = length(cells)
    fracs(m) = [0.2, 0.5, 0.8][mod1.(m .+ (0:2), 3)]
    pos = Float32.(reduce(hcat, [(c .+ fracs(m)) .* (L / ncells) .- L / 2 for (m, c) in pairs(cells)]))
    keys = [GadgetIO.peano_hilbert_key(bits, c...) for c in cells]
    order = sortperm(keys)
    pos = pos[:, order]
    keys = keys[order]
    ids = UInt32.(1:n)
    nkeys = ncells^3
    filekeys = [0:(nkeys ÷ 2 - 1), (nkeys ÷ 2):(nkeys - 1)]
    info = [
        InfoLine("POS", Float32, Int32(3), Int32[1, 0, 0, 0, 0, 0]),
        InfoLine("ID", UInt32, Int32(1), Int32[1, 0, 0, 0, 0, 0]),
    ]
    keyinfo = [
        InfoLine("KEY", UInt64, Int32(1), Int32[1, 0, 0, 0, 0, 0]),
        InfoLine("NKEY", UInt32, Int32(1), Int32[1, 0, 0, 0, 0, 0]),
        InfoLine("OKEY", UInt32, Int32(1), Int32[1, 0, 0, 0, 0, 0]),
    ]
    for (file, fkeys) in zip(0:1, filekeys)
        inds = findall(in(fkeys), keys)
        h = _mock_header(0.0, [length(inds), 0, 0, 0, 0, 0], [n, 0, 0, 0, 0, 0], 2)
        filename = joinpath(snapdir, "snap_000.$file")
        open(filename, "w") do f
            write_header(f, h)
            write_info_block(f, info)
            write_block(f, pos[:, inds], "POS")
            write_block(f, ids[inds], "ID")
        end
        # the keys of the file with their numbers of particles and the offsets of their first particles
        filekeylist = unique(keys[inds])
        nkey = UInt32[count(==(k), keys[inds]) for k in filekeylist]
        okey = UInt32[findfirst(==(k), keys[inds]) - 1 for k in filekeylist]
        # the header of a key file has the numbers of keys as npart, the corner of the domain as the first three
        # masses and the factor from positions to cells as the fourth, and the bits of the keys as flag_feedback
        kh = _mock_header(
            0.0,
            [length(filekeylist), 0, 0, 0, 0, 0],
            [nkeys, 0, 0, 0, 0, 0],
            2,
            [0, 0, 0, ncells / L, 0, 0],
        )
        kh.flag_feedback = bits
        open(filename * ".key", "w") do f
            write_header(f, kh)
            write_info_block(f, keyinfo)
            write_block(f, UInt64.(filekeylist), "KEY")
            write_block(f, nkey, "NKEY")
            write_block(f, okey, "OKEY")
        end
    end
    open(joinpath(snapdir, "snap_000.key.index"), "w") do f
        write(f, Int32(2))
        write(f, UInt64[first(k) for k in filekeys])
        write(f, UInt64[last(k) for k in filekeys])
        write(f, UInt32[0, 1])
    end
    return (; ids, pos)
end

"""
    write_mock_format1_gas(dir, cat)

Writes the gas and dark matter particles of the catalog in Gadget format 1 into the single file `snap_XXX` in `dir`,
with the blocks of the default info lines of format 1 for a snapshot with gas, without star formation: POS, VEL, ID,
MASS (of the gas, since the dark matter has its mass in the header), U, RHO, and HSML. The internal energies,
densities, and smoothing lengths of the gas particles are `1:n`, `2 .* (1:n)`, and `3 .* (1:n)`.
"""
function write_mock_format1_gas(dir, cat)
    (; gas, dm) = cat
    ng, nd = length(gas.id), length(dm.id)
    h = _mock_header(cat.z, [ng, nd, 0, 0, 0, 0], [ng, nd, 0, 0, 0, 0], 1, [0, MOCK_DM_MASS, 0, 0, 0, 0])
    open(joinpath(dir, "snap_$(lpad(cat.snap, 3, '0'))"), "w") do f
        write_header(f, h; snap_format=1)
        write_block(f, hcat(gas.pos, dm.pos); snap_format=1)
        write_block(f, hcat(gas.vel, dm.vel); snap_format=1)
        write_block(f, vcat(gas.id, dm.id); snap_format=1)
        write_block(f, gas.mass; snap_format=1)
        for factor in 1:3
            write_block(f, Float32.(factor .* (1:ng)); snap_format=1)
        end
    end
    return nothing
end

# The indices of the particles of a type in the snapshot file `file`, which holds every `MOCK_NSNAPFILES`th particle.
mock_snapfile_indices(n, file) = (file + 1):MOCK_NSNAPFILES:n

# The particles of a type in the order in which they are read from the snapshot files.
function mock_file_order(p)
    n = length(p.id)
    inds = reduce(vcat, [collect(mock_snapfile_indices(n, file)) for file in 0:(MOCK_NSNAPFILES - 1)])
    return map(v -> v isa AbstractMatrix ? v[:, inds] : v[inds], p)
end

const MOCK_SUBFIND_INFO = [
    InfoLine("GPOS", Float32, Int32(3), Int32[1, 0, 0, 0, 0, 0]),
    InfoLine("MCRI", Float32, Int32(1), Int32[1, 0, 0, 0, 0, 0]),
    InfoLine("FSUB", UInt32, Int32(1), Int32[1, 0, 0, 0, 0, 0]),
    InfoLine("NSUB", UInt32, Int32(1), Int32[1, 0, 0, 0, 0, 0]),
    InfoLine("GLEN", UInt32, Int32(1), Int32[1, 0, 0, 0, 0, 0]),
    InfoLine("GOFF", UInt32, Int32(1), Int32[1, 0, 0, 0, 0, 0]),
    InfoLine("SPOS", Float32, Int32(3), Int32[0, 1, 0, 0, 0, 0]),
    InfoLine("MSUB", Float32, Int32(1), Int32[0, 1, 0, 0, 0, 0]),
    InfoLine("SMST", Float32, Int32(6), Int32[0, 1, 0, 0, 0, 0]),
    InfoLine("GRNR", UInt32, Int32(1), Int32[0, 1, 0, 0, 0, 0]),
    InfoLine("SSUB", UInt32, Int32(1), Int32[0, 1, 0, 0, 0, 0]),
    InfoLine("SLEN", UInt32, Int32(1), Int32[0, 1, 0, 0, 0, 0]),
    InfoLine("SOFF", UInt32, Int32(1), Int32[0, 1, 0, 0, 0, 0]),
    InfoLine("PID", UInt32, Int32(1), Int32[0, 0, 1, 0, 0, 0]),
]

function write_mock_subfind(dir, cat)
    padded = lpad(cat.snap, 3, '0')
    subdir = joinpath(dir, "groups_$padded")
    mkpath(subdir)
    nall = [cat.nhalos, cat.nsubhalos, length(cat.pids), 0, 0, 0]
    for file in 0:(MOCK_NSUBFILES - 1)
        hs = findall(==(file), cat.halofile)
        ss = findall(==(file), cat.subfile)
        pidrange = (cat.goff[first(hs)] + 1):(cat.goff[last(hs)] + cat.glen[last(hs)])
        h = _mock_header(cat.z, [length(hs), length(ss), length(pidrange), 0, 0, 0], nall, MOCK_NSUBFILES)
        open(joinpath(subdir, "sub_$padded.$file"), "w") do f
            write_header(f, h)
            write_info_block(f, MOCK_SUBFIND_INFO)
            write_block(f, cat.gpos[:, hs], "GPOS")
            write_block(f, cat.mcri[hs], "MCRI")
            write_block(f, UInt32.(cat.fsub[hs]), "FSUB")
            write_block(f, UInt32.(cat.nsub[hs]), "NSUB")
            write_block(f, UInt32.(cat.glen[hs]), "GLEN")
            write_block(f, UInt32.(cat.goff[hs]), "GOFF")
            write_block(f, cat.spos[:, ss], "SPOS")
            write_block(f, cat.msub[ss], "MSUB")
            write_block(f, cat.smst[:, ss], "SMST")
            write_block(f, UInt32.(cat.grnr[ss]), "GRNR")
            write_block(f, UInt32.(cat.ssub[ss]), "SSUB")
            write_block(f, UInt32.(cat.slen[ss]), "SLEN")
            write_block(f, UInt32.(cat.soff[ss]), "SOFF")
            write_block(f, UInt32.(cat.pids[pidrange]), "PID")
        end
    end
    return nothing
end

"""
    mock_relations(catalogs)

The merger tree of the subhalos of the snapshots `MOCK_SUBSNAPSHOTS`, as a `Dict` from the key `(snap, id)` of each
subhalo to the keys of its related subhalos (`nothing` for none): `desc`, `firstprog`, `nextprog`, `firstfof`, and
`nextfof`. The subhalo `id` at a snapshot descends into the subhalo `fld(id * n′, n)` at the next snapshot, where `n`
and `n′` are the numbers of subhalos at the two snapshots. The progenitors of a subhalo are ordered by their IDs, and
the friends-of-friends group of a subhalo consists of the subhalos of its halo.
"""
function mock_relations(catalogs)
    rel = Dict{Tuple{Int,Int},Dict{Symbol,Union{Nothing,Tuple{Int,Int}}}}()
    progs = Dict{Tuple{Int,Int},Vector{Tuple{Int,Int}}}()
    for (k, snap) in pairs(MOCK_SUBSNAPSHOTS)
        cat = catalogs[snap]
        nextcat = k < length(MOCK_SUBSNAPSHOTS) ? catalogs[MOCK_SUBSNAPSHOTS[k + 1]] : nothing
        for id in 0:(cat.nsubhalos - 1)
            desc = isnothing(nextcat) ? nothing : (nextcat.snap, fld(id * nextcat.nsubhalos, cat.nsubhalos))
            h = cat.grnr[id + 1]
            first = cat.fsub[h + 1]
            last = first + cat.nsub[h + 1] - 1
            rel[(snap, id)] = Dict(
                :desc => desc,
                :firstfof => (snap, first),
                :nextfof => id < last ? (snap, id + 1) : nothing,
                :firstprog => nothing,
                :nextprog => nothing,
            )
            isnothing(desc) || push!(get!(progs, desc, Tuple{Int,Int}[]), (snap, id))
        end
    end
    for (desc, ps) in progs
        sort!(ps)
        rel[desc][:firstprog] = first(ps)
        for i in 1:(length(ps) - 1)
            rel[ps[i]][:nextprog] = ps[i + 1]
        end
    end
    return rel
end

# The trees of the merger tree: the sets of subhalos connected by descendants or friends-of-friends groups.
function _mock_trees(rel)
    parent = Dict(key => key for key in keys(rel))
    find(key) = parent[key] == key ? key : (parent[key] = find(parent[key]))
    unite(a, b) = (parent[find(a)] = find(b))
    for (key, r) in rel
        isnothing(r[:desc]) || unite(key, r[:desc])
        unite(key, r[:firstfof])
    end
    groups = Dict{Tuple{Int,Int},Vector{Tuple{Int,Int}}}()
    for key in keys(rel)
        push!(get!(groups, find(key), Tuple{Int,Int}[]), key)
    end
    # the subhalos of a tree from the last snapshot on, and the trees in the order of their first subhalo
    trees = [sort!(g; by=key -> (-key[1], key[2])) for g in values(groups)]
    return sort!(trees; by=t -> (-first(t)[1], first(t)[2]))
end

function write_mock_lhalotree(dir, catalogs, rel)
    trees = _mock_trees(rel)
    keys = reduce(vcat, trees)
    index = Dict(key => i for (i, key) in pairs(keys))
    ind(key) = isnothing(key) ? Int32(-1) : Int32(index[key])
    halos = map(keys) do key
        snap, id = key
        cat = catalogs[snap]
        r = rel[key]
        haloid = mock_subhalo_haloid(cat, id)
        LHaloNodeData(
            ind(r[:desc]),
            ind(r[:firstprog]),
            ind(r[:nextprog]),
            ind(r[:firstfof]),
            ind(r[:nextfof]),
            Int32(cat.slen[id + 1]),
            cat.msub[id + 1],
            cat.msub[id + 1],
            cat.msub[id + 1],
            SVector{3,Float32}(cat.spos[:, id + 1]),
            SVector{3,Float32}(0, 0, 0),
            1.0f0,
            1.0f0,
            SVector{3,Float32}(0, 0, 0),
            UInt64(cat.pids[cat.soff[id + 1] + 1]),
            Int32(snap),
            Int32(haloid.file),
            Int32(haloid.id - 1),
            cat.msub[id + 1] / 2,
        )
    end
    ntrees = length.(trees)
    halostart = Int32.([1; cumsum(ntrees)[1:(end - 1)] .+ 1])
    lhalotree = LHaloTree{LHaloNodeData}(halos, halostart, Int32.(ntrees))
    treedir = joinpath(dir, "treedata")
    mkpath(treedir)
    write_tree(joinpath(treedir, "trees_$(lpad(last(MOCK_SUBSNAPSHOTS), 3, '0')).0"), lhalotree)
    return lhalotree
end

function write_mock_poormanstree(cachedir, catalogs, rel)
    mkpath(cachedir)
    touch(joinpath(cachedir, "poormanstree"))
    for snap in MOCK_SUBSNAPSHOTS
        nsub = catalogs[snap].nsubhalos
        for (name, relation) in (("firstprog", :firstprog), ("desc", :desc), ("nextprog", :nextprog))
            # Gadget writes no descendants for the last snapshot, so the tree has no file sub_desc for it
            name == "desc" && snap == last(MOCK_SUBSNAPSHOTS) && continue
            related = [rel[(snap, id)][relation] for id in 0:(nsub - 1)]
            open(joinpath(cachedir, "sub_$(name)_$(lpad(snap, 3, '0'))"), "w") do f
                write(f, Int32(nsub))
                write(f, Int32[isnothing(r) ? -1 : r[2] for r in related])
                write(f, Int32[isnothing(r) ? -1 : r[1] for r in related])
            end
        end
    end
    return nothing
end

"""
    write_mockdata(dir)

Writes the mock simulation into `dir`, with the Poor Man's Tree in `joinpath(dir, "pmtcache")`, and returns the
catalogs of the snapshots, the relations of the merger tree, and the written `LHaloTree`.
"""
function write_mockdata(dir)
    catalogs = Dict(snap => mock_catalog(snap) for snap in MOCK_SNAPSHOTS)
    rel = mock_relations(catalogs)
    lhalotree = Logging.with_logger(Logging.NullLogger()) do
        for snap in MOCK_SNAPSHOTS
            write_mock_snapshot(dir, catalogs[snap])
        end
        for snap in MOCK_SUBSNAPSHOTS
            write_mock_subfind(dir, catalogs[snap])
        end
        write_mock_poormanstree(joinpath(dir, "pmtcache"), catalogs, rel)
        write_mock_lhalotree(dir, catalogs, rel)
    end
    return (; dir, pmtdir=joinpath(dir, "pmtcache"), catalogs, rel, lhalotree)
end

function mock_tree_config()
    tc = PropertyConfig{Symbol}()
    add_property!(tc, :pos, (p -> 1 / p.h0, u"kpc"), 1, :pos)
    add_property!(tc, :m_crit200, (p -> 1e10 / p.h0, u"Msun"), :m200)
    add_property!(tc, :len, (nothing, nothing), :len)
    return tc
end

"""
    mock_simulation(dir; kwargs...)

The simulation of the mock data in `dir`, with the config `mock_config(; kwargs...)`.
"""
mock_simulation(dir; kwargs...) = GadgetSimulation(mock_config(; kwargs...), dir)

"""
    mock_config(; auxdir=nothing, trees=:both, name="Mock", cosmological=true, centered=false, isperiodic=true,
                format=GadgetFormat2(), snapshot_manager=SnapshotManager())

The config of the mock data. `trees` chooses the merger tree manager: `:both` for the manager of the
L-HaloTree and the Poor Man's Tree (which uses the Poor Man's Tree if `auxdir` holds one), `:lhalotree`,
`:poormanstree`, or a manager.
"""
function mock_config(;
    auxdir=nothing,
    trees=:both,
    name="Mock",
    cosmological=true,
    centered=false,
    isperiodic=true,
    format=GadgetFormat2(),
    snapshot_manager=GadgetReader.SnapshotManager(),
)
    pt = ParticleTypeConfig{Int}()
    add_particle_type!(pt, 0, :gas, 1)
    add_particle_type!(pt, 1, :dm, 2)

    pc = PropertyConfig()
    add_property!(pc, "POS", (p -> 1 / p.h0, u"kpc"), 1, :pos)
    add_property!(pc, "VEL", (p -> sqrt(1 + p.z), u"km/s"), 1, :vel)
    add_property!(pc, "ID", (nothing, nothing), :id)
    add_property!(pc, "MASS", (p -> 1e10 / p.h0, u"Msun"), :mass)

    hc = PropertyConfig()
    add_property!(hc, "GPOS", (p -> 1 / p.h0, u"kpc"), 1, :pos)
    add_property!(hc, "MCRI", (p -> 1e10 / p.h0, u"Msun"), :m200)
    add_property!(hc, "FSUB", (nothing, nothing), :fsub)
    add_property!(hc, "NSUB", (nothing, nothing), :nsub)
    add_property!(hc, "GLEN", (nothing, nothing), :len)

    sc = PropertyConfig()
    add_property!(sc, "SPOS", (p -> 1 / p.h0, u"kpc"), 1, :pos)
    add_property!(sc, "MSUB", (p -> 1e10 / p.h0, u"Msun"), :mass)
    add_property!(sc, "SMST", (p -> 1e10 / p.h0, u"Msun"), MOCK_ROWNAMES, :massbytype)
    add_property!(sc, "GRNR", (nothing, nothing), :grnr)
    add_property!(sc, "SSUB", (nothing, nothing), :ssub)
    add_property!(sc, "SLEN", (nothing, nothing), :len)

    M = GadgetReader
    mergertree_manager = if trees === :both
        M.LHaloOrPoorMansTreeManager(; lhalotree_manager=M.LHaloTreeManager(; tree_config=mock_tree_config()))
    elseif trees === :lhalotree
        M.LHaloTreeManager(; tree_config=mock_tree_config())
    elseif trees === :poormanstree
        M.PoorMansTreeManager()
    elseif trees isa M.AbstractMergerTreeManager
        trees
    else
        throw(ArgumentError("unknown tree manager $(repr(trees))"))
    end

    return GadgetReaderConfig(;
        name,
        centered,
        isperiodic,
        is_cosmological=cosmological,
        format,
        particle_types=pt,
        particle_config=pc,
        halo_config=hc,
        subhalo_config=sc,
        time_units=(p -> 0.978 / p.h0, u"Gyr"),
        snapshot_manager,
        mergertree_manager,
        auxdir,
    )
end
