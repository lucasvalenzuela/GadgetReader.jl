# The workload compiles what most sessions run first: creating a simulation, which infers the constructors of the
# config with its large default property configs, and reading halos. It reads a small simulation that it writes to a
# temporary directory, with the number types of Magneticum: Float32 positions and masses, UInt64 particle IDs, and
# UInt32 indices and numbers in the subfind output. Reading particles and merger trees is left out: compiling it in the
# workload would make the precompilation about three times as long.

const _PC_BOXSIZE = 1000.0

function _pc_header(z, npart, nall, num_files; massarr=zeros(6))
    h = SnapshotHeader()
    h.npart = Int32.(npart)
    h.nall = UInt32.(nall)
    h.massarr = Float64.(massarr)
    h.time = 1 / (1 + z)
    h.z = z
    h.num_files = num_files
    h.boxsize = _PC_BOXSIZE
    h.omega_0 = 0.3
    h.omega_l = 0.7
    h.h0 = 0.7
    return h
end

_pc_flags(types) = Int32[t in types for t in 0:5]

# Two files of gas and dark matter around the center of the box, with the IDs `100type + i`.
function _pc_write_snapshot(dir, snap, z)
    padded = lpad(snap, 3, '0')
    snapdir = joinpath(dir, "snapdir_$padded")
    mkpath(snapdir)
    nall = [8, 8, 0, 0, 0, 0]
    types = [0, 1]
    pos = Dict(t => Float32.(_PC_BOXSIZE / 2 .+ 5 .* sin.((1:3) .+ (1:nall[t + 1])' .+ t)) for t in types)
    ids = Dict(t => UInt64.(100t .+ (1:nall[t + 1])) for t in types)
    info = [
        InfoLine("POS", Float32, Int32(3), _pc_flags(types)),
        InfoLine("ID", UInt64, Int32(1), _pc_flags(types)),
        InfoLine("MASS", Float32, Int32(1), _pc_flags((0,))),
        InfoLine("Zs", Float32, Int32(3), _pc_flags((0,))),
    ]
    for file in 0:1
        # each file has one half of the particles of each type
        inds = Dict(t => (file * nall[t + 1] ÷ 2 + 1):((file + 1) * nall[t + 1] ÷ 2) for t in types)
        npart = [t in types ? length(inds[t]) : 0 for t in 0:5]
        filepos = reduce(hcat, [pos[t][:, inds[t]] for t in types])
        open(joinpath(snapdir, "snap_$padded.$file"), "w") do f
            write_header(f, _pc_header(z, npart, nall, 2; massarr=[0, 0.05, 0, 0, 0, 0]))
            write_info_block(f, info)
            write_block(f, filepos, "POS")
            write_block(f, reduce(vcat, [ids[t][inds[t]] for t in types]), "ID")
            write_block(f, fill(0.01f0, npart[1]), "MASS")
            write_block(f, fill(0.001f0, 3, npart[1]), "Zs")
        end
    end
    return ids
end

# Two files with one halo each, with three subhalos, whose particles are the first ones of each type.
function _pc_write_subfind(dir, snap, z, ids)
    padded = lpad(snap, 3, '0')
    subdir = joinpath(dir, "groups_$padded")
    mkpath(subdir)
    pids = [ids[0][1:6]; ids[1][1:5]; ids[0][7:8]; ids[1][6:7]]
    glen = UInt32[11, 4]
    goff = UInt32[0, 11]
    nsub = UInt32[2, 1]
    fsub = UInt32[0, 2]
    slen = UInt32[8, 3, 4]
    soff = UInt32[0, 8, 11]
    halo = _pc_flags((0,))
    sub = _pc_flags((1,))
    info = [
        InfoLine("GPOS", Float32, Int32(3), halo),
        InfoLine("MTOT", Float32, Int32(1), halo),
        InfoLine("MCRI", Float32, Int32(1), halo),
        InfoLine("RCRI", Float32, Int32(1), halo),
        InfoLine("GLEN", UInt32, Int32(1), halo),
        InfoLine("GOFF", UInt32, Int32(1), halo),
        InfoLine("NSUB", UInt32, Int32(1), halo),
        InfoLine("FSUB", UInt32, Int32(1), halo),
        InfoLine("SPOS", Float32, Int32(3), sub),
        InfoLine("MSUB", Float32, Int32(1), sub),
        InfoLine("SMST", Float32, Int32(6), sub),
        InfoLine("GRNR", UInt32, Int32(1), sub),
        InfoLine("SSUB", UInt32, Int32(1), sub),
        InfoLine("SLEN", UInt32, Int32(1), sub),
        InfoLine("SOFF", UInt32, Int32(1), sub),
        InfoLine("PID", UInt64, Int32(1), _pc_flags((2,))),
    ]
    for (file, hs, ss) in ((0, 1:1, 1:2), (1, 2:2, 3:3))
        pidrange = (goff[first(hs)] + 1):(goff[last(hs)] + glen[last(hs)])
        h = _pc_header(
            z,
            [length(hs), length(ss), length(pidrange), 0, 0, 0],
            [2, 3, length(pids), 0, 0, 0],
            2,
        )
        open(joinpath(subdir, "sub_$padded.$file"), "w") do f
            write_header(f, h)
            write_info_block(f, info)
            write_block(f, fill(Float32(_PC_BOXSIZE / 2), 3, length(hs)), "GPOS")
            write_block(f, fill(1.0f0, length(hs)), "MTOT")
            write_block(f, fill(1.0f0, length(hs)), "MCRI")
            write_block(f, fill(10.0f0, length(hs)), "RCRI")
            write_block(f, glen[hs], "GLEN")
            write_block(f, goff[hs], "GOFF")
            write_block(f, nsub[hs], "NSUB")
            write_block(f, fsub[hs], "FSUB")
            write_block(f, fill(Float32(_PC_BOXSIZE / 2), 3, length(ss)), "SPOS")
            write_block(f, fill(0.5f0, length(ss)), "MSUB")
            write_block(f, fill(0.1f0, 6, length(ss)), "SMST")
            write_block(f, UInt32[0, 0, 1][ss], "GRNR")
            write_block(f, UInt32[0, 1, 0][ss], "SSUB")
            write_block(f, slen[ss], "SLEN")
            write_block(f, soff[ss], "SOFF")
            write_block(f, pids[pidrange], "PID")
        end
    end
    return nothing
end

# Writes the simulation into `dir` and returns its directory.
function _pc_write_simulation(dir)
    simdir = joinpath(dir, "sim")
    for (snap, z) in ((0, 1.0), (1, 0.0))
        ids = _pc_write_snapshot(simdir, snap, z)
        _pc_write_subfind(simdir, snap, z, ids)
    end
    # the block Zs has no masses of the last element, hydrogen
    write(joinpath(simdir, "metals.dat"), "He\nC\nO\nH\n")
    return simdir
end

function _pc_read(simdir)
    sim = GadgetSimulation(simdir; name="Precompile")
    snap = get_last_snapshot(sim; forcesnap=true, forcesub=true)
    halo = read_halos(snap, [:mcri, :rcri, :pos])[1]
    read_prop(halo, :rcri)
    subhalo = get_main_subhalo(halo)::Subhalo
    read_prop(subhalo, :msub)
    get_halo(subhalo)
    return nothing
end

# The messages of the workload, e.g., the ones of GadgetIO for each written block, are not shown.
@setup_workload begin
    dir = mktempdir()
    @compile_workload begin
        with_logger(NullLogger()) do
            for kind in (:cosmological, :zoom, :isolated)
                GadgetSimulation(dir; name="Precompile", kind)
                GadgetSimulation(dir; name="Precompile", kind, auxdir=dir)
            end
            _pc_read(_pc_write_simulation(dir))
        end
    end
    rm(dir; recursive=true)
end
