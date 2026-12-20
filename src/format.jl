"""
    abstract type AbstractGadgetFormat end

Abstract type of the formats of the output of Gadget, [`GadgetFormat1`](@ref) and [`GadgetFormat2`](@ref).

This type is not exported; it is accessible as `GadgetReader.AbstractGadgetFormat`.

# Examples
```jldoctest
julia> GadgetFormat2() isa GadgetReader.AbstractGadgetFormat
true
```
"""
abstract type AbstractGadgetFormat end

"""
    @kwdef struct GadgetFormat1 <: AbstractGadgetFormat
        infolines::Union{Nothing,Vector{InfoLine}}=nothing
        is_inifile::Bool=false
        has_chem::Bool=false
        has_bh::Bool=false
    end

Gadget format 1, whose files have no info block that lists their blocks. Format 1 files with an info block after the
header, as OpenGadget3 writes them, are not supported; reading them throws because their block records do not have
the sizes of the info lines.

The blocks in the files are given by their info lines `infolines` or, for `infolines=nothing`, by the default info
lines of format 1 in the order of Gadget, which are determined for files in single precision from the header of each
file and the other keyword arguments. A file has a block only if it has particles of the types of the block, so the
info lines of each file are the ones of the blocks with particles in the file, also for given `infolines`. The file
has to have at least these blocks, and the record length of each of them has to be the size that its info line gives
for the particles in the file; otherwise, reading the file throws an error.

The default info lines follow the order of the blocks of Gadget only up to the blocks that they list: `POS`, `VEL`,
`ID`, `MASS`, `U`, and then, for snapshots that are not initial conditions, `RHO`, `NE` and `NH` (with cooling in the
header or `has_chem`), `HSML`, `SFR`, `AGE`, `Z` (with metals in the header), `BHMA` and `BHMD` (with `has_bh`).
Files that have further blocks before or between these, e.g., the black hole outputs of OpenGadget3, which also write
`ABVC`, `HSMS`, and `ACRS`, need their info lines in the order of the files, given with `infolines`.

# Keyword arguments
- `infolines::Union{Nothing,Vector{InfoLine}}=nothing`: the `GadgetIO.InfoLine`s of the blocks in the files, or
  `nothing` for the default info lines; `is_present` of each info line marks the particle types of the block
- `is_inifile::Bool=false`: whether the files are initial conditions, which have no blocks after `U`
- `has_chem::Bool=false`: whether the files have the blocks `NE` and `NH` also if the header does not have cooling
- `has_bh::Bool=false`: whether the files have the blocks `BHMA` and `BHMD` of black holes, whose formation times are
  then also in the block `AGE`

See [GadgetIO.jl](https://ludwigboess.github.io/GadgetIO.jl/stable/read_snapshots/#Read-Snapshot-Data) for more
details.

# Examples
```jldoctest
julia> config = GadgetReaderConfig(; name="Box", format=GadgetFormat1(; has_bh=true));

julia> config.format.has_bh
true
```
"""
@kwdef struct GadgetFormat1 <: AbstractGadgetFormat
    infolines::Union{Nothing,Vector{InfoLine}}=nothing
    is_inifile::Bool=false
    has_chem::Bool=false
    has_bh::Bool=false

    # The info lines are copied, so that changing the given vector does not change the format.
    GadgetFormat1(infolines, is_inifile, has_chem, has_bh) =
        new(isnothing(infolines) ? nothing : copy(infolines), is_inifile, has_chem, has_bh)
end

"""
    struct GadgetFormat2 <: AbstractGadgetFormat end

Gadget format 2, whose files have an info block that lists their blocks. See
[GadgetIO.jl](https://ludwigboess.github.io/GadgetIO.jl/stable/read_snapshots/#Read-Snapshot-Data) for more
details.

# Examples
```jldoctest
julia> config = GadgetReaderConfig(; name="Box", format=GadgetFormat2());

julia> config.format
GadgetFormat2()
```
"""
struct GadgetFormat2 <: AbstractGadgetFormat end


# The default info lines of a file or snapshot in Gadget format 1 with the header `h` and the numbers of particles of
# each type `counts`, `h.npart` for a file and `h.nall` for a snapshot. Gadget writes a block into a file only if the
# file has particles of the types of the block, so the blocks follow its order without the blocks of other types.
function _get_default_infolines_format1(h, counts, is_inifile, has_chem, has_bh)
    iszero(h.flag_doubleprecision) || throw(
        ArgumentError(
            "the default info lines of Gadget format 1 are for single precision, but the snapshot has double " *
            "precision; pass its info lines with GadgetFormat1(; infolines)",
        ),
    )

    d = GadgetIO.default_info_lines
    infolines = GadgetIO.get_info.((d,), ["POS", "VEL", "ID"])

    # the block MASS has the masses of the types whose masses are not in the header
    mass = GadgetIO.get_info(d, "MASS")
    push!(infolines, InfoLine(mass.block_name, mass.data_type, mass.n_dim, Int32.(iszero.(h.massarr))))

    push!(infolines, GadgetIO.get_info(d, "U"))
    if !is_inifile
        blocks = ["RHO"]
        (isone(h.flag_cooling) || has_chem) && append!(blocks, ["NE", "NH"])
        push!(blocks, "HSML")
        h.flag_sfr == 1 && push!(blocks, "SFR")
        h.flag_stellarage == 1 && push!(blocks, "AGE")
        !iszero(h.flag_metals) && push!(blocks, "Z")
        has_bh && append!(blocks, ["BHMA", "BHMD"])
        append!(infolines, GadgetIO.get_info.((d,), blocks))
        # with black holes, the block AGE also has the formation times of the black holes
        age = findfirst(info -> info.block_name == "AGE", infolines)
        if has_bh && !isnothing(age)
            info = infolines[age]
            infolines[age] = InfoLine(info.block_name, info.data_type, info.n_dim, Int32[0, 0, 0, 0, 1, 1])
        end
    end

    return _infolines_with_particles(infolines, counts)
end

# The info lines of the blocks with values of particles, whose numbers of each type are `counts`.
_infolines_with_particles(infolines, counts) =
    filter(info -> any(i -> isone(info.is_present[i]) && counts[i] > 0, eachindex(counts)), infolines)

function _get_infoline_index(prop::AbstractString, infos)
    ind = findfirst(info -> info.block_name == prop, infos)
    isnothing(ind) &&
        throw(ArgumentError("the block $prop is not in the info lines of the Gadget format 1 snapshot"))
    return ind
end
