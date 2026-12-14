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
    @kwdef mutable struct GadgetFormat1 <: AbstractGadgetFormat
        infolines::Union{Nothing,Vector{InfoLine}}=nothing
        is_inifile::Bool=false
        has_chem::Bool=false
        has_bh::Bool=false
    end

Gadget format 1, whose files have no info block that lists their blocks.

The blocks in the files are given by their info lines `infolines` or, for `infolines=nothing`, by the default info
lines of format 1 in the order of Gadget, which are determined from the header and the other keyword arguments. The
files are not checked against these info lines, so the keyword arguments have to describe the files.

# Keyword arguments
- `infolines::Union{Nothing,Vector{InfoLine}}=nothing`: the `GadgetIO.InfoLine`s of the blocks in the files, or
  `nothing` for the default info lines
- `is_inifile::Bool=false`: whether the files are initial conditions, which have no blocks after `U`
- `has_chem::Bool=false`: whether the files have the blocks `NE` and `NH` of chemistry
- `has_bh::Bool=false`: whether the files have the blocks `BHMA` and `BHMD` of black holes

See [GadgetIO.jl](https://ludwigboess.github.io/GadgetIO.jl/stable/read_snapshots/#Read-Snapshot-Data) for more
details.

# Examples
```jldoctest
julia> config = GadgetReaderConfig(; name="Box", format=GadgetFormat1(; has_bh=true));

julia> config.format.has_bh
true
```
"""
@kwdef mutable struct GadgetFormat1 <: AbstractGadgetFormat
    infolines::Union{Nothing,Vector{InfoLine}}=nothing
    is_inifile::Bool=false
    has_chem::Bool=false
    has_bh::Bool=false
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


function _set_infolines_format1(snapbase, format::GadgetFormat1)
    infolines = format.infolines
    isnothing(infolines) || return infolines

    infolines =
        format.infolines = _get_default_infolines_format1(
            read_header(snapbase),
            format.is_inifile,
            format.has_chem,
            format.has_bh,
        )

    return infolines
end

function _get_default_infolines_format1(h, is_inifile, has_chem, has_bh)
    iszero(h.flag_doubleprecision) || throw(
        ArgumentError(
            "the default info lines of Gadget format 1 are for single precision, but the snapshot has double " *
            "precision; pass its info lines with GadgetFormat1(; infolines)",
        ),
    )

    d = GadgetIO.default_info_lines
    infolines = GadgetIO.get_info.((d,), ["POS", "VEL", "ID"])

    if any(iszero, h.massarr)
        push!(infolines, GadgetIO.get_info(d, "MASS"))
    end

    if h.nall[1] > 0
        push!(infolines, GadgetIO.get_info(d, "U"))

        if !is_inifile
            push!(infolines, GadgetIO.get_info(d, "RHO"))

            if has_chem
                push!(infolines, GadgetIO.get_info(d, "NE"))
                push!(infolines, GadgetIO.get_info(d, "NH"))
            end

            push!(infolines, GadgetIO.get_info(d, "HSML"))

            if h.flag_sfr == 1
                push!(infolines, GadgetIO.get_info(d, "SFR"))
            end

            if h.flag_stellarage == 1
                push!(infolines, GadgetIO.get_info(d, "AGE"))
            end

            if has_bh
                push!(infolines, GadgetIO.get_info(d, "BHMA"))
                push!(infolines, GadgetIO.get_info(d, "BHMD"))
            end
        end
    end

    return infolines
end

function _get_infoline_index(prop::AbstractString, infos)
    ind = findfirst(info -> info.block_name == prop, infos)
    isnothing(ind) &&
        throw(ArgumentError("the block $prop is not in the info lines of the Gadget format 1 snapshot"))
    return ind
end
