# The halos and subhalos of `Halos` and `Subhalos` that hold the `GadgetIO.HaloID`s as `:haloid` carry them in their
# `props`, so that their properties are read without looking up the HaloIDs again.
function _with_haloid(h::AbstractHalos, halo, index)
    if haskey(h, :haloid)
        halo.props[:haloid] = h[:haloid][index]
    end
    return halo
end

for H in (:Halos, :Subhalos)
    @eval begin
        Base.getindex(h::$H{<:GadgetSnapshot}, index::Integer) =
            _with_haloid(h, @invoke(getindex(h::$H, index::Integer)), index)

        Base.iterate(h::$H{<:GadgetSnapshot}, index::Int=firstindex(h)) =
            index > lastindex(h) ? nothing : (h[index], index + 1)
    end
end
