function Base.getindex(h::Halos{<:GadgetSimulation}, index::Integer)
    @assert haskey(h, :id)
    halo = Halo(h.snapshot, h.id[index])
    if haskey(h, :haloid)
        halo.props[:haloid] = h.haloid[index]
    end
    return halo
end

function Base.getindex(h::Subhalos{<:GadgetSimulation}, index::Integer)
    @assert haskey(h, :id)
    subhalo = Subhalo(h.snapshot, h.id[index])
    if haskey(h, :haloid)
        subhalo.props[:haloid] = h.haloid[index]
    end
    return subhalo
end
