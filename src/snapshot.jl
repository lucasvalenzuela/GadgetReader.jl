struct GadgetSnapshot{P,T,P1,P2} <: AbstractSnapshot{GadgetSimulation}
    sim::GadgetSimulation{P}
    id::T
    snapbase::P1
    subbase::P2
end

_read_header(s::GadgetSnapshot) = read_header(isnothing(s.snapbase) ? s.subbase : s.snapbase)

CosmoParticles.redshift(s::GadgetSnapshot) = _read_header(s).z
