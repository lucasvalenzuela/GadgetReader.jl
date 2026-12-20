# The conversions from the simulation units of OpenGadget3 to comoving units, as the factor and the unit. The factors
# take the parameters `p` of a snapshot, with the little h `p.h0` and the redshift `p.z`. CosmoReaderBase multiplies
# the values by the factor for comoving units, and further by the scale factor a = 1 / (1 + z) to the power of the
# distance exponent of the property for physical units.
#
# The internal units of OpenGadget3 are 1e10 Msun/h for masses, comoving kpc/h for lengths, and km/s for velocities.
const _MASS = (p -> 1e10 / p.h0, u"Msun")
const _POS = (p -> 1 / p.h0, u"kpc")
# The velocities in the snapshots are sqrt(a) times the comoving velocities dx/dt, i.e., the physical peculiar
# velocities divided by sqrt(a). The comoving velocity of CosmoReaderBase is the physical one divided by a, with the
# distance exponent 1, which is sqrt(1 + z) times the velocity in the snapshot.
const _VEL = (p -> sqrt(1 + p.z), u"km/s")
# The radii and velocities of the subhalos, which subfind computes in physical units, physical kpc/h and km/s: with
# the distance exponent 1, the comoving values are 1 + z times the physical ones.
const _PHYSPOS = (p -> (1 + p.z) / p.h0, u"kpc")
const _PHYSVEL = (p -> 1 + p.z, u"km/s")
# 1e10 Msun/h / (kpc/h)^3 = 1e10 h^2 Msun/kpc^3, comoving with the distance exponent -3
const _DENSITY = (p -> 1e10 * p.h0^2, u"Msun/kpc^3")
const _SFR = (nothing, u"Msun/yr")
const _TEMP = (nothing, u"K")
const _NONE = (nothing, nothing)

# the radii of the spherical overdensity masses of the halos, for blocks with a value per radius
const _HALO_RADII = (:rvir, :r200_mean, :r500_mean, :r200_crit, :r500_crit, :r2500_crit)
# the photometric bands of the stellar luminosities of the subhalos
const _BANDS = (:u, :V, :g, :r, :i, :z, :Y, :J, :H, :K, :L, :M)

_check_kind(kind) =
    kind in (:cosmological, :zoom, :isolated) ||
    throw(ArgumentError("the kind of simulation has to be :cosmological, :zoom, or :isolated, but is :$kind"))

# The names of the Gadget types 0 to 5 in the masses by type of the subhalos.
_type_rownames(kind) =
    kind === :isolated ? (:gas, :dm, :disk, :bulge, :stars, :bh) : (:gas, :dm, :bound1, :bound2, :stars, :bh)

# The internal unit of time is the internal unit of length divided by the one of velocity, (kpc/h) / (km/s), and
# 1 kpc / (km/s) = 0.9777922216807892 Gyr, as `ustrip(u"Gyr", 1u"kpc" / 1u"km/s")` gives.
"""
    GadgetReader.default_time_units()

Returns the units of the time of non-cosmological simulations in the header of OpenGadget3, `kpc / (km/s) / h`, as
the conversion factor to Gyr and the unit. The Hubble parameter is the one of the headers, also in non-cosmological
simulations, as in the unit conversions of OpenGadget3.

# Examples
```jldoctest
julia> f, unit = GadgetReader.default_time_units();

julia> f((; h0=1.0, z=0.0)), unit
(0.9777922216807892, Gyr)
```
"""
default_time_units() = (p -> 0.9777922216807892 / p.h0, u"Gyr")

"""
    GadgetReader.default_subfind_block_alternatives()

Returns the blocks of the subfind output of OpenGadget3 that are called differently depending on how it was
compiled, as the names of the blocks in [`default_halo_config`](@ref) and their other names. With `SO_BAR_INFO`,
the masses, radii, and velocity dispersions `MTOP`, `RTOP`, `DTOP`, `MMEA`, `RMEA`, and `DMEA` are written as
`MVIR`, `RVIR`, `DVIR`, `M200`, `R200`, and `D200`.

# Examples
```jldoctest
julia> GadgetReader.default_subfind_block_alternatives()["MMEA"]
1-element Vector{String}:
 "M200"
```
"""
default_subfind_block_alternatives() = Dict{String,Vector{String}}(
    "MTOP" => ["MVIR"],
    "RTOP" => ["RVIR"],
    "MMEA" => ["M200"],
    "RMEA" => ["R200"],
    "DTOP" => ["DVIR"],
    "DMEA" => ["D200"],
)

"""
    GadgetReader.default_particle_types(kind::Symbol=:cosmological)

Returns the particle types of OpenGadget3 for the kind of simulation:
- `:cosmological`: `:gas` (type 0), `:dm` (1), `:stars` (4), and `:bh` (5);
- `:zoom`: in addition the low-resolution dark matter of zoom-in simulations, `:bound1` (2) and `:bound2` (3);
- `:isolated`: in addition the disk `:disk` (2) and the bulge `:bulge` (3) of isolated galaxies, whose halo is
  `:dm` (1).

# Examples
```jldoctest
julia> types = GadgetReader.default_particle_types(:isolated);

julia> types[:bulge]
3
```
"""
function default_particle_types(kind::Symbol=:cosmological)
    _check_kind(kind)
    c = ParticleTypeConfig{Int}()
    add_particle_type!(c, 0, :gas, 1)
    add_particle_type!(c, 1, :dm, 2)
    if kind === :zoom
        add_particle_type!(c, 2, :bound1, 3)
        add_particle_type!(c, 3, :bound2, 4)
    elseif kind === :isolated
        # the types of OpenGadget3: 0 gas, 1 halo, 2 disk, 3 bulge, 4 stars (CodeBase/allvars.hpp)
        add_particle_type!(c, 2, :disk, 3)
        add_particle_type!(c, 3, :bulge, 4)
    end
    add_particle_type!(c, 4, :stars, 5)
    add_particle_type!(c, 5, :bh, 6)
    return c
end

"""
    GadgetReader.default_particle_config(
        kind::Symbol=:cosmological;
        is_cosmological::Bool=kind !== :isolated,
        time_units=default_time_units(),
    )

Returns the configuration of the blocks of the particles in the output of OpenGadget3 for the kind of simulation,
`:cosmological`, `:zoom`, or `:isolated`, which sets the default of `is_cosmological`.

The formation times of the stars and black holes, the block `AGE`, are scale factors with the identifier `:a_form` in
cosmological simulations, and times in the units `time_units` with the identifier `:t_form` in non-cosmological ones,
see [`default_time_units`](@ref).

Each block has a lowercase identifier, e.g., `:pos` for `"POS"`, followed by the name of the dataset of the block in
the HDF5 output of OpenGadget3 where it has one, e.g., `:Coordinates`, the name of the same quantity in the output of
Arepo as in IllustrisTNG where there is one, e.g., `:GFM_InitialMass`, further aliases for some blocks, and the name of
the block. Names with spaces, such as `Symbol("Mass of Metals")`, are written with `Symbol`. GadgetReader reads only
the binary formats 1 and 2; these names let code for the other outputs ask for the same properties, but the units and
rows of the blocks need not be the ones of these outputs. Dimensionless blocks, such as the electron abundance `NE`
and the neutral hydrogen fraction `NH`, and blocks whose units are not known have no units.

# Keyword arguments
- `is_cosmological::Bool=kind !== :isolated`: whether the simulation is cosmological
- `time_units=default_time_units()`: the units of the formation times of a non-cosmological simulation, as a tuple of
  the conversion factor and the unit

# Examples
```jldoctest
julia> c = GadgetReader.default_particle_config();

julia> c[:Coordinates]
"POS"

julia> GadgetReader.default_particle_config(:isolated)[:t_form]
"AGE"
```
"""
function default_particle_config(
    kind::Symbol=:cosmological;
    is_cosmological::Bool=kind !== :isolated,
    time_units=default_time_units(),
)
    _check_kind(kind)
    _check_time_units(time_units)
    c = PropertyConfig{String}()
    add_property!(c, "POS", _POS, 1, :pos, :Coordinates, :POS)
    add_property!(c, "VEL", _VEL, 1, :vel, :Velocities, :VEL)
    add_property!(c, "ID", _NONE, :id, :ParticleIDs, :ID)
    add_property!(c, "MASS", _MASS, :mass, :Masses, :MASS)
    # OpenGadget3 writes the specific internal energy in physical (km/s)^2, without factors of h or a
    add_property!(c, "U", (nothing, u"km^2/s^2"), :u, :InternalEnergy, :U)
    add_property!(c, "RHO", _DENSITY, -3, :rho, :Density, :RHO)
    # the electron abundance n_e / n_H and the neutral hydrogen fraction are dimensionless
    add_property!(c, "NE", _NONE, :ne, :ElectronAbund, :ElectronAbundance, :NE)
    add_property!(c, "NH", _NONE, :nh, :NeutralHydrogenAbundance, :NH)
    add_property!(c, "HSML", _POS, 1, :hsml, :SmoothingLength, :HSML)
    add_property!(c, "SFR", _SFR, :sfr, :StarFormationRate, :SFR)
    # the formation times are scale factors in cosmological simulations and times in non-cosmological ones
    age = is_cosmological ? (_NONE, :a_form) : (time_units, :t_form)
    add_property!(
        c,
        "AGE",
        age...,
        :StellarFormationTime,
        :GFM_StellarFormationTime,
        :BH_FormationTime,
        :FormationTime,
        :AGE,
    )
    add_property!(c, "HSMS", _POS, 1, :hsms, :StellarSmoothingLength, :StellarHsml, :HSMS)
    # the smoothing lengths of the stars and black holes for their spreading and accretion
    add_property!(c, "ACRS", _POS, 1, :acrs, :StellarSpreadingLength, :ChemicalSpreading, :ACRS)
    add_property!(c, "BHMA", _MASS, :bhma, :BH_Mass, :BHMA)
    # The accretion rate is in units of 1e10 Msun / (kpc / (km/s)) without h, since the black hole code computes it
    # from the Eddington rate in physical units, and 1e10 Msun / (kpc / (km/s)) = 10.22712165045695 Msun/yr, as
    # `ustrip(u"Msun/yr", 1e10u"Msun" / (1u"kpc" / 1u"km/s"))` gives with Julian years like OpenGadget3.
    add_property!(c, "BHMD", (p -> 10.22712165045695, u"Msun/yr"), :bhmd, :BH_Mdot, :BHMD)
    add_property!(c, "BHPC", _NONE, :bhpc, :BH_NProgs, :BH_Progs, :BHPC)
    add_property!(c, "ACRB", _POS, 1, :acrb, :BH_AccreationLength, :BH_Hsml, :BH_SphereOFInfluence, :ACRB)
    add_property!(c, "POT", _NONE, :pot, :Potential, :POT)
    add_property!(c, "PHID", _NONE, :phid, :DPotentialDt, :Potentialdot, :PHID)
    add_property!(c, "ABVC", _NONE, :abvc, :ArtificialViscosity, :ArtificialBulkViscosityConstant, :ABVC)
    add_property!(c, "VRMS", _VEL, 1, :vrms, :RMSVelocity, :RMS_Velocity, :VRMS)
    add_property!(c, "VBLK", _VEL, 1, :vblk, :BulkVelocity, :MeanBulkVelocity, :VBLK)
    add_property!(c, "TNGB", _NONE, :tngb, :TrueNumberOfNeighbours, :TrueNumberOfNeighbors, :TNGB)
    add_property!(c, "iM", _MASS, :im, :SSPInitialMass, :GFM_InitialMass, :InitialMass, :iM)
    # the masses of the elements; GFM_Metals of Arepo are mass fractions, so it is not an identifier
    add_property!(c, "Zs", _MASS, :zs, Symbol("Mass of Metals"), :MassOfMetals, :Metals, :Zs)
    add_property!(c, "CLDX", _NONE, :cldx, :CloudFraction, :ColdFraction, :CLDX)
    add_property!(c, "HOTT", _TEMP, :hott, :HotPhaseTemperature, :HotTemperature, :HOTT)
    add_property!(c, "TEMP", _TEMP, :temp, :Temperature, :TEMP)
    add_property!(c, "DETI", _NONE, :deti, :DelayTime, :DETI)
    # the metal mass fraction of the gas and stars
    add_property!(c, "Z", _NONE, :z, :Metallicity, :GFM_Metallicity, :metallicity, :Z)
    # OpenGadget3 writes the physical field in Gauss; the comoving field is a^2 times the physical one. In
    # non-cosmological runs the written values are the field in Gauss divided by h, so the conversion multiplies by h.
    bfld = is_cosmological ? (p -> 1 / (1 + p.z)^2, u"Gauss") : (p -> p.h0, u"Gauss")
    add_property!(c, "BFLD", bfld, -2, :bfld, :MagneticField, :BFLD)
    # the Mach number of the shock the gas particle is in
    add_property!(c, "MACH", _NONE, :mach, :MachNumber, :Machnumber, :MACH)
    return c
end

"""
    GadgetReader.default_halo_config()

Returns the configuration of the blocks of the halos in the subfind output of OpenGadget3.

The velocity dispersions `DMEA`, `DCRI`, and `DTOP` are physical, like the velocities of the subhalos, and the units
take this into account.

The identifiers are named as the ones of [`default_particle_config`](@ref), with the names of the HDF5 output of
OpenGadget3 and of Arepo where they exist.

The blocks of masses and properties inside the radii of the spherical overdensities have the row names
`(:rvir, :r200_mean, :r500_mean, :r200_crit, :r500_crit, :r2500_crit)`.

The spherical overdensity masses and radii have the identifiers `:m<Δ>_mean`, `:m<Δ>_crit`, `:r<Δ>_mean`, and
`:r<Δ>_crit` for the overdensity Δ relative to the mean or critical density of the universe, e.g., `:m200_crit` for
`MCRI` and `:r500_mean` for `R500`; the radii are also the row names of the blocks with a value within each radius.
The top-hat mass and radius are `:mtop` and `:rtop`, or `:mvir` and `:rvir`. The uppercase `:M200`, `:R200`, `:M500`,
and `:R500` are the names of the blocks in versions of Gadget.

# Examples
```jldoctest
julia> c = GadgetReader.default_halo_config();

julia> c[:m500_crit]
"M5CC"
```
"""
function default_halo_config()
    c = PropertyConfig{String}()
    add_property!(c, "GLEN", _NONE, :glen, :GroupLen, :GroupLength, :GLEN)
    add_property!(c, "GOFF", _NONE, :goff, :GroupOffset, :GOFF)
    add_property!(c, "MTOT", _MASS, :mtot, :GroupMass, :MTOT)
    add_property!(c, "GPOS", _POS, 1, :pos, :GroupPos, :GroupPosition, :Position, :GPOS)
    # the blocks MTOP, RTOP, DTOP, MMEA, RMEA, and DMEA are called MVIR, RVIR, DVIR, M200, R200, and D200 in some
    # outputs, see default_subfind_block_alternatives
    add_property!(
        c,
        "MTOP",
        _MASS,
        :mtop,
        :mvir,
        :Group_M_TopHat200,
        :M_TopHat200,
        :Group_M_Virial,
        :M_Virial,
        :MTOP,
        :MVIR,
    )
    add_property!(
        c,
        "RTOP",
        _POS,
        1,
        :rtop,
        :rvir,
        :Group_R_TopHat200,
        :R_TopHat200,
        :Group_R_Virial,
        :R_Virial,
        :RTOP,
        :RVIR,
    )
    add_property!(
        c,
        "MMEA",
        _MASS,
        :mmea,
        :m200_mean,
        :Group_M_Mean200,
        :M_Mean200,
        :Group_M_Mean,
        :M_Mean,
        :MMEA,
        :M200,
    )
    add_property!(
        c,
        "RMEA",
        _POS,
        1,
        :rmea,
        :r200_mean,
        :Group_R_Mean200,
        :R_Mean200,
        :Group_R_Mean,
        :R_Mean,
        :RMEA,
        :R200,
    )
    # the one-dimensional velocity dispersions inside the spherical overdensity radii, which subfind computes from the
    # physical peculiar velocities
    add_property!(c, "DMEA", _PHYSVEL, 1, :dmea, :Group_VelDisp_Mean200, :VelDisp_Mean200, :DMEA)
    add_property!(c, "DCRI", _PHYSVEL, 1, :dcri, :Group_VelDisp_Crit200, :VelDisp_Crit200, :DCRI)
    add_property!(c, "DTOP", _PHYSVEL, 1, :dtop, :Group_VelDisp_TopHat200, :VelDisp_TopHat200, :DTOP)
    add_property!(c, "MCRI", _MASS, :mcri, :m200_crit, :Group_M_Crit200, :M_Crit200, :MCRI)
    add_property!(c, "RCRI", _POS, 1, :rcri, :r200_crit, :Group_R_Crit200, :R_Crit200, :RCRI)
    add_property!(c, "M500", _MASS, :m500_mean, :Group_M_Mean500, :M_Mean500, :M500)
    add_property!(c, "R500", _POS, 1, :r500_mean, :Group_R_Mean500, :R_Mean500, :R500)
    add_property!(c, "M5CC", _MASS, :m5cc, :m500_crit, :Group_M_Crit500, :M_Crit500, :M5CC)
    add_property!(c, "R5CC", _POS, 1, :r5cc, :r500_crit, :Group_R_Crit500, :R_Crit500, :R5CC)
    add_property!(c, "M25K", _MASS, :m25k, :m2500_crit, :Group_M_Crit2500, :M_Crit2500, :M25K)
    add_property!(c, "R25K", _POS, 1, :r25k, :r2500_crit, :Group_R_Crit2500, :R_Crit2500, :R25K)
    add_property!(c, "MGAS", _MASS, _HALO_RADII, :mgas, :Group_M_Gas, :M_Gas, :MGAS)
    add_property!(c, "MSTR", _MASS, _HALO_RADII, :mstr, :Group_M_Stars, :M_Stars, :mstar, :MSTR)
    # subfind converts the mass-weighted temperatures to keV
    add_property!(c, "TGAS", (nothing, u"keV"), _HALO_RADII, :tgas, :Group_T_Gas, :T_Gas, :TGAS)
    # subfind divides the X-ray luminosities in physical erg/s by 1e44
    add_property!(c, "LGAS", (p -> 1e44, u"erg/s"), _HALO_RADII, :lgas, :Group_L_Gas, :L_Gas, :LGAS)
    # the Compton y parameter, which subfind divides by the physical area within the radius, is dimensionless
    add_property!(c, "YGAS", _NONE, _HALO_RADII, :ygas, :Group_Y_Gas, :Y_Gas, :YGAS)
    add_property!(
        c,
        "NCON",
        _NONE,
        :ncon,
        :GroupContaminationCoun,
        :GroupContaminationCount,
        :Group_N_Contaminating,
        :N_Contaminating,
        :NCON,
    )
    add_property!(
        c,
        "MCON",
        _MASS,
        :mcon,
        :GroupContaminationMass,
        :Group_M_Contaminating,
        :M_Contaminating,
        :MCON,
    )
    add_property!(c, "NSUB", _NONE, :nsub, :GroupNsubs, :Nsubs, :NSUB)
    add_property!(c, "FSUB", _NONE, :fsub, :GroupFirstSub, :FirstSub, :FSUB)
    return c
end

"""
    GadgetReader.default_subhalo_config(kind::Symbol=:cosmological)

Returns the configuration of the blocks of the subhalos in the subfind output of OpenGadget3 for the kind of
simulation, `:cosmological`, `:zoom`, or `:isolated`, which sets the row names of the masses by particle type. The
identifiers are named as the ones of [`default_particle_config`](@ref).

The positions and centers of mass are comoving, while subfind computes the velocities, radii, velocity dispersions,
and angular momenta in physical units, which the conversion factors account for.

The masses by particle type have the row names `(:gas, :dm, :bound1, :bound2, :stars, :bh)`, or for isolated
simulations `(:gas, :dm, :disk, :bulge, :stars, :bh)`, and the luminosities
the row names of the photometric bands `(:u, :V, :g, :r, :i, :z, :Y, :J, :H, :K, :L, :M)`.

# Examples
```jldoctest
julia> c = GadgetReader.default_subhalo_config();

julia> c[:SubhaloMassType]
"SMST"
```
"""
function default_subhalo_config(kind::Symbol=:cosmological)
    _check_kind(kind)
    c = PropertyConfig{String}()
    add_property!(c, "SLEN", _NONE, :slen, :SubhaloLen, :SubhaloLength, :SLEN)
    add_property!(c, "SOFF", _NONE, :soff, :SubhaloOffset, :SOFF)
    add_property!(c, "SSUB", _NONE, :ssub, :SubhaloParent, :SSUB)
    add_property!(c, "MSUB", _MASS, :msub, :SubhaloMass, :Mass, :MSUB)
    add_property!(c, "SPOS", _POS, 1, :pos, :SubhaloPos, :SubhaloPosition, :Position, :SPOS)
    add_property!(c, "SVEL", _PHYSVEL, 1, :vel, :SubhaloVel, :SubhaloVelocity, :Velocity, :SVEL)
    add_property!(c, "SCM", _POS, 1, :scm, :SubhaloCM, :SubhaloCenterOfMass, :CenterOfMass, :SCM)
    # The specific angular momentum from physical distances and velocities, in physical kpc/h km/s: with the distance
    # exponent 2 of a length times a velocity, the comoving value is (1 + z)^2 times the physical one.
    add_property!(c, "SPIN", (p -> (1 + p.z)^2 / p.h0, u"kpc*km/s"), 2, :spin, :SubhaloSpin, :SPIN)
    add_property!(
        c,
        "DSUB",
        _PHYSVEL,
        1,
        :dsub,
        :SubhaloVelDisp,
        :SubhaloVelocityDispersion,
        :VelDisp,
        :VelocityDispersion,
        :DSUB,
    )
    add_property!(c, "VMAX", _PHYSVEL, 1, :vmax, :SubhaloVmax, :Vmax, :VMAX)
    add_property!(c, "RMAX", _PHYSPOS, 1, :rmax, :SubhaloVmaxRad, :VmaxRad, :RMAX)
    add_property!(c, "RHMS", _PHYSPOS, 1, :rhms, :SubhaloHalfmassRad, :HalfmassRad, :RHMS)
    add_property!(c, "SHMR", _PHYSPOS, 1, :shmr, :SubhaloHalfmassRadStars, :HalfmassRadStars, :SHMR)
    add_property!(
        c,
        "REFF",
        _PHYSPOS,
        1,
        :reff,
        :SubhaloStelHalfmRad,
        :SubhaloEffectiveRadius,
        :SubhaloEffRad,
        :EffectiveRadius,
        :EffRad,
        :REFF,
    )
    add_property!(c, "MBID", _NONE, :mbid, :SubhaloIDMostbound, :IDMostbound, :MBID)
    add_property!(c, "GRNR", _NONE, :grnr, :SubhaloGrNr, :GrNr, :SubhaloGroupNumber, :GroupNumber, :GRNR)
    add_property!(c, "SMST", _MASS, _type_rownames(kind), :smst, :SubhaloMassType, :MassType, :SMST)
    add_property!(
        c,
        "SLUM",
        _NONE,
        _BANDS,
        :slum,
        :StellarPhotometrics,
        :SubhaloStellarPhotometricsRest,
        :StellarPhotometricsRest,
        :SLUM,
    )
    add_property!(
        c,
        "SLAT",
        _NONE,
        _BANDS,
        :slat,
        :SubhaloStellarPhotometricsObs,
        :StellarPhotometricsObs,
        :SLAT,
    )
    add_property!(
        c,
        "SLOB",
        _NONE,
        _BANDS,
        :slob,
        :SubhaloStellarPhotometricsDust,
        :StellarPhotometricsDust,
        :SubhaloStellarPhotometricsDustRest,
        :StellarPhotometricsDustRest,
        :SLOB,
    )
    add_property!(c, "DUST", _NONE, :dust, :SubhaloDust, :Dust, :DUST)
    add_property!(c, "SAGE", _NONE, :sage, :SubhaloStarAge, :StarAge, :SubhaloStellarAge, :StellarAge, :SAGE)
    add_property!(
        c,
        "SZ",
        _NONE,
        :sz,
        :SubhaloStarMetallicity,
        :StarMetallicity,
        :SubhaloStellarMetallicity,
        :StellarMetallicity,
        :SZ,
    )
    add_property!(c, "SSFR", _SFR, :sfr, :SubhaloSFR, :SFR, :SSFR)
    add_property!(
        c,
        "SANG",
        # the specific angular momentum of the stars, in physical kpc km/s without h, since subfind divides the
        # distances by h; with the distance exponent 2, the comoving value is (1 + z)^2 times the physical one
        (p -> (1 + p.z)^2, u"kpc*km/s"),
        2,
        :sang,
        :SubhaloSpecificAngularMomentum,
        :SpecificAngularMomentum,
        :SANG,
    )
    return c
end

"""
    GadgetReader.default_tree_config(
        halo_config=default_halo_config();
        m_mean200=:m200_mean,
        m_crit200=:m200_crit,
        m_tophat=:mtop,
    )

Returns the configuration of the fields of the halo data of the nodes of the merger trees of L-HaloTree, see
`LHaloTreeReader.LHaloNodeData`. The fields have the units of the corresponding blocks of the subhalos in the subfind
output, see [`default_subhalo_config`](@ref).

The masses `m_mean200`, `m_crit200`, and `m_tophat` hold the masses of the halos chosen when the tree was built,
which need not be the masses that their names describe. The keyword arguments give the identifiers of these masses in
the halo config `halo_config`, whose identifiers and units the mass fields then have, and which have to be different
blocks. By default, [`LHaloTreeManager`](@ref) links the fields to the blocks MMEA, MCRI, and MTOP of the halo config
of the simulation and leaves out the fields whose block the halo config does not have.

# Keyword arguments
- `m_mean200::Symbol=:m200_mean`: the mass in the field `m_mean200`
- `m_crit200::Symbol=:m200_crit`: the mass in the field `m_crit200`
- `m_tophat::Symbol=:mtop`: the mass in the field `m_tophat`

# Examples
```jldoctest
julia> c = GadgetReader.default_tree_config();

julia> c[:mcri]
:m_crit200

julia> GadgetReader.default_tree_config(; m_crit200=:m5cc)[:M_Crit500]
:m_crit200
```
"""
function default_tree_config(
    halo_config::PropertyConfig=default_halo_config();
    m_mean200::Symbol=:m200_mean,
    m_crit200::Symbol=:m200_crit,
    m_tophat::Symbol=:mtop,
)
    masses = [:m_mean200 => m_mean200, :m_crit200 => m_crit200, :m_tophat => m_tophat]
    for (field, mass) in masses
        haskey(halo_config, mass) || throw(
            ArgumentError(
                "the mass :$mass of the field $field is not in the halo config of default_tree_config",
            ),
        )
    end
    blocks = [halo_config[mass] for (_, mass) in masses]
    allunique(blocks) || throw(
        ArgumentError(
            "the masses of the fields m_mean200, m_crit200, and m_tophat have to be different blocks of the halo " *
            "config, but are the blocks $(join(blocks, ", "))",
        ),
    )
    return _tree_config(halo_config, first.(masses), blocks)
end

# The default tree config of an `LHaloTreeManager` for the halo config of the simulation: the fields are linked to the
# blocks MMEA, MCRI, and MTOP of the halo config, with all identifiers of the block. The fields whose block the halo
# config does not have are left out, so that the tree can be traversed with any halo config.
function _manager_tree_config(halo_config::PropertyConfig)
    blocks = ["MMEA", "MCRI", "MTOP"]
    fields = [:m_mean200, :m_crit200, :m_tophat]
    included = [hasname(halo_config, block) for block in blocks]
    return _tree_config(halo_config, fields[included], blocks[included])
end

# The tree config with the fields `fields` and the blocks `blocks` of the halo config that they take their identifiers
# and units from.
function _tree_config(halo_config::PropertyConfig, fields, blocks)
    c = PropertyConfig{Symbol}()
    for (field, block) in zip(fields, blocks)
        identifiers = propertyidentifiers(halo_config, block)
        add_property!(c, field, halo_config.units[first(identifiers)], identifiers..., field)
    end
    add_property!(
        c,
        :veldisp,
        _PHYSVEL,
        1,
        :dsub,
        :SubhaloVelDisp,
        :SubhaloVelocityDispersion,
        :VelDisp,
        :VelocityDispersion,
        :DSUB,
        :veldisp,
    )
    add_property!(c, :most_bound_id, _NONE, :mbid, :SubhaloIDMostbound, :IDMostbound, :MBID, :most_bound_id)
    add_property!(c, :pos, _POS, 1, :pos, :SubhaloPos, :SubhaloPosition, :Position, :SPOS)
    add_property!(c, :vel, _PHYSVEL, 1, :vel, :SubhaloVel, :SubhaloVelocity, :Velocity, :SVEL)
    add_property!(c, :vmax, _PHYSVEL, 1, :vmax, :SubhaloVmax, :Vmax, :VMAX)
    add_property!(
        c,
        :subhalf_mass,
        _PHYSPOS,
        1,
        :rhms,
        :SubhaloHalfmassRad,
        :HalfmassRad,
        :RHMS,
        :subhalf_mass,
    )
    add_property!(c, :submasstab, _MASS, :smst, :SubhaloMassType, :MassType, :SMST, :submasstab)
    # the spin is the block SPIN of the subhalos, see default_subhalo_config
    add_property!(c, :spin, (p -> (1 + p.z)^2 / p.h0, u"kpc*km/s"), 2, :spin, :SubhaloSpin, :SPIN)
    add_property!(c, :snapnum, _NONE, :snapnum, :SnapNum)
    add_property!(c, :filenr, _NONE, :filenr, :FileNr)
    add_property!(c, :subhalo_index, _NONE, :subhalo_index, :SubfindIndex)
    add_property!(c, :first_progenitor, _NONE, :first_progenitor, :FirstProgenitorID)
    add_property!(c, :next_progenitor, _NONE, :next_progenitor, :NextProgenitorID)
    add_property!(c, :descendant, _NONE, :descendant, :DescendantID)
    add_property!(c, :first_halo_in_fof_group, _NONE, :first_halo_in_fof_group, :FirstSubhaloInFOFGroupID)
    add_property!(c, :next_halo_in_fof_group, _NONE, :next_halo_in_fof_group, :NextSubhaloInFOFGroupID)
    add_property!(c, :len, _NONE, :len, :Length)
    return c
end
