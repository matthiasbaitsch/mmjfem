# -------------------------------------------------------------------------------------------------
# Material
# -------------------------------------------------------------------------------------------------

struct Material
    E::Float64
    ν::Float64
end

Material(; E, ν=0.0) = Material(E, ν)

G(m::Material) = m.E / (2 * (1 + m.ν))


# -------------------------------------------------------------------------------------------------
# Profiles, local axes: x along the bar, y and z in the cross section, Iy = ∫z² dA
# -------------------------------------------------------------------------------------------------

abstract type Profile end


# -------------------------------------------------------------------------------------------------
# Rectangular profile
# -------------------------------------------------------------------------------------------------

struct RectangularProfile <: Profile
    b::Float64
    h::Float64
end

A(p::RectangularProfile) = p.b * p.h
Iy(p::RectangularProfile) = p.b * p.h^3 / 12
Iz(p::RectangularProfile) = p.h * p.b^3 / 12

function It(p::RectangularProfile)
    a, c = max(p.b, p.h), min(p.b, p.h)
    return a * c^3 * (1 / 3 - 0.21 * c / a * (1 - (c / a)^4 / 12))
end


# -------------------------------------------------------------------------------------------------
# Circular profile
# -------------------------------------------------------------------------------------------------

struct CircularProfile <: Profile
    d::Float64
end

A(p::CircularProfile) = π * p.d^2 / 4
Iy(p::CircularProfile) = π * p.d^4 / 64
Iz(p::CircularProfile) = Iy(p)
It(p::CircularProfile) = π * p.d^4 / 32

struct GenericProfile <: Profile
    A::Float64
    Iy::Float64
    Iz::Float64
    It::Float64
end

GenericProfile(; A=NaN, Iy=NaN, Iz=NaN, It=NaN) = GenericProfile(A, Iy, Iz, It)

A(p::GenericProfile) = p.A
Iy(p::GenericProfile) = p.Iy
Iz(p::GenericProfile) = p.Iz
It(p::GenericProfile) = p.It


# -------------------------------------------------------------------------------------------------
# Section
# -------------------------------------------------------------------------------------------------

abstract type AbstractSection end

struct Section{M,P} <: AbstractSection
    material::M
    profile::P
end

EA(s::Section) = s.material.E * A(s.profile)
EIy(s::Section) = s.material.E * Iy(s.profile)
EIz(s::Section) = s.material.E * Iz(s.profile)
GIt(s::Section) = G(s.material) * It(s.profile)


# -------------------------------------------------------------------------------------------------
# Generic section
# -------------------------------------------------------------------------------------------------

struct GenericSection <: AbstractSection
    EA::Float64
    EIy::Float64
    EIz::Float64
    GIt::Float64
end

GenericSection(; EA=NaN, EIy=NaN, EIz=NaN, GIt=NaN) = GenericSection(EA, EIy, EIz, GIt)

EA(s::GenericSection) = s.EA
EIy(s::GenericSection) = s.EIy
EIz(s::GenericSection) = s.EIz
GIt(s::GenericSection) = s.GIt
