module truss

using LinearAlgebra

using MMJFem
using MMJFem: EA, section
using MMJMesh
using MMJMesh.Meshes


d0(e::Edge) = (coordinates(e, 2) - coordinates(e, 1)) / length(e)
t0(e::Edge) = [-d0(e); d0(e)]
ue(e::Edge) = data(e, :u)
normalforce(e::Edge) = EA(section(e)) / length(e) * t0(e) ⋅ ue(e)

function ke(e::Edge)
    t = t0(e)
    return EA(section(e)) / length(e) * t * t'
end

function ks(e::Edge)
    d = d0(e)
    G = I - d * d'
    return normalforce(e) / length(e) * [G -G; -G G]
end

"Element stiffness matrix of second-order theory"
ke2(e::Edge) = ke(e) + ks(e)

function post(e::Edge, name::Symbol)
    name == :N && return normalforce(e)
    error("Unknown result $name")
end

"""
    Force(components...)

Nodal force, serves as `:re` function of a node, e.g. `setdata!(n, :re, Force(0, -10))`.
"""
struct Force
    components::Vector{Float64}
    Force(components::Real...) = new(collect(components))
end

(f::Force)(::Node) = f.components
end
