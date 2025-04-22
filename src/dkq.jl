module plate
module dkq

using StaticArrays
using LinearAlgebra
using CircularArrays

using MMJFem

using MMJMesh
using MMJMesh.Meshes
using MMJMesh.Geometries
using MMJMesh.Mathematics

dkq_coeff_hx = include("generated/dkq_coeff_hx.jl")
dkq_coeff_hy = include("generated/dkq_coeff_hy.jl")

function make_dkq_functions(nodes)
    nodes = CircularArray(nodes)
    sides = nodes[:, 2:5] - nodes[:, 1:4]
    l = norm.(eachcol(sides))
    c = sides[1, :] ./ l
    s = sides[2, :] ./ l
    params = [l; s; c]
    e = [2 1 2 1 0 1 0 0; 1 2 0 1 2 0 1 0]
    cx = dkq_coeff_hx(zeros(12, 8), params...)
    cy = dkq_coeff_hy(zeros(12, 8), params...)
    return MPolynomial(e, SMatrix{12,8}(cx), QHat), MPolynomial(e, cy, QHat)
end

function make_dkq_gradients(nodes)
    Hx, Hy = make_dkq_functions(nodes)
    return transpose(jacobian(Hx)), transpose(jacobian(Hy))
end

function ke(h, E, ν)

    D = E * h^3 / (12 * (1 - ν^2)) * [1 ν 0; ν 1 0; 0 0 (1-ν)/2]

    function ke_func(e::PlaneQuadrangle)
        Ke = zeros(12, 12)
        jF = jacobian(parametrization(geometry(e)))
        ∇ˡHx, ∇ˡHy = make_dkq_gradients(coordinates(e))
        for (ξ, w) ∈ zip(gausslegendre(2, 2)...)
            J = jF(ξ)
            iJ = inv(J')
            ∇ᵍHx = iJ * ∇ˡHx(ξ)
            ∇ᵍHy = iJ * ∇ˡHy(ξ)
            B = [∇ᵍHx[1, :]', ∇ᵍHy[2, :]', ∇ᵍHy[1, :]' + ∇ᵍHx[2, :]']
            Ke += w * B' * D * B * det(J)
        end
        return Ke
    end

    return ke_func
end


function re(p)

    function re_func(e::PlaneQuadrangle)
        re = zeros(12)
        jF = jacobian(parametrization(geometry(e)))
        for (ξ, w) ∈ zip(gausslegendre(2, 2)...)
            J = jF(ξ)
            re[1:3:10] += w * p * N4(ξ) * det(J)
        end
        return re
    end

    return re_func
end

end
end