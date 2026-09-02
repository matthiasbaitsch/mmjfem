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

material_matrix(h, E, ν) = E * h^3 / (12(1 - ν^2)) * [1 ν 0; ν 1 0; 0 0 (1-ν)/2]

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


function ke(h, E, ν, cw=0)

    D = material_matrix(h, E, ν)

    function ke_func(e::PlaneQuadrangle)

        Ke = zeros(12, 12)
        jF = jacobian(parametrization(geometry(e)))
        ∇ˡHx, ∇ˡHy = make_dkq_gradients(coordinates(e))

        for (ξ, w) ∈ zip(gausslegendre(2, 2)...)
            J = jF(ξ)
            iJ = inv(J')
            detJ = det(J)

            # Plate stiffness
            ∇ᵍHx = iJ * ∇ˡHx(ξ)
            ∇ᵍHy = iJ * ∇ˡHy(ξ)
            B = [∇ᵍHx[1, :]', ∇ᵍHy[2, :]', ∇ᵍHy[1, :]' + ∇ᵍHx[2, :]']
            Ke .+= w * B' * D * B * detJ

            # Elastic support
            if cw != 0
                n4 = N4(ξ)
                Ke[1:3:end, 1:3:end] += w * cw * (n4 * n4') * detJ
            end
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


function post(h, E, ν, wHat::RealVec; scaling_factor=1)

    function post_func(f::PlaneQuadrangle, name::Symbol)
        we = wHat[dofindices(nodeindices(f), 3)]

        # Displacement
        name == :w && return we[1:3:end] ⋅ N4

        # Now we the shape functions
        Hx, Hy = make_dkq_functions(coordinates(f))

        # Rotations
        name == :βx && return we ⋅ Hx
        name == :βy && return we ⋅ Hy

        # Now we need gradients and a material law
        jF = jacobian(parametrization(geometry(f)))
        ∇ˡβx = ∇(we ⋅ Hx)
        ∇ˡβy = ∇(we ⋅ Hy)
        D = material_matrix(h, E, ν)

        # Section force function
        function sf(ξ::RealVec)
            J = jF(ξ)
            iJ = inv(J')
            ∇ᵍβx = iJ * ∇ˡβx(ξ)
            ∇ᵍβy = iJ * ∇ˡβy(ξ)
            ε = [∇ᵍβx[1], ∇ᵍβy[2], ∇ᵍβx[2] + ∇ᵍβy[1]]

            name == :Mx && return scaling_factor * (D[1, 1] * ε[1] + D[1, 2] * ε[2])
            name == :My && return scaling_factor * (D[2, 1] * ε[1] + D[2, 2] * ε[2])
            name == :Mxy && return scaling_factor * (D[2, 2] * ε[3])

            error()
        end

        return sf
    end

    return post_func
end


end
end