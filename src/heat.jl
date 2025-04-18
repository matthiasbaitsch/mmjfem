module heat

using LinearAlgebra

using MMJFem
using MMJMesh.Meshes
using MMJMesh.Geometries
using MMJMesh.Mathematics


# Shape functions and gradients 
const N4 = nodalbasis(makeelement(:lagrange, QHat, k=1))
const ∇N4 = transpose(jacobian(N4))


function ke(λ)

    function ke_func(e::PlaneQuadrangle)
        Ke = zeros(4, 4)
        jF = jacobian(parametrization(geometry(e)))
        for (ξ, w) ∈ zip(gausslegendre(2, 2)...)
            J = jF(ξ)
            B = inv(J') * ∇N4(ξ)
            Ke += w * B' * λ * B * det(J)
        end
        return Ke
    end

    function ke_func(e::PlaneTriangle)
        A = area(e)
        B = ∇N3(e)
        return A * B' * λ * B
    end

    return ke_func
end


function re(ws)

    function re_func(e::PlaneQuadrangle)
        re = zeros(4)
        jF = jacobian(parametrization(geometry(e)))
        for (ξ, w) ∈ zip(gausslegendre(2, 2)...)
            J = jF(ξ)
            re += w * ws * N4(ξ) * det(J)
        end
        return re
    end

    function re_func(e::PlaneTriangle)
        return ws * area(e) / 3 * ones(3)
    end

    return re_func
end

end