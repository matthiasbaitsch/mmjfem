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


struct KirchhoffPlate
    h::Float64
    E::Float64
    ν::Float64
    p::Float64
    cw::Float64
end

KirchhoffPlate(h, E, ν, p) = KirchhoffPlate(h, E, ν, p, 0)

function ke(e::PlaneQuadrangle, plate::KirchhoffPlate)
    D = material_matrix(plate.h, plate.E, plate.ν)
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
        Ke += w * B' * D * B * detJ

        # Elastic support
        if plate.cw != 0
            n4 = N4(ξ)
            Ke[1:3:end, 1:3:end] += w * plate.cw * (n4 * n4') * detJ
        end
    end
    return Ke
end

function re(e::PlaneQuadrangle, plate::KirchhoffPlate)
    Re = zeros(12)
    jF = jacobian(parametrization(geometry(e)))
    for (ξ, w) ∈ zip(gausslegendre(2, 2)...)
        J = jF(ξ)
        Re[1:3:10] += w * plate.p * N4(ξ) * det(J)
    end
    return Re
end

function post(f::PlaneQuadrangle, plate::KirchhoffPlate, name::Symbol)
    we = data(f, :u)

    # Displacement
    name == :w && return we[1:3:end] ⋅ N4

    # Now we need the shape functions
    Hx, Hy = make_dkq_functions(coordinates(f))

    # Rotations
    name == :βx && return we ⋅ Hx
    name == :βy && return we ⋅ Hy

    # Only moments are left
    name ∈ (:Mx, :My, :Mxy) || error("Unknown result $name")

    # Now we need gradients and a material law
    jF = jacobian(parametrization(geometry(f)))
    ∇ˡβx = ∇(we ⋅ Hx)
    ∇ˡβy = ∇(we ⋅ Hy)
    D = material_matrix(plate.h, plate.E, plate.ν)

    # Section force function
    function sf(ξ::RealVec)
        J = jF(ξ)
        iJ = inv(J')
        ∇ᵍβx = iJ * ∇ˡβx(ξ)
        ∇ᵍβy = iJ * ∇ˡβy(ξ)
        ε = [∇ᵍβx[1], ∇ᵍβy[2], ∇ᵍβx[2] + ∇ᵍβy[1]]

        name == :Mx && return D[1, 1] * ε[1] + D[1, 2] * ε[2]
        name == :My && return D[2, 1] * ε[1] + D[2, 2] * ε[2]
        return D[3, 3] * ε[3]
    end

    return sf
end
