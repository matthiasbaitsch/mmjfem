struct HeatConduction
    λ::Float64
    w::Float64
end

function ke(e::PlaneQuadrangle, p::HeatConduction)
    Ke = zeros(4, 4)
    jF = jacobian(parametrization(geometry(e)))
    for (ξ, ω) ∈ zip(gausslegendre(2, 2)...)
        J = jF(ξ)
        B = inv(J') * ∇N4(ξ)
        Ke += ω * B' * p.λ * B * det(J)
    end
    return Ke
end

function re(e::PlaneQuadrangle, p::HeatConduction)
    Re = zeros(4)
    jF = jacobian(parametrization(geometry(e)))
    for (ξ, ω) ∈ zip(gausslegendre(2, 2)...)
        J = jF(ξ)
        Re += ω * p.w * N4(ξ) * det(J)
    end
    return Re
end

function ke(e::PlaneTriangle, p::HeatConduction)
    B = ∇N3(e)
    return area(e) * B' * p.λ * B
end

re(e::PlaneTriangle, p::HeatConduction) = p.w * area(e) / 3 * ones(3)


struct HeatTransfer
    h::Float64
    θs::Float64
end

ke(e::Edge, p::HeatTransfer) = p.h * length(e) / 6 * [2 1; 1 2]
re(e::Edge, p::HeatTransfer) = p.h * p.θs * length(e) / 2 * [1, 1]


struct HeatFlux
    qn::Float64
end

re(e::Edge, p::HeatFlux) = p.qn * length(e) / 2 * [1, 1]
