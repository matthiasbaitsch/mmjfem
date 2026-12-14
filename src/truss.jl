# -------------------------------------------------------------------------------------------------
# Truss struct
# -------------------------------------------------------------------------------------------------

struct Truss
    section::AbstractSection
    theory::Symbol # :linear, :second_order
    Truss(s, t=:linear) = new(s, t)
end


# -------------------------------------------------------------------------------------------------
# Helper functions
# -------------------------------------------------------------------------------------------------

# Unit vector in direction of truss
d0(e::Edge) = (coordinates(e, 2) - coordinates(e, 1)) / length(e)

# Transformation vector
t0(e::Edge) = [-d0(e); d0(e)]

# Displacement vector
ue(e::Edge) = data(e, :u)

# Normal force, 0 if no displacement set
function normalforce(e::Edge, p::Truss)
    if hasdata(e, :u)
        return EA(p.section) / length(e) * t0(e) ⋅ ue(e)
    else
        return 0
    end
end


# -------------------------------------------------------------------------------------------------
# Stiffness
# -------------------------------------------------------------------------------------------------

function ke(e::Edge, p::Truss)
    if p.theory == :linear
        return ke_linear(e, p)
    elseif p.theory == :second_order
        return ke_second_order(e, p)
    end
    error("Unknown theory: $(p.theory)")
end

function post(e::Edge, p::Truss, name::Symbol)
    name == :N && return normalforce(e, p)
    error("Unknown result $name")
end

function ke_linear(e::Edge, p::Truss)
    t = t0(e)
    return EA(p.section) / length(e) * t * t'
end

function ke_sigma(e::Edge, p::Truss)
    d = d0(e)
    G = I - d * d'
    return normalforce(e, p) / length(e) * [G -G; -G G]
end

function ke_second_order(e::Edge, p::Truss)
    return ke_linear(e, p) + ke_sigma(e, p)
end
