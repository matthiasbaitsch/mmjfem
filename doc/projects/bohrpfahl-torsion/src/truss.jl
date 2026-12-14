struct Truss
    EA::Float64
    theory::Symbol # :linear, :second_order
    Truss(EA, theory=:linear) = new(EA, theory)
end

# Einheitsvektor in Stabrichtung und Transformationsvektor
d0(e::Edge) = (coordinates(e, 2) - coordinates(e, 1)) / length(e)
t0(e::Edge) = [-d0(e); d0(e)]

# Normalkraft, 0 solange keine Verschiebungen im Netz stehen
function normalforce(e::Edge, p::Truss)
    if hasdata(e, :u)
        return p.EA / length(e) * t0(e) ⋅ data(e, :u)
    else
        return 0.0
    end
end

function ke_linear(e::Edge, p::Truss)
    t = t0(e)
    return p.EA / length(e) * t * t'
end

# Anteil der Normalkraft nach Theorie II. Ordnung
function ke_sigma(e::Edge, p::Truss)
    d = d0(e)
    G = I - d * d'
    return normalforce(e, p) / length(e) * [G -G; -G G]
end

function ke(e::Edge, p::Truss)
    if p.theory == :linear
        return ke_linear(e, p)
    elseif p.theory == :second_order
        return ke_linear(e, p) + ke_sigma(e, p)
    end
    error("Unknown theory: $(p.theory)")
end

function post(e::Edge, p::Truss, name::Symbol)
    name == :N && return normalforce(e, p)
    error("Unknown result $name")
end
