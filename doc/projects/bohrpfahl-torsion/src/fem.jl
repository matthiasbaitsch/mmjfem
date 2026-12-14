# Grundlegende Funktionen für Finite-Elemente-Berechnungen mit MMJMesh
#
# Ein Modell ist ein Struct mit Parametern. Es wird mit setdata!(..., :lhs, ...) an Netzentitäten
# gehängt, wenn es zur Matrix beiträgt, und mit setdata!(..., :rhs, ...), wenn es zur rechten Seite
# beiträgt. Die Beiträge liefern Methoden von ke und re für die Kombination aus Entität und Modell.

using LinearAlgebra
using SparseArrays
using MMJMesh
using MMJMesh.Meshes


# -------------------------------------------------------------------------------------------------
# Entitäten ohne Modell tragen nichts bei
# -------------------------------------------------------------------------------------------------

struct Zero end
Base.:+(A::AbstractArray, ::Zero) = A

ke(e, ::Nothing) = Zero()
re(e, ::Nothing) = Zero()

post(e, p, name::Symbol) = error("Unknown result $name")
post(e, name::Symbol) = post(e, data(e, :lhs), name)


# -------------------------------------------------------------------------------------------------
# Freiheitsgrade, Assemblierung, Randbedingungen, Lösung
# -------------------------------------------------------------------------------------------------

dofindex(nodeindex, fieldindex, nfields) = nfields * (nodeindex - 1) + fieldindex
dofindices(nodeindices, nfields) = [dofindex(i, k, nfields) for i = nodeindices for k = 1:nfields]

function assemble_kr(m, nfields=1)
    N = nfields * nnodes(m)
    K = zeros(N, N)
    r = zeros(N)

    for e = entities(m)
        I = dofindices(nodeindices(e), nfields)
        K[I, I] += ke(e, data(e, :lhs))
        r[I] += re(e, data(e, :rhs))
    end

    return sparse(K), r
end

# Homogene Dirichlet-Randbedingungen aus :fixed, z. B. (true, false) für u fest und v frei
function apply_dirichlet_bcs!(K, r, m)
    for n = nodes(m)
        fixed = something(data(n, :fixed), ())
        for k = eachindex(fixed)
            if fixed[k]
                I = dofindex(index(n), k, length(fixed))
                K[I, :] .= 0
                K[I, I] = 1
                r[I] = 0
            end
        end
    end
end

# Anzahl der Freiheitsgrade je Knoten aus der Matrix des ersten Elements
function solve(m)
    e = element(m, 1)
    nfields = size(ke(e, data(e, :lhs)), 1) ÷ nnodes(e)
    K, r = assemble_kr(m, nfields)
    apply_dirichlet_bcs!(K, r, m)
    return K \ r
end


# -------------------------------------------------------------------------------------------------
# Knotenlasten und Federn, eine Komponente je Freiheitsgrad
# -------------------------------------------------------------------------------------------------

struct Force
    components::Vector{Float64}
    Force(components::Real...) = new(collect(components))
end

re(::Node, p::Force) = p.components

struct Spring
    components::Vector{Float64}
    Spring(components::Real...) = new(collect(components))
end

ke(::Node, p::Spring) = diagm(p.components)
