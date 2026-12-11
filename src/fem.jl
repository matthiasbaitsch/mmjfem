struct Zero end
Base.:+(A::AbstractArray, ::Zero) = A
ke(e, ::Nothing) = Zero()
me(e, ::Nothing) = Zero()
re(e, ::Nothing) = Zero()
post(e, p, name::Symbol) = error("Unknown result $name")
post(e, name::Symbol) = post(e, data(e, :lhs), name)


dofindex(nodeindex::Integer, fieldindex::Integer, nfields::Integer) = nfields * (nodeindex - 1) + fieldindex

function dofindices(nodeindices::IntegerVec, nfields::Integer)
    if nfields == 1 || isempty(nodeindices)
        return nodeindices
    else
        return [dofindex(i, k, nfields) for i = nodeindices for k = 1:nfields]
    end
end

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


function assemble_kmr(m, nfields=1)
    N = nfields * nnodes(m)
    K = zeros(N, N)
    M = zeros(N, N)
    r = zeros(N)

    for e = entities(m)
        I = dofindices(nodeindices(e), nfields)
        K[I, I] += ke(e, data(e, :lhs))
        M[I, I] += me(e, data(e, :lhs))
        r[I] += re(e, data(e, :rhs))
    end

    return sparse(K), sparse(M), r
end


function solve(m)
    e = element(m, 1)
    nfields = size(ke(e, data(e, :lhs)), 1) ÷ nnodes(e)
    K, r = assemble_kr(m, nfields)
    apply_dirichlet_bcs!(K, r, m)
    return K \ r
end


function apply_dirichlet_bcs!(K::RealMat, r::RealVec, m::Mesh)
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
