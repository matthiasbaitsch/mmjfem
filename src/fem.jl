function assemble_kr(m)
    N = nnodes(m)
    K = zeros(N, N)
    r = zeros(N)

    for e = entities(m)
        I = nodeindices(e)
        hasdata(e, :ke) && (K[I, I] += data(e, :ke)(e))
        hasdata(e, :re) && (r[I] += data(e, :re)(e))
    end

    return sparse(K), r
end

function assemble_kmr(m)
    N = nnodes(m)
    K = zeros(N, N)
    M = zeros(N, N)
    r = zeros(N)

    for e = entities(m)
        I = nodeindices(e)
        hasdata(e, :ke) && (K[I, I] += data(e, :ke)(e))
        hasdata(e, :me_func) && (M[I, I] += data(e, :me_func)(e))
        hasdata(e, :re) && (r[I] += data(e, :re)(e))
    end

    return sparse(K), sparse(M), r
end

function apply_dirichlet_bcs!(K, r, dofs, v=0)
    K[dofs, :] .= 0
    r[dofs] .= v
    K[diagind(K)[dofs]] .= 1
    nothing
end
