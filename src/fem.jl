

dofindex(nodeindex::Integer, fieldindex::Integer, nfields::Integer) = nfields * (nodeindex - 1) + fieldindex


function dofindices(nodeindices::IntegerVec, nfields::Integer)
    if nfields == 1 || isempty(nodeindices)
        return nodeindices
    else
        return reduce(vcat, [nfields * (i - 1) .+ (1:nfields) for i = nodeindices])
    end
end


function assemble_kr(m, nfields=1; makesparse=true)
    N = nfields * nnodes(m)
    K = zeros(N, N)
    r = zeros(N)

    for e = entities(m)
        I = dofindices(nodeindices(e), nfields)
        hasdata(e, :ke) && (K[I, I] += data(e, :ke)(e))
        hasdata(e, :re) && (r[I] += data(e, :re)(e))
    end

    if makesparse
        return sparse(K), r
    else
        return K, r
    end
end


function assemble_kmr(m, nfields=1)
    N = nfields * nnodes(m)
    K = zeros(N, N)
    M = zeros(N, N)
    r = zeros(N)

    for e = entities(m)
        I = dofindices(nodeindices(e), nfields)
        hasdata(e, :ke) && (K[I, I] += data(e, :ke)(e))
        hasdata(e, :me_func) && (M[I, I] += data(e, :me_func)(e))
        hasdata(e, :re) && (r[I] += data(e, :re)(e))
    end

    return sparse(K), sparse(M), r
end


function apply_dirichlet_bcs!(K::RealMat, r::RealVec, dofs::IntegerVec, v::Real=0)
    r[dofs] .= v
    K[dofs, :] .= 0
    K[diagind(K)[dofs]] .= 1
    return nothing
end


function apply_dirichlet_bcs!(
    K::RealMat, r::RealVec, nodeindices::IntegerVec, fixed::AbstractArray{Bool}
)
    for node = nodeindices, dof = eachindex(fixed)
        if fixed[dof]
            I = dofindex(node, dof, length(fixed))
            K[I, :] .= 0
            K[I, I] = 1
            r[I] = 0
        end
    end
end


# Constraint of a node, one entry per dof, e.g. (true, false)
const BoolTuple = Tuple{Vararg{Bool}}

function apply_dirichlet_bcs!(K::RealMat, r::RealVec, m::Mesh)
    for n = nodes(m)
        c = data(n, :constraint)
        c isa BoolTuple && apply_dirichlet_bcs!(K, r, [index(n)], collect(c))
    end
end