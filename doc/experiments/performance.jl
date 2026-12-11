using MMJFem
using MMJMesh
using MMJMesh.Meshes
using MMJMesh.Plots

import CairoMakie
using SparseArrays
using LinearAlgebra

m = Mesh(
    """
    SetFactory("OpenCASCADE");
    Rectangle(1) = {0, 0, 0, 1, 1, 0};
    MeshSize{:} = 0.01;
    Recombine Surface {:};
    Mesh.Algorithm = 5;    
    Mesh 2;
    """
);

##

mplot(m, edgesvisible=true) |> mconf()

println("n nodes   : ", nnodes(m))
println("n edges   : ", nedges(m))
println("n elements: ", nelements(m))

nlinks = (4 + 4) * nelements(m) + 2 * nedges(m)

println((nlinks + 2 * nelements(m) + nedges(m)) * 8 / 1024^2)
println(Base.summarysize(m.topology.entities) / 1024^2)
println(Base.summarysize(m.topology.links) / 1024^2)
println(Base.summarysize(m.topology.links[(2, 0)]) / 1024^2)
println(Base.summarysize(m.topology.links[(2, 1)]) / 1024^2)
println(Base.summarysize(m.topology.links[(1, 0)]) / 1024^2)

p = (h=0.2, E=34000e6, ν=0.2, cw=1e10, p=5e3 + 0.2 * 2500 * 10)


##

ke = rand(12, 12)
re = rand(12)

function xassemble_kr(m, nfields=1; makesparse=true)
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


# Dummy
setdata!(group(m, :elements), :ke, e -> ke)
setdata!(group(m, :elements), :re, e -> re)
@time K, r = xassemble_kr(m, 3);
@time K, r = xassemble_kr(m, 3, makesparse=false);
K = nothing;
r = nothing;
GC.gc()

##

# DKQ
plate = KirchhoffPlate(p.h, p.E, p.ν, p.p)
setdata!(group(m, :elements), :lhs, plate)
setdata!(group(m, :elements), :rhs, plate)
@time K, r = assemble_kr(m, 3);
K = nothing;
r = nothing;
GC.gc()

