module MMJFem

using SparseArrays
using LinearAlgebra
using StaticArrays: SMatrix
using CircularArrays: CircularArray

import FastGaussQuadrature

using Makie: Point2f, MoveTo, LineTo, ClosePath, BezierPath

using MMJMesh
using MMJMesh.Meshes
using MMJMesh.Geometries
using MMJMesh.Mathematics
using MMJMesh.Plots.Symbols: PSymbol

const PlaneTriangle = Face{2,3}
const PlaneQuadrangle = Face{2,4}

function ∇N3(e::PlaneTriangle)
    x = coordinates(e)
    u = x[:, 2] - x[:, 1]
    v = x[:, 3] - x[:, 2]
    w = x[:, 1] - x[:, 3]
    A = 0.5 * (u[1] * v[2] - u[2] * v[1])
    return 1 / (2 * A) * [-v[2] -w[2] -u[2]; v[1] w[1] u[1]]
end

const N4 = nodalbasis(makeelement(:lagrange, QHat, k=1))
const ∇N4 = transpose(jacobian(N4))

function gausslegendre(n1, n2)
    x1, w1 = FastGaussQuadrature.gausslegendre(n1)
    x2, w2 = FastGaussQuadrature.gausslegendre(n2)
    return vec([[x1i, x2i] for x1i = x1, x2i = x2]), vec(w1 * w2')
end

export PlaneTriangle, PlaneQuadrangle
export ∇N3, N4, ∇N4
export gausslegendre

include("fem.jl")
export ke, re, me, post
export assemble_kr, assemble_kmr, apply_dirichlet_bcs!, solve

include("symbols.jl")
export constraintsymbol

include("sections.jl")
export Material, Profile, RectangularProfile, CircularProfile, GenericProfile, AbstractSection, Section, GenericSection

include("heat.jl")
export HeatConduction, HeatTransfer, HeatFlux

include("dkq.jl")
export KirchhoffPlate

include("structural.jl")
export Force, Spring

include("truss.jl")
export Truss

end