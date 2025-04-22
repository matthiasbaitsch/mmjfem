module dkqtests

using Test

using MMJFem
using MMJMesh.Meshes


# -------------------------------------------------------------------------------------------------
# Verify result for circular plate under constant load
# -------------------------------------------------------------------------------------------------

p = (r=12.0, h=0.2, E=34000e6, ν=0.3, p=5.0e3)
w_max = p.p * p.r^4 / (64 * p.E * p.h^3 / (12(1 - p.ν^2)))
relative_error(wHat) = 100 * abs(maximum(wHat[1:3:end]) - w_max) / w_max

m = Mesh("""
    SetFactory("OpenCASCADE");
    Point(1) = {0, 0, 0};
    Disk(1) = {0, 0, 0, $(p.r), $(p.r)};
    Point{1} In Surface{1};
    Recombine Surface {1};
    MeshSize{:} = 0.5;
    Mesh 2;
""")

setdata!(group(m, :elements), :ke, plate.dkq.ke(p.h, p.E, p.ν))
setdata!(group(m, :elements), :re, plate.dkq.re(p.p))
K, r = assemble_kr(m, 3)
apply_dirichlet_bcs!(K, r, group(m, :boundarynodes), [true, true, true])
wHat = K \ r

@test relative_error(wHat) < 0.051

end