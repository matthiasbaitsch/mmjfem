@testitem "Heat" begin
    using MMJMesh.Meshes


    # -------------------------------------------------------------------------------------------------
    # Verify result for circular plate
    # -------------------------------------------------------------------------------------------------

    function solve(q, s)
        m = Mesh("""
            SetFactory("OpenCASCADE");
            Point(1) = {0, 0, 0};
            Disk(1) = {0, 0, 0, $(p.r), $(p.r)};
            Point{1} In Surface{1};
            $(q ? "Recombine Surface {1};" : "")
            MeshSize{:} = $s;
            Mesh 2;
        """)
        setdata!(group(m, :elements), :ke, heat.ke(p.λ))
        setdata!(group(m, :elements), :re, heat.re(p.w))
        K, r = assemble_kr(m)
        apply_dirichlet_bcs!(K, r, group(m, :boundarynodes))
        return K \ r
    end

    p = (r=2.2, λ=2.19, w=1.96)
    Θ_max = p.w * p.r^2 / (4 * p.λ)
    relative_error(ΘHat) = 100 * abs(maximum(ΘHat) - Θ_max) / Θ_max

    @test relative_error(solve(false, 0.1)) < 0.04
    @test relative_error(solve(true, 0.1)) < 0.02
end
