@testitem "Truss" begin
    using MMJMesh.Meshes

    m = Mesh([0.0 4.0 0.0; 0.0 0.0 3.0], [[1, 2], [1, 3], [3, 2]], 1)
    setdata!(node(m, 1), :fixed, (true, true))
    setdata!(node(m, 2), :fixed, (false, true))
    setdata!(group(m, :elements), :lhs, Truss(GenericSection(EA=60000)))
    setdata!(node(m, 3), :rhs, Force(120, 0))

    K, r = assemble_kr(m, 2)
    apply_dirichlet_bcs!(K, r, m)
    u = K \ r
    setdata!(m, :u, u)

    @test post.(elements(m), :N) ≈ [120, 90, -150]
end


@testitem "Truss second order" begin
    using MMJMesh.Meshes

    h, k, P, H = 1.0, 100.0, 50.0, 1.0
    m = Mesh([0.0 0.0; 0.0 h], [[1, 2]], 1)
    setdata!(node(m, 1), :fixed, (true, true))
    setdata!(group(m, :elements), :lhs, Truss(GenericSection(EA=1e4), :second_order))
    setdata!(node(m, 2), :lhs, Spring(k, 0))
    setdata!(node(m, 2), :rhs, Force(H, -P))

    for _ = 1:5
        setdata!(m, :u, solve(m))
    end

    @test data(node(m, 2), :u)[1] ≈ H / (k - P / h)
end
