@testitem "Basic" begin
    using MMJMesh.Mathematics


    # -------------------------------------------------------------------------------------------------
    # 2D quadrature formula
    # -------------------------------------------------------------------------------------------------

    f = ProductFunction(Cos(), Polynomial(1, 2, 3))
    x, w = gausslegendre(4, 7)
    @test abs(integrate(f, QHat) - sum(w .* f.(x))) < 1e-5
end
