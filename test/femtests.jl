@testitem "Fem" begin
    using MMJMesh.MMJBase


    # Calculate dof indices
    @test dofindex(1, 2, 2) == 2
    @test dofindices([1, 5], 1) == [1, 5]
    @test dofindices([1, 5], 2) == [1, 2, 9, 10]


    # Apply boundary conditions
    K = fill(99, 15, 15)
    r = fill(99, 15)
    apply_dirichlet_bcs!(K, r, [2, 4], [true, false, true])

    for i = [4, 6, 10, 12]
        @test K[i, :] == unitvector(i, 15)
        @test r[i] == 0
    end
end
