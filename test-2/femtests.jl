@testitem "Assembly with fixed dofs" default_imports = false begin
    using Test
    using DomainSets
    using MMJMesh
    using MMJMesh.Meshes

    # MMJFem from src-2 instead of the package
    include(joinpath(@__DIR__, "..", "src-2", "MMJFem.jl"))
    using .MMJFem

    # Dummy model, element matrix and vector filled with 3
    struct Dummy
        n::Int
    end
    MMJFem.ke(e::MeshEntity, p::Dummy) = fill(3.0, p.n, p.n)
    MMJFem.re(e::MeshEntity, p::Dummy) = fill(3.0, p.n)

    # One field, node 1 fixed
    m = Mesh(0 .. 2, 2)
    setdata!(group(m, :elements), :model, Dummy(2))
    setdata!(node(m, 1), :fixed, true)

    K, r = assemble_kr(m)
    apply_dirichlet_bcs!(K, r, m)

    @test K == [
        1 0 0
        3 6 3
        0 3 3
    ]
    @test r == [0, 6, 3]

    # Two fields, node 1 fixed in the first, node 3 in the second field
    m = Mesh(0 .. 2, 2)
    setdata!(group(m, :elements), :model, Dummy(4))
    setdata!(node(m, 1), :fixed, (true, false))
    setdata!(node(m, 3), :fixed, (false, true))

    K, r = assemble_kr(m, 2)
    apply_dirichlet_bcs!(K, r, m)

    @test K == [
        1 0 0 0 0 0
        3 3 3 3 0 0
        3 3 6 6 3 3
        3 3 6 6 3 3
        0 0 3 3 3 3
        0 0 0 0 0 1
    ]
    @test r == [0, 3, 6, 6, 3, 0]
end
