module MMJFemRunTests

using Test
using MMJFem

@testset "MMJFem" begin
    @testset "Basic" include("basictests.jl")
    @testset "Fem" include("femtests.jl")
    @testset "Heat" include("heattests.jl")
    @testset "Plate DKQ" include("dkqtests.jl")
end

end
