struct Force
    components::Vector{Float64}
    Force(components::Real...) = new(collect(components))
end

re(::Node, p::Force) = p.components


struct Spring
    components::Vector{Float64}
    Spring(components::Real...) = new(collect(components))
end

ke(::Node, p::Spring) = diagm(p.components)
