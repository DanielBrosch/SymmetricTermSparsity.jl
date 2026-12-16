import Graphs
using Graphs: SimpleDiGraph, connected_components

export ExponentGraph, components

mutable struct ExponentGraph
    monomial::MonomialOrbit
    G::SimpleDiGraph # vertex maximum(m.exponents) + 1 is vertex 0
    function ExponentGraph(m::MonomialOrbit)
        return new(m, SimpleDiGraph(maximum(m.exponents; init=0) + 1))
    end
end

function Base.:(==)(G::ExponentGraph, H::ExponentGraph)
    return G.monomial == H.monomial && G.G == H.G
end

function add_edge!(G::ExponentGraph, e::EdgeOrbit)
    @assert out_orbit(e) == G.monomial == in_orbit(e)

    zero_to_nv(i) = i == 0 ? nv(G.G) : i

    for i in axes(e.edge, 2)
        Graphs.add_edge!(G.G, zero_to_nv.(e.edge[:, i])...)
    end
    return G
end

function add_edge!(G::ExponentGraph, edges...)
    for e in edges
        add_edge!(G, e)
    end
    return G
end

function components(G::ExponentGraph)
    comp = connected_components(G.G)
    res = Vector{Int}[]
    for c in comp
        replace!(c, nv(G.G) => 0)
        push!(res, c)
    end
    return sort!(sort!.(res))
end

# returns the monomial orbit corresponding to the variable exponents
function variable_orbit(EG::ExponentGraph)::MonomialOrbit
    comp = components(EG)

    variable_exponents = Int[]

    # we have a variable part!
    if 0 ∈ comp[1]
        variable_exponents = filter(x -> x ∈ comp[1], EG.monomial.exponents)
    end

    return MonomialOrbit(variable_exponents)
end
