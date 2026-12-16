using Test
using SymmetricTermSparsity
using SymmetricTermSparsity: multiset_permutations, Graphs

# Compare the expanded graph with the complete components of its original edges.
function test_maximum_components(G::OrbitGraph, original_edges::Vector{EdgeOrbit})
    monomials = Vector{Int}[]
    for vertex in G.vertices
        exponents = vcat(vertex.monomial.exponents, zeros(Int, G.n - length(vertex.monomial)))
        append!(monomials, multiset_permutations(exponents, G.n))
    end

    original_graph = Graphs.SimpleGraph(length(monomials))
    original_edge_set = union(Set(original_edges), Set(SymmetricTermSparsity.reverse.(original_edges)))
    for i in eachindex(monomials), j in (i + 1):length(monomials)
        edge = EdgeOrbit(vcat(monomials[i]', monomials[j]'))
        if edge in original_edge_set
            Graphs.add_edge!(original_graph, i, j)
        end
    end

    component = zeros(Int, length(monomials))
    for (index, vertices) in enumerate(Graphs.connected_components(original_graph))
        component[vertices] .= index
    end

    completed_edges = edge_orbits(G)
    for i in eachindex(monomials), j in (i + 1):length(monomials)
        edge = EdgeOrbit(vcat(monomials[i]', monomials[j]'))
        @test (edge in completed_edges) == (component[i] == component[j])
    end
end

@testset "Completed orbit pairs have exact adjacency bounds" begin
    for n in 2:4, parts in (([1], [2]), ([2], [1, 1]), ([2, 1], [1, 1]))
        G = OrbitGraph(Set(MonomialOrbit.(parts)), n)
        v, w = G.vertices
        a = vcat(v.monomial.exponents, zeros(Int, n - length(v.monomial)))
        b = vcat(w.monomial.exponents, zeros(Int, n - length(w.monomial)))
        expected = Set(EdgeOrbit(vcat(a', p')) for p in multiset_permutations(b, n))

        SymmetricTermSparsity.add_all_edges!(G, v, w)
        @test G.outer_edges == union(expected, Set(SymmetricTermSparsity.reverse.(expected)))
        @test G.upper_adjacency_bound[1, 2] == G.upper_adjacency_bound[2, 1] == length(expected)
        @test G.orbit_adjacency[1, 2] == length(expected)
        make_complete!(G)
        edges = edge_orbits(G)
        make_complete!(G)
        @test edge_orbits(G) == edges
    end
end

@testset "Maximum chordal extension" begin
    @testset "Separate components and isolated vertex" begin
        G = OrbitGraph(Set(MonomialOrbit.([Int[], [1], [2], [3]])), 3)
        original_edges = [EdgeOrbit(reshape([1, 2], 2, 1)), EdgeOrbit(reshape([2, 3], 2, 1))]
        add_edge!(G, original_edges...)

        result, peo = make_chordal!(G; strategy="maximum")

        @test result === G
        @test G.is_chordal
        @test all(vertex -> vertex.is_chordal, G.vertices)
        @test sort(peo) == collect(eachindex(G.vertices))
        test_maximum_components(G, original_edges)

        completed_edges = copy(edge_orbits(G))
        result, peo = make_chordal!(G; strategy="maximum")
        @test result === G
        @test edge_orbits(G) == completed_edges
        @test sort(peo) == collect(eachindex(G.vertices))
    end

    @testset "Paths through inner and outer edges" begin
        G = OrbitGraph(Set(MonomialOrbit.([[1], [2], [3]])), 3)
        original_edges = [
            EdgeOrbit(reshape([1, 2], 2, 1)),
            EdgeOrbit([2 0; 0 2]),
            EdgeOrbit(reshape([2, 3], 2, 1)),
        ]
        add_edge!(G, original_edges...)

        _, peo = make_chordal!(G; strategy="maximum")

        @test G.is_chordal
        @test sort(peo) == collect(eachindex(G.vertices))
        @test all(vertex -> vertex.components == 1, G.vertices)
        test_maximum_components(G, original_edges)
    end

    @testset "Complete components of an already chordal graph" begin
        G = OrbitGraph(Set(MonomialOrbit.([[1], [2], [3]])), 3)
        original_edges = [EdgeOrbit(reshape([1, 2], 2, 1)), EdgeOrbit(reshape([2, 3], 2, 1))]
        add_edge!(G, original_edges...)
        make_chordal!(G)

        @test G.is_chordal
        @test !(EdgeOrbit(reshape([1, 3], 2, 1)) in G.outer_edges)

        _, peo = make_chordal!(G; strategy="maximum")

        @test sort(peo) == collect(eachindex(G.vertices))
        test_maximum_components(G, original_edges)
    end
end
