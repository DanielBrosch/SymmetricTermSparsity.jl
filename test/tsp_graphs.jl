module TSPGraphInitializationTests
using Test, SymmetricTermSparsity
using SymmetricTermSparsity: degree, is_vertex, out_orbit, in_orbit, split_all_ways,
    partitions, multiset_permutations, support_extension_hybrid_squares!

@testset "Hybrid term-sparsity initialization" begin
    p = Dict(MonomialOrbit([2, 2]) => 1)
    for n in (2, 5), homogeneous in (false, true)
        G = term_sparsity_graph(p, n; squares="hybrid", homogeneous=homogeneous)
        @test G.d == 2
        @test !is_vertex(G, MonomialOrbit([1]))
        @test all(v -> degree(v.monomial) == 2, G.vertices) == homogeneous
        make_chordal!.(G.vertices)
        support = Set(supp(G))
        @test MonomialOrbit([4]) in support
        @test MonomialOrbit([2, 2]) in support
        @test all(v -> MonomialOrbit(2 .* v.monomial.exponents) in support, G.vertices)
    end

    q = Dict(MonomialOrbit([2]) => 1)
    constraints = [Dict(MonomialOrbit(Int[]) => 1, MonomialOrbit([2]) => -1)]
    for n in (2, 5)
        Gs = term_sparsity_graphs(q, n, constraints, 3; squares="hybrid")
        @test [G.d for G in Gs] == [3, 2]
        @test is_vertex(Gs[1], MonomialOrbit([3]))
        @test is_vertex(Gs[2], MonomialOrbit([2]))
        @test all(G -> all(v -> degree(v.monomial) <= G.d, G.vertices), Gs)
    end
    @test only(term_sparsity_graphs(q, 2, [], 3; squares="hybrid")).d == 3

    basis = Set([MonomialOrbit([1, 1])])
    G = OrbitGraph(basis, 5)
    support_extension_hybrid_squares!(G; support=collect(keys(p)), basis=basis)
    @test Set(v.monomial for v in G.vertices) == basis
    make_chordal!.(G.vertices)
    @test Set(supp(G)) == Set(keys(p))

    @test_throws ArgumentError term_sparsity_graph(p, 2; squares="invalid")
    @test_throws ArgumentError term_sparsity_graphs(q, 2, constraints, 2; squares="invalid")
end
end
