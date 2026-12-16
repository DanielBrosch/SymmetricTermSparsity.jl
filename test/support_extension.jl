using Test
using SymmetricTermSparsity
using SymmetricTermSparsity: degree, is_vertex, find_vertex, support_extension_hybrid_squares!
using SymmetricTermSparsity: split_all_ways, partitions

@testset "Monomial product support" begin
    vectors = [Int[], [0], [1], [2], [1, 1], [2, 1], [0, 1, 2]]
    for a in vectors, b in vectors
        l = length(a) + length(b)
        apad, bpad = vcat(a, zeros(Int, length(b))), vcat(b, zeros(Int, length(a)))
        expected = Set(
            sort!(filter!(!iszero, pa .+ pb); rev=true) for
            pa in SymmetricTermSparsity.multiset_permutations(apad, l),
            pb in SymmetricTermSparsity.multiset_permutations(bpad, l)
        )
        a_before, b_before = copy(a), copy(b)
        actual = monomial_product_support(a, b)
        @test Set(actual) == expected
        @test length(actual) == length(expected)
        @test a == a_before && b == b_before
    end

    @test Set(monomial_product_support(fill(2, 6), [2])) ==
          Set([fill(2, 7), [4, 2, 2, 2, 2, 2]])
    @test monomial_product_support(ones(Int, 12), Int[]) == [ones(Int, 12)]
end

@testset "Distinct support splits respect degree limits" begin
    for total in 0:9, part in partitions(total)
        m = MonomialOrbit(collect(part))
        raw = [vcat(Int[a...]', (m.exponents .- Int[a...])') for
               a in Iterators.product((0:q for q in m.exponents)...)]
        @test Set(split_all_ways(m)) == Set(EdgeOrbit.(raw))
        for d in 0:total
            expected = filter(e -> sum(e[1, :]) <= d && sum(e[2, :]) <= d, raw)
            actual = split_all_ways(m; max_degree=d)
            @test Set(actual) == Set(EdgeOrbit.(expected))
            @test length(actual) == length(Set(actual))
            @test Set(split_all_ways(m.exponents; max_degree=d)) == Set(expected)
        end
    end
    @test length(split_all_ways(MonomialOrbit(ones(Int, 16)))) == 17
    @test length(split_all_ways(MonomialOrbit(fill(2, 10)))) == 66
    @test isempty(split_all_ways([1, -1]))
    @test isempty(split_all_ways(MonomialOrbit([2]); max_degree=-1))

    v = [1, 0, 2]
    raw = [vcat(Int[a...]', (v .- Int[a...])') for
           a in Iterators.product((0:q for q in v)...)]
    @test Set(split_all_ways(v; max_degree=2)) ==
          Set(filter(e -> sum(e[1, :]) <= 2 && sum(e[2, :]) <= 2, raw))
end

@testset "Adding orbit vertices" begin
    monomials = MonomialOrbit.([Int[], [3]])
    for G in (OrbitGraph(Set(monomials), 3), OrbitGraph(SingleOrbitGraph.(monomials, 3), 3))
        add_edge!(G, EdgeOrbit(reshape([0, 3], 2, 1)))
        make_chordal!(G)
        old_adjacency = copy(G.orbit_adjacency)
        old_bounds = copy(G.upper_adjacency_bound)
        old_edges = edge_orbits(G)

        vertex = SingleOrbitGraph(MonomialOrbit([2, 1]), 3)
        add_edge!(vertex, EdgeOrbit([2 1 0; 0 2 1]))
        @test add_vertex!(G, vertex) === G
        @test find_vertex(G, vertex.monomial) === vertex
        @test G.vertex_index[vertex.monomial] == 3
        @test isempty(G.edge_adjacency[vertex.monomial])
        @test G.k == 2 && G.d == 3
        @test !G.is_chordal
        @test G.orbit_adjacency[1:2, 1:2] == old_adjacency
        @test G.upper_adjacency_bound[1:2, 1:2] == old_bounds
        @test G.orbit_adjacency[3, :] == [0, 0, length(vertex.edges_joint)]
        @test G.upper_adjacency_bound ==
              [cnt_edge_orbs(v.monomial, w.monomial) for v in G.vertices, w in G.vertices]
        @test edge_orbits(G) == union(old_edges, vertex.edges_joint)

        adjacency = G.orbit_adjacency
        @test add_vertex!(G, SingleOrbitGraph(MonomialOrbit([2, 1]), 3)) === G
        @test add_vertex!(G, SingleOrbitGraph(MonomialOrbit([4]), 3)) === G
        @test nv(G) == 3 && G.orbit_adjacency === adjacency
        @test find_vertex(G, vertex.monomial) === vertex

        add_edge!(G, EdgeOrbit([3 0; 2 1]))
        _, peo = make_chordal!(G)
        @test G.is_chordal && sort(peo) == collect(1:nv(G))
    end

    G = OrbitGraph(Set([MonomialOrbit([3])]), 1)
    add_vertex!(G, SingleOrbitGraph(MonomialOrbit([1, 1]), 1))
    @test nv(G) == 1
    @test_throws AssertionError add_vertex!(G, SingleOrbitGraph(MonomialOrbit([2]), 2))
    @test OrbitGraph(3, 1).d == 3
    @test OrbitGraph(0, 0).d == 0
end

@testset "Support extension grows a sparse basis" begin
    for extend! in (support_extension!, support_extension_hybrid_squares!), n in (2, 5)
        sparse = OrbitGraph(Set([MonomialOrbit([2])]), n)
        full = OrbitGraph(2, n)
        for G in (sparse, full)
            add_edge!(G, EdgeOrbit([2 0; 0 2]))
            make_chordal!(G)
            @test extend!(G) === G
        end

        @test Set(v.monomial for v in sparse.vertices) == Set(MonomialOrbit.([[2], [1, 1]]))
        @test edge_orbits(sparse) == edge_orbits(full)
        @test sparse.d == sparse.k == 2
        @test !is_vertex(sparse, MonomialOrbit([2, 1]))
        @test !is_vertex(sparse, MonomialOrbit(Int[]))
        if extend! === support_extension!
            @test isempty(full.edge_adjacency[MonomialOrbit(Int[])])
        end

        for G in (sparse, full)
            _, peo = make_chordal!(G; strategy="maximum")
            @test G.is_chordal && sort(peo) == collect(1:nv(G))
        end
        @test edge_orbits(sparse) == edge_orbits(full)
    end
end

@testset "Constrained support extension respects each graph's degree limit" begin
    constraints = [Dict(MonomialOrbit(Int[]) => 1.0, MonomialOrbit([2]) => 1.0)]
    for extend! in (support_extension!, support_extension_hybrid_squares!)
        sparse = [OrbitGraph(Set([MonomialOrbit([d])]), 3) for d in (3, 2)]
        full = [OrbitGraph(d, 3) for d in (3, 2)]
        for Gs in (sparse, full)
            add_edge!(Gs[1], EdgeOrbit([3 0; 0 3]))
            add_edge!(Gs[2], EdgeOrbit(reshape([2, 2], 2, 1)))
            make_chordal!.(Gs)
            extend!(Gs, constraints)
        end

        for (G, reference, d) in zip(sparse, full, (3, 2))
            @test G.d == d
            @test all(v -> degree(v.monomial) <= d && length(v.monomial) <= G.n, G.vertices)
            # Hybrid closure feeds the localizing square (x_i x_j)^2 back into
            # the objective graph, where x_i x_j is also within the degree limit.
            expected = d == 2 || extend! === support_extension_hybrid_squares!
            @test is_vertex(G, MonomialOrbit([1, 1])) == expected
            @test edge_orbits(G) == edge_orbits(reference)
            @test size(G.orbit_adjacency) == size(G.upper_adjacency_bound) == (nv(G), nv(G))
            _, peo = make_chordal!(G)
            @test G.is_chordal && sort(peo) == collect(1:nv(G))
        end
    end
end
