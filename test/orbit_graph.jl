@testset "Chordal and support extension of an orbit graph" begin
    @test EdgeOrbit([
        1 1 2 3
        0 1 4 1
    ]).edge == [
        1 1 2 3
        0 1 4 1
    ]

    G = OrbitGraph(2, 6)

    add_edge!(G, EdgeOrbit([
        1 1 0 0
        0 0 1 1
    ]))

    G, PEO = make_chordal!(G)

    orbits = MonomialOrbit.([Int[], [1], [2], [1, 1]])
    vertices = [SymmetricTermSparsity.find_vertex(G, m) for m in orbits]
    @test number_of_components.(vertices) == [1, 6, 6, 1]
    @test SymmetricTermSparsity.no_edge_orbits(G) == 3  # self-loop [1 1; 1 1] is also counted!

    support_extension!(G)

    test_edge1 = EdgeOrbit([0 1 1; 2 0 0])

    @test test_edge1 in G.outer_edges
    @test reverse(test_edge1) in G.outer_edges

    make_chordal!.(G.vertices)

    test_edge2 = EdgeOrbit([0 2; 2 0])

    @test test_edge2 in joint_edges(vertices[3])
    @test number_of_components.(vertices) == [1, 6, 1, 1]
    @test SymmetricTermSparsity.no_edge_orbits(G) == 7   # both directions & self-loops are counted!

    G, PEO = make_chordal!(G)

    test_edge3 = EdgeOrbit([0 2; 1 1])

    @test test_edge3 in G.outer_edges
    @test reverse(test_edge3) in G.outer_edges
    @test sort(PEO) == collect(eachindex(G.vertices))
    @test G.vertices[last(PEO)].monomial == MonomialOrbit([1])
    @test SymmetricTermSparsity.no_edge_orbits(G) == 9

    support_extension!(G)
    make_chordal!(G)

    @test SymmetricTermSparsity.no_edge_orbits(G) == 9  # stabilizes
end
