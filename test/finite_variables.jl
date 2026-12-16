using Test
using SymmetricTermSparsity
using SymmetricTermSparsity: multiset_permutations, edge_products, monomial_neighbors

@testset "Finite numbers of variables" begin
    @testset "Correlated inner moves retain separate components" begin
        cases = [
            (3, [2, 1], EdgeOrbit([2 1 0; 0 2 1]), 2),
            (4, [1, 1], EdgeOrbit([1 1 0 0; 0 0 1 1]), 3),
            # At n = 2k + 1, the same relations connect the entire orbit.
            (5, [2, 1], EdgeOrbit([2 1 0; 0 2 1]), 1),
            (5, [1, 1], EdgeOrbit([1 1 0 0; 0 0 1 1]), 1),
        ]
        for (n, exponents, edge, components) in cases
            G = OrbitGraph(Set([MonomialOrbit(exponents)]), n)
            add_edge!(G, edge)
            make_chordal!(G; strategy="maximum")

            @test only(G.vertices).components == components
            @test number_of_components(only(G.vertices)) == components
            test_maximum_components(G, [edge])
        end
    end

    @testset "Every inner edge relation agrees with expanded components" begin
        for (n, exponents) in [(3, [2, 1]), (3, [3, 2, 1]), (4, [2, 1])]
            representative = vcat(exponents, zeros(Int, n - length(exponents)))
            relations = Set(
                EdgeOrbit(vcat(representative', other')) for
                other in multiset_permutations(representative, n)
            )
            for edge in relations
                G = OrbitGraph(Set([MonomialOrbit(copy(exponents))]), n)
                add_edge!(G, edge)
                make_chordal!(G; strategy="maximum")

                test_maximum_components(G, [edge])
                @test all(e -> size(e.edge, 2) <= n, edge_orbits(G))
            end
        end
    end

    @testset "Completion fits the available variables" begin
        for (n, exponents) in [(0, Int[]), (1, [1]), (2, [2, 1]), (3, [1, 1]),
                               (4, [1, 1]), (5, [2, 1])]
            G = SingleOrbitGraph(MonomialOrbit(exponents), n)
            make_complete!(G)
            orbit_size = size_monomial_orbit(G.monomial, n)

            @test G.is_chordal
            @test G.components == number_of_components(G) == 1
            @test all(e -> size(e.edge, 2) <= n, G.edges_joint)
            @test sum(size_edge_orbit(e, n) for e in G.edges_joint) == orbit_size^2
        end
    end

    @testset "Paths account for middle-only variables" begin
        first_edge = EdgeOrbit([1 0; 0 2])
        second_edge = EdgeOrbit([2 0; 0 3])
        same_position = EdgeOrbit(reshape([1, 3], 2, 1))
        different_positions = EdgeOrbit([1 0; 0 3])

        @test edge_products(first_edge, second_edge, 2) == Set([same_position])
        @test edge_products(first_edge, second_edge, 3) ==
              Set([same_position, different_positions])
        @test isempty(edge_products(first_edge, second_edge, 1))

        for n in (2, 3)
            G = OrbitGraph(Set(MonomialOrbit.([[1], [2], [3]])), n)
            add_edge!(G, first_edge, second_edge)
            make_chordal!(G; strategy="maximum")
            test_maximum_components(G, [first_edge, second_edge])
        end
    end

    @testset "Clique neighbors fit fixed and variable positions" begin
        start = SymBrokenMonomialOrbit([0], [1])
        edge = EdgeOrbit([1 0; 0 1])
        fixed_neighbor = SymBrokenMonomialOrbit([1], Int[])
        variable_neighbor = SymBrokenMonomialOrbit([0], [1])

        @test monomial_neighbors(start, edge, 2) == Set([fixed_neighbor])
        @test monomial_neighbors(start, edge, 3) ==
              Set([fixed_neighbor, variable_neighbor])
        @test all(m -> length(m.fix) + length(m.var) <= 2,
                  monomial_neighbors(start, edge, 2))
    end
end
