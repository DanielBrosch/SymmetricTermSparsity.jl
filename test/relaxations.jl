using CSDP
using JuMP: OPTIMAL, termination_status
import FlagSOS

# Polynomials are dictionaries of coefficients in the monomial-mean basis.
function meanpoly(terms...)
    return Dict(MonomialOrbit(exponents) => coefficient for (exponents, coefficient) in terms)
end

# All exponent vectors of length `n` in the orbit `m`, by enumeration.
function arrangements(m::MonomialOrbit, n)
    vectors = Iterators.product(fill(0:maximum(m.exponents; init=0), n)...)
    return [collect(v) for v in vectors if MonomialOrbit(collect(v)) == m]
end

# Count the orbits of pairs of monomials, one from each orbit.
function count_pair_orbits(m1, m2, n)
    pairs = Set(sort!(collect(zip(a, b))) for a in arrangements(m1, n), b in arrangements(m2, n))
    return length(pairs)
end

# The mean of the monomials in the orbit `m` at the point `x`.
function monomial_mean(m::MonomialOrbit, x)
    monomials = arrangements(m, length(x))
    return sum(prod(x .^ a) for a in monomials) / length(monomials)
end

function clique_families(p, n, constraints, order; strategy, squares=true)
    graphs = if isempty(constraints)
        [term_sparsity_graph(p, n; squares)]
    else
        term_sparsity_graphs(p, n, constraints, order; squares)
    end
    return map(graphs) do G
        # The benchmark driver completes every orbit before the symmetry strategy.
        strategy == "symmetry" && foreach(make_complete!, G.vertices)
        determine_maximal_cliques(G, last(make_chordal!(G; strategy)))
    end
end

function sparse_bound(p, n, constraints, families)
    optimizer = CSDP.Optimizer
    result = if isempty(constraints)
        solve_sdp(p, only(families); N=n, optimizer)
    else
        solve_sdp(p, constraints, families; N=n, optimizer)
    end
    @test termination_status(last(result).model) == OPTIMAL
    return first(result)
end

function dense_bound(p, n, constraints, order)
    optimizer = CSDP.Optimizer
    result = if isempty(constraints)
        solve_sdp_dense(p; N=n, optimizer)
    else
        solve_sdp_dense(p, constraints, order; N=n, optimizer)
    end
    @test termination_status(last(result).model) == OPTIMAL
    return first(result)
end

block_sizes(result) = sort!(collect(Int, result[2]); rev=true)

@testset "Newton basis and orbit counts" begin
    constant = MonomialOrbit(Int[])
    @test newton_basis_orbits([constant, MonomialOrbit([4])], 2, 2) ==
          Set(MonomialOrbit.([Int[], [1], [2], [1, 1]]))
    @test !in_symconvex_hull([[0.0, 0.0], [4.0, 0.0]], [4.0, 1.0])
    @test cnt_edge_orbs(MonomialOrbit([1]), MonomialOrbit([1])) == 2
    exponents = [0, 1, 2]
    @test MonomialOrbit(exponents).exponents == [2, 1]
    @test exponents == [0, 1, 2]
end

@testset "Edge orbit counts" begin
    monomials = MonomialOrbit.([Int[], [1], [2], [1, 1], [2, 1], [3], [1, 1, 1], [2, 2]])
    for m1 in monomials, m2 in monomials
        n = max(length(m1) + length(m2), 1)
        @test cnt_edge_orbs(m1, m2) == count_pair_orbits(m1, m2, n)
    end
    # More variables than both supports need do not create new orbits.
    @test count_pair_orbits(monomials[5], monomials[4], 5) == cnt_edge_orbs(monomials[5], monomials[4])

    # A complete graph holds every orbit of pairs, also when few variables
    # force the supports to overlap.
    for n in (2, 3, 6)
        G = OrbitGraph(Set(m for m in monomials[1:5] if length(m) <= n), n)
        make_complete!(G)
        for (i, v) in enumerate(G.vertices), (j, w) in enumerate(G.vertices)
            i == j && continue
            @test G.orbit_adjacency[i, j] == count_pair_orbits(v.monomial, w.monomial, n)
        end
    end
end

@testset "Young subgroups" begin
    for parts in ([3], [2, 1, 2], [1, 3, 1], [4, 2, 1])
        group = YoungGroup(parts)
        elements = [copy(g.d) for g in group]  # the iterator reuses one permutation
        blocks = [(sum(parts[1:(i - 1)]) + 1):sum(parts[1:i]) for i in eachindex(parts)]
        @test length(group) == length(elements) == prod(factorial, parts)
        @test allunique(elements)
        @test all(e -> all(sort(e[b]) == b for b in blocks), elements)
    end
end

@testset "Symmetry-reduced lower bounds" begin
    constant, square = MonomialOrbit(Int[]), MonomialOrbit([2])
    optimizer = CSDP.Optimizer
    p = Dict(constant => 2, square => 1)
    G = term_sparsity_graph(p, 3)
    cliques = determine_maximal_cliques(G, last(make_chordal!(G)))
    @test first(solve_sdp(p, cliques; N=3, optimizer)) ≈ 2 atol=1e-6
    @test first(solve_sdp_dense(p; N=3, optimizer)) ≈ 2 atol=1e-6

    q = Dict(square => -1)
    constraints = [Dict(constant => 1, square => -1)]
    graphs = term_sparsity_graphs(q, 4, constraints, 1)
    families = [determine_maximal_cliques(G, last(make_chordal!(G))) for G in graphs]
    @test first(solve_sdp(q, constraints, families; N=4, optimizer)) ≈ -1 atol=1e-6
    @test first(solve_sdp_dense(q, constraints, 1; N=4, optimizer)) ≈ -1 atol=1e-6
end

# The constraint 1 - mean(xᵢ²) ≥ 0.
const UNIT_BALL = meanpoly(Int[] => 1.0, [2] => -1.0)

# `bound` is the dense bound of the stated order. Each value was computed
# without symmetry reduction by SumOfSquares.jl with MOSEK.
const REFERENCE_PROBLEMS = [
    (
        n=6, order=3, bound=-0.3849002, constraints=[UNIT_BALL],
        p=meanpoly([6] => 1.0, [3, 3] => -1.0, [2, 1] => 1.0, [1] => -1.0),
    ),
    (
        n=4, order=2, bound=-2.3769227, constraints=[UNIT_BALL, meanpoly([1] => 1.0)],
        p=meanpoly([2, 2] => -1.0, [3] => 1.0, [1, 1] => 2.0),
    ),
    (
        n=3, order=2, bound=-0.8017187, constraints=[],
        p=meanpoly([4] => 1.0, [2, 2] => 3.0, [1, 1] => -2.0, [1] => 1.0),
    ),
    (  # fewer variables than the degree
        n=2, order=3, bound=-1.0225962, constraints=[UNIT_BALL],
        p=meanpoly([3, 3] => 1.0, [4] => 1.0, [2, 1] => -3.0),
    ),
    (
        n=5, order=3, bound=-0.5053650, constraints=[UNIT_BALL],
        p=meanpoly([4, 2] => 1.0, [2, 2, 2] => 1.0, [3, 1] => -2.0, [1, 1] => 1.0),
    ),
    (
        n=3, order=4, bound=-1.6750596, constraints=[UNIT_BALL],
        p=meanpoly([8] => 1.0, [4, 4] => -2.0, [3, 1] => 1.0, [1] => 1.0),
    ),
    (  # even in every variable, so components break the symmetry in both graphs
        n=4, order=3, bound=-0.0858076, constraints=[UNIT_BALL],
        p=meanpoly([6] => 1.0, [4, 2] => -2.0, [2, 2, 2] => 3.0, [2, 2] => -1.0),
    ),
]

@testset "Reference bounds" begin
    labeled_constraint_cliques = 0
    for (; n, order, bound, constraints, p) in REFERENCE_PROBLEMS
        dense = dense_bound(p, n, constraints, order)
        @test dense ≈ bound atol=1e-4

        # Completing the connected components involves no heuristic choice.
        # On these problems the resulting bound equals the dense one.
        families = clique_families(p, n, constraints, order; strategy="maximum")
        @test sparse_bound(p, n, constraints, families) ≈ bound atol=1e-4
        labeled_constraint_cliques += count(
            !isempty(m.fix) for cliques in families[2:end] for C in cliques for m in C
        )

        # Ties in the elimination order follow the iteration order of hashed
        # collections, so only the validity of these bounds is fixed.
        for (strategy, squares) in
            (("symmetry", true), ("sparsity", true), ("sparsity", "hybrid"), ("sparsity", false))
            families = clique_families(p, n, constraints, order; strategy, squares)
            @test sparse_bound(p, n, constraints, families) <= dense + 1e-4
        end
    end
    # The last problem has localizing blocks with broken symmetry.
    @test labeled_constraint_cliques > 0
end

@testset "Shared isotypic blocks" begin
    # FlagSOS adds the constant to every clique. Each clique then has a block
    # of size 3 for the trivial type and one of size 2 for the type (n-1, 1).
    # The block of type (n-2, 2) contains only the orbit of xᵢxⱼ. It has the
    # same basis in both cliques and enters the relaxation once.
    orbit(exponents) = SymBrokenMonomialOrbit(Int[], MonomialOrbit(exponents))
    cliques = [Set([orbit([1]), orbit([1, 1])]), Set([orbit([2]), orbit([1, 1])])]
    p = meanpoly([2] => 1.0)
    result = solve_sdp(p, cliques; N=4, optimizer=CSDP.Optimizer)
    @test block_sizes(result) == [3, 3, 2, 2, 1]
    @test first(result) ≈ 0 atol=1e-6

    # One clique gives the dense blocks, which follow from the decomposition
    # of the permutation modules of the monomial orbits of degree at most 3.
    problem = REFERENCE_PROBLEMS[1]
    dense = solve_sdp_dense(
        problem.p, problem.constraints, problem.order; N=problem.n, optimizer=CSDP.Optimizer
    )
    @test block_sizes(dense) == [7, 7, 4, 3, 3, 1, 1, 1]
end

@testset "Labeled monomial means" begin
    extension = Base.get_extension(SymmetricTermSparsity, :SymmetricTermSparsityFlagSOSExt)
    point = [0.3, -1.1, 0.7, 1.9, -0.4]
    for exponents in ([2], [1, 1], [2, 1], [3, 1, 1]), N in (3, 5), k in (1, 2)
        x = point[1:N]
        summands, coefficients = extension.label_monomial(
            FlagSOS.SymmetricFunction(exponents), N, k
        )
        @test sum(coefficients) ≈ 1
        # A summand carries its labeled exponents on the first k positions.
        value = sum(zip(summands, coefficients)) do (summand, coefficient)
            iszero(coefficient) && return 0.0
            labeled = [get(summand.exponents, i, 0) for i in 1:k]
            unlabeled = MonomialOrbit([e for (i, e) in summand.exponents if i > k])
            return coefficient * prod(x[1:k] .^ labeled) * monomial_mean(unlabeled, x[(k + 1):N])
        end
        @test value ≈ monomial_mean(MonomialOrbit(exponents), x)
    end
end

@testset "Variable limit" begin
    # Without constraints and with fully symmetric cliques, N may tend to infinity.
    optimizer = CSDP.Optimizer
    p = REFERENCE_PROBLEMS[3].p
    @test first(solve_sdp_dense(p; optimizer)) ≈ REFERENCE_PROBLEMS[3].bound atol=1e-4
    G = term_sparsity_graph(p, 4)
    foreach(make_complete!, G.vertices)
    cliques = determine_maximal_cliques(G, last(make_chordal!(G; strategy="symmetry")))
    @test all(isempty(m.fix) for C in cliques for m in C)
    @test first(solve_sdp(p, cliques; optimizer)) <= REFERENCE_PROBLEMS[3].bound + 1e-4

    broken = [Set([SymBrokenMonomialOrbit([1], MonomialOrbit(Int[]))])]
    @test_throws ArgumentError solve_sdp(p, broken; optimizer)
    @test_throws ArgumentError solve_sdp_dense(p, [UNIT_BALL], 2; optimizer)
end

@testset "One-call relaxation" begin
    optimizer = CSDP.Optimizer
    as_sets(families) = Set.(families)
    symmetric(families) = all(isempty(m.fix) for cliques in families for C in cliques for m in C)

    # The example of the README.
    p = meanpoly(Int[] => 2.0, [2] => 1.0)
    result = solve_relaxation(p, 3; optimizer)
    @test result.bound ≈ 2 atol=1e-6
    @test result.status == OPTIMAL
    @test block_sizes(result) == [2, 1]
    @test as_sets(result.cliques) == as_sets(term_sparsity_cliques(p, 3))
    # The leading entries are those of `solve_sdp`, in the same order.
    bound, blocks, seconds, model, jump = result
    @test (bound, blocks, seconds, model, jump) === Tuple(result)[1:5]

    # The test environment does not load MosekTools, which provides the default solver.
    @test_throws ArgumentError solve_relaxation(p, 3)
    @test_throws ArgumentError term_sparsity_cliques(p, 3; strategy="minimum")
    @test_throws ArgumentError term_sparsity_cliques(p, 3; sparse_level=0)
    @test_throws ArgumentError term_sparsity_cliques(p, 3; level=0)

    for (; n, order, constraints, p) in REFERENCE_PROBLEMS
        # Each reference order is the smallest admissible one, hence the default.
        # Completing the connected components involves no heuristic choice.
        expected = as_sets(clique_families(p, n, constraints, order; strategy="maximum"))
        @test as_sets(term_sparsity_cliques(p, n; constraints, strategy="maximum")) == expected
        @test as_sets(term_sparsity_cliques(p, n; constraints, level=order, strategy="maximum")) ==
              expected
        @test_throws ArgumentError term_sparsity_cliques(p, n; constraints, level=order - 1)

        # The default strategy keeps the full symmetry at every sparse order.
        @test symmetric(term_sparsity_cliques(p, n; constraints))
        @test symmetric(term_sparsity_cliques(p, n; constraints, sparse_level=2))
    end

    # The bound does not decrease with the sparse order and stays below the dense bound.
    for (; n, bound, constraints, p) in REFERENCE_PROBLEMS[[2, 3, 6]],
        strategy in ("symmetry", "sparsity")

        first_order = solve_relaxation(p, n; constraints, strategy, optimizer)
        second_order = solve_relaxation(p, n; constraints, strategy, sparse_level=2, optimizer)
        @test first_order.status == second_order.status == OPTIMAL
        @test first_order.bound - 1e-4 <= second_order.bound <= bound + 1e-4
    end

    # With completed components, these two problems attain the dense bound at the
    # default order and at the next one. The dense bound is the same at both orders.
    for (; n, order, bound, constraints, p) in REFERENCE_PROBLEMS[2:3], level in (nothing, order + 1)
        result = solve_relaxation(p, n; constraints, level, strategy="maximum", optimizer)
        @test result.status == OPTIMAL
        @test result.bound ≈ bound atol=1e-4
        @test length(result.cliques) == length(constraints) + 1
    end
end
