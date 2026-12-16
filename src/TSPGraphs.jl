export term_sparsity_graph, term_sparsity_graphs, term_sparsity_cliques

"""
    term_sparsity_graph(p, n; squares=true, homogeneous=false, newton_polytope=false)

Construct the unconstrained term-sparsity graph in `n` variables. Represent
`p` by a dictionary from monomial orbits to coefficients. The square policy
can be `true`, `false`, or `"hybrid"`. The optional Newton-polytope filter
restricts the monomial basis by linear programming.
"""
function term_sparsity_graph(
    p,
    n::Int;
    newton_polytope::Bool = false,
    squares::Union{Bool,AbstractString} = true,
    homogeneous::Bool = false,
)
    squares in (true, false, "hybrid") ||
        throw(ArgumentError("squares must be true, false, or \"hybrid\""))
    support = Set{MonomialOrbit}(m for (m, c) in p if !iszero(c))
    isempty(support) && error("Polynomial has empty support.")

    if homogeneous
        degrees = unique(degree(m) for m in support)
        length(degrees) == 1 ||
            error("homogeneous=true, but p is not homogeneous.")
        deg = only(degrees)
        iseven(deg) || error("A nonzero homogeneous SOS must have even degree.")
        lvl = deg ÷ 2
    else
        lvl = cld(maximum(degree, support), 2)
        push!(support, MonomialOrbit(Int[]))
    end

    basis = newton_polytope ?
        newton_basis_orbits(collect(support), lvl, n; homogeneous=homogeneous) : nothing

    if squares === true
        G = if basis !== nothing
            OrbitGraph(basis, n)
        elseif homogeneous
            OrbitGraph(Set(MonomialOrbit(collect(λ)) for λ in partitions(lvl) if length(λ) <= n), n)
        else
            OrbitGraph(lvl, n)
        end
        union!(support, (MonomialOrbit(2 .* v.monomial.exponents) for v in G.vertices))
        support_extension!(G; support=support, basis=keys(G.vertex_index))
    elseif squares === false
        edges = Set{EdgeOrbit}()
        monomials = Set{MonomialOrbit}()
        for m in support, e in split_all_ways(m; max_degree=lvl)
            oo, io = out_orbit(e), in_orbit(e)
            max(length(oo), length(io)) <= n || continue
            if basis !== nothing && !(oo in basis && io in basis)
                continue
            end
            push!(edges, e)
            push!(monomials, oo, io)
        end
        G = OrbitGraph(monomials, n)
        for e in edges
            add_edge!(G, e)
        end
    else
        # A homogeneous certificate has no constant basis element.
        G = homogeneous ? OrbitGraph(Set{MonomialOrbit}(), n) : OrbitGraph(0, n)
        G.d = lvl
        support_extension_hybrid_squares!(G; support=support, basis=basis)
    end
    return G
end

"""
    term_sparsity_graphs(p, n, constraints, lvl; squares=true)

Construct the objective graph and one localizing graph per symmetric polynomial
constraint at relaxation order `lvl`. Each dictionary in `constraints` represents
a polynomial constrained to be nonnegative.
"""
function term_sparsity_graphs(
    p, n::Int, constraints, lvl; squares::Union{Bool,AbstractString}=true,
)
    squares in (true, false, "hybrid") ||
        throw(ArgumentError("squares must be true, false, or \"hybrid\""))
    degs = [cld(maximum(degree, keys(g)), 2) for g in constraints]
    min_lvl = max(cld(maximum(degree, keys(p)), 2), maximum(degs; init=0))
    if lvl < min_lvl
        @warn "Level too small for the given polynomial and constraints. Consider increasing lvl to at least $min_lvl."
    end

    @info "Computing support"
    support = collect(MonomialOrbit, keys(p))
    push!(support, MonomialOrbit(Int[]))
    for g in constraints
        append!(support, keys(g))
    end
    if squares === true
        for d in 1:lvl, λ in partitions(d)
            push!(support, MonomialOrbit(2 .* collect(λ)))
        end
    end
    unique!(support)

    @info "Computing orbit graphs"
    levels = [lvl; lvl .- degs]
    Gs = [OrbitGraph(squares === true ? d : 0, n) for d in levels]
    for (G, d) in zip(Gs, levels)
        G.d = d
    end
    if squares == "hybrid"
        support_extension_hybrid_squares!(Gs, constraints; support=support)
    else
        support_extension!(Gs, constraints; support=support)
        if squares === false
            for G in Gs
                G.d = maximum(v -> degree(v.monomial), G.vertices)
            end
        end
    end
    return Gs
end

const CHORDAL_STRATEGIES = ("symmetry", "sparsity", "maximum")

# The smallest relaxation order that the degrees of `p` and the constraints allow.
function minimal_level(p, constraints)
    half_degree(q) = cld(maximum(degree, keys(q); init=0), 2)
    return max(half_degree(p), maximum(half_degree, constraints; init=0))
end

# Extend `G` to a chordal graph and return its maximal cliques.
function chordal_cliques!(G::OrbitGraph, strategy)
    # The symmetry-promoting strategy completes every orbit first, so that
    # every maximal clique keeps the full symmetry.
    strategy == "symmetry" && foreach(make_complete!, G.vertices)
    return determine_maximal_cliques(G, last(make_chordal!(G; strategy)))
end

"""
    term_sparsity_cliques(p, n; constraints=[], level=nothing, sparse_level=1, strategy="symmetry")

Construct the term-sparsity graphs of a problem in `n` variables, extend them to
chordal graphs, and return their maximal cliques. The result holds one clique
family for the objective `p`, followed by one for each polynomial in
`constraints`. This is the form that `solve_sdp` expects.

`level` is the relaxation order of the Lasserre hierarchy. It defaults to the
smallest order that the degrees of `p` and of the constraints allow.
`sparse_level` is the sparse order. Each order after the first extends the
support by the edges of the previous chordal extension and extends the graphs
again. The iteration stops early once no graph changes.

`strategy` selects the chordal extension. The default `"symmetry"` completes
every orbit and then calls `make_chordal!`, so every clique keeps the full
symmetry. The strategies `"sparsity"` and `"maximum"` are those of `make_chordal!`.

```jldoctest
julia> p = Dict(MonomialOrbit(Int[]) => 2.0, MonomialOrbit([2]) => 1.0);

julia> families = term_sparsity_cliques(p, 3);

julia> length(only(families))
2
```
"""
function term_sparsity_cliques(
    p,
    n::Int;
    constraints=[],
    level::Union{Nothing,Int}=nothing,
    sparse_level::Int=1,
    strategy::AbstractString="symmetry",
)
    strategy in CHORDAL_STRATEGIES || throw(ArgumentError(
        "strategy must be \"symmetry\", \"sparsity\", or \"maximum\"",
    ))
    sparse_level >= 1 || throw(ArgumentError("sparse_level must be at least 1"))
    lowest = minimal_level(p, constraints)
    lvl = something(level, lowest)
    lvl >= lowest || throw(ArgumentError(
        "level must be at least $lowest for the degrees of this problem",
    ))

    graphs = if isempty(constraints) && lvl == lowest
        OrbitGraph[term_sparsity_graph(p, n)]
    else
        term_sparsity_graphs(p, n, constraints, lvl)
    end

    families = [chordal_cliques!(G, strategy) for G in graphs]
    for _ in 2:sparse_level
        support_extension!(graphs, constraints)
        # A graph that is still chordal gained no edge and keeps its cliques.
        changed = findall(G -> !G.is_chordal, graphs)
        isempty(changed) && break
        for i in changed
            families[i] = chordal_cliques!(graphs[i], strategy)
        end
    end
    return families
end
