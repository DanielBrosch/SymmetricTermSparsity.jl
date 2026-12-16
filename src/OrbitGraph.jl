using Combinatorics, LinearAlgebra, DataStructures
import Graphs: add_vertex!

export OrbitGraph,
    add_vertex!,
    supp,
    support_extension!,
    nv,
    edge_orbits,
    no_edge_orbits,
    make_complete!,
    support_extension_hybrid_squares!

"""
    OrbitGraph(level::Int, n::Int)
    OrbitGraph(monomials::Set{MonomialOrbit}, n::Int)

Construct a graph in `n` variables with one vertex per monomial orbit in the
degree-`level` basis or in a supplied set. Edges can be added by orbit.
"""
mutable struct OrbitGraph
    n::Int
    vertices::Vector{SingleOrbitGraph}
    vertex_index::Dict{MonomialOrbit,Int}
    outer_edges::Set{EdgeOrbit}
    edge_adjacency::Dict{MonomialOrbit,Set{EdgeOrbit}}  # outgoing edge orbits grouped by their out_orbit
    orbit_adjacency::Matrix{Int} # current adjacency matrix between the orbits
    upper_adjacency_bound::Matrix{Int} # upper bound on the adjacency matrix between the orbits
    k::Int # maximum length of monomials
    d::Int # maximum allowed monomial degree
    is_chordal::Bool

    function OrbitGraph(monomials::Set{MonomialOrbit}, n::Int)
        vertices = [SingleOrbitGraph(m, n) for m in monomials]
        vertex_index = Dict(v.monomial => i for (i, v) in enumerate(vertices))
        edge_adjacency = Dict(v.monomial => Set{EdgeOrbit}() for v in vertices)
        return new(
            n,
            vertices,
            vertex_index,
            Set{EdgeOrbit}(),
            edge_adjacency,
            zeros(Int, length(monomials), length(monomials)),
            Int[cnt_edge_orbs(m1, m2) for m1 in monomials, m2 in monomials],
            maximum(length, monomials; init=0),
            maximum(degree, monomials; init=0),
            true,
        )
    end

    function OrbitGraph(lvl::Int, n::Int)
        orbits = MonomialOrbit[MonomialOrbit(Int[])]
        for d in 1:lvl
            parts = [MonomialOrbit(collect(λ)) for λ in partitions(d) if length(λ) <= n]
            orbits = vcat(orbits, parts)
        end
        G = OrbitGraph(Set(orbits), n)
        G.d = lvl
        return G
    end

    function OrbitGraph(lvl::Int, support::Vector{Vector{Float64}}, n::Int)
        orbits = MonomialOrbit[MonomialOrbit(Int[])]
        for d in 1:lvl
            for m in partitions(d)
                if length(m) ≤ n && in_symconvex_hull(support, vcat(Float64.(m), zeros(lvl - length(m))))
                    orbits = vcat(orbits, MonomialOrbit(m))
                end
            end
        end
        G = OrbitGraph(Set(orbits), n)
        G.d = lvl
        return G
    end

    function OrbitGraph(SingleOrbitGraphs::Vector{SingleOrbitGraph}, n::Int)
        monomials = [v.monomial for v in SingleOrbitGraphs]
        vertex_index = Dict(v.monomial => i for (i, v) in enumerate(SingleOrbitGraphs))
        edge_adjacency = Dict(v.monomial => Set{EdgeOrbit}() for v in SingleOrbitGraphs)
        return new(
            n,
            SingleOrbitGraphs,
            vertex_index,
            Set{EdgeOrbit}(),
            edge_adjacency,
            zeros(Int, length(monomials), length(monomials)),
            Int[cnt_edge_orbs(m1, m2) for m1 in monomials, m2 in monomials],
            maximum(length, monomials; init=0),
            maximum(degree, monomials; init=0),
            true,
        )
    end
end

@inline function find_vertex(
    G::OrbitGraph, m::MonomialOrbit
)::Union{SingleOrbitGraph,Nothing}
    i = get(G.vertex_index, m, nothing)
    return i === nothing ? nothing : G.vertices[i]
end

@inline function find_index(G::OrbitGraph, m::MonomialOrbit)::Union{Int,Nothing}
    return get(G.vertex_index, m, nothing)
end

@inline is_vertex(G::OrbitGraph, m::MonomialOrbit) = haskey(G.vertex_index, m)

"""
    add_vertex!(G::OrbitGraph, new_vertex::SingleOrbitGraph)

Add a missing orbit within the degree and variable limits of `G`, and return `G`.
"""
function add_vertex!(G::OrbitGraph, new_vertex::SingleOrbitGraph)
    m = new_vertex.monomial
    if is_vertex(G, m) || degree(m) > G.d || length(m) > G.n
        return G
    end
    @assert new_vertex.n == G.n "Vertex and graph must have the same number of variables"

    n = nv(G)
    adjacency = zeros(Int, n + 1, n + 1)
    bounds = similar(adjacency)
    adjacency[1:n, 1:n] = G.orbit_adjacency
    bounds[1:n, 1:n] = G.upper_adjacency_bound
    adjacency[end, end] = length(new_vertex.edges_joint)
    bounds[end, end] = cnt_edge_orbs(m, m)
    for (i, v) in enumerate(G.vertices)
        bounds[i, end] = bounds[end, i] = cnt_edge_orbs(v.monomial, m)
    end

    push!(G.vertices, new_vertex)
    G.vertex_index[m] = n + 1
    G.edge_adjacency[m] = Set{EdgeOrbit}()
    G.orbit_adjacency = adjacency
    G.upper_adjacency_bound = bounds
    G.k = max(G.k, length(m))
    G.is_chordal &= new_vertex.is_chordal
    return G
end

function add_edge!(G::OrbitGraph, e::EdgeOrbit)
    n = size(e.edge, 2)
    if n > G.n  # edge has more variables than allowed
        return G
    end
    io = out_orbit(e)
    oo = in_orbit(e)
    in_index = find_index(G, io)
    out_index = find_index(G, oo)

    vi = find_vertex(G, io)
    vo = find_vertex(G, oo)

    @assert vi !== nothing && vo !== nothing "Edge cannot be added, vertices not part of the graph!"

    if io == oo
        add_edge!(vi, e)
        G.orbit_adjacency[in_index, in_index] = length(vi.edges_joint)
        G.is_chordal = G.is_chordal & vi.is_chordal
    else
        if !(e ∈ G.outer_edges)
            G.is_chordal = false

            push!(G.outer_edges, e)
            push!(G.edge_adjacency[io], e)
            G.orbit_adjacency[in_index, out_index] += 1

            er = reverse(e)

            push!(G.outer_edges, er)
            push!(G.edge_adjacency[oo], er)
            G.orbit_adjacency[out_index, in_index] += 1
        end
    end

    return G
end

function add_edge!(G::OrbitGraph, edges...)
    for e in edges
        add_edge!(G, e)
    end
    return G
end

# add all edges between two single orbit graphs
function add_all_edges!(G::OrbitGraph, v1::SingleOrbitGraph, v2::SingleOrbitGraph)
    exps1 = v1.monomial.exponents
    exps2 = v2.monomial.exponents
    tmp = vcat(exps1, zeros(Int, length(exps2)))
    exps2 = vcat(exps2, zeros(Int, length(exps1)))
    exps1 = tmp

    tmp_edges = all_assignments(
        vector_multiplicities(exps1),
        vector_multiplicities(exps2);
        color_labels=unique!(exps1),
        box_labels=unique!(exps2),
    )

    for e_mat in tmp_edges
        e = EdgeOrbit(e_mat)
        add_edge!(G, e)
    end

    # All allowed edges are present; later pivots can skip completing this pair again.
    i, j = find_index(G, v1.monomial), find_index(G, v2.monomial)
    G.upper_adjacency_bound[i, j] = G.upper_adjacency_bound[j, i] = G.orbit_adjacency[i, j]

    return G
end

function nv(G::OrbitGraph)
    return length(G.vertices)
end

function edge_orbits(G::OrbitGraph)
    res = Set{EdgeOrbit}()

    res = res ∪ G.outer_edges

    for G_single in G.vertices
        res = res ∪ G_single.edges_joint
    end

    return res
end

function no_edge_orbits(G::OrbitGraph)
    return length(edge_orbits(G))
end

"""
    make_chordal!(G::OrbitGraph; strategy="symmetry")

Extend `G` to a chordal graph and return `(G, PEO)`. The `"symmetry"` and
`"sparsity"` strategies choose an elimination order heuristically. The `"maximum"`
strategy completes every connected component, including when `G` is already chordal.
"""
function make_chordal!(G::OrbitGraph; strategy="symmetry")
    if strategy == "maximum"
        make_chordal!.(G.vertices)
        previous_edge_count = -1
        all_vertices = trues(nv(G))

        while true
            edge_count = length(G.outer_edges) + sum(v -> length(v.edges_joint), G.vertices)
            edge_count == previous_edge_count && break
            previous_edge_count = edge_count

            # Retain every vertex so paths through earlier pivots are also completed.
            for v in G.vertices
                make_simplicial!(G, v, all_vertices, copy(G.outer_edges))
                make_chordal!.(G.vertices)
            end
        end

        for (i, v) in enumerate(G.vertices)
            G.orbit_adjacency[i, i] = length(v.edges_joint)
        end
        G.is_chordal = true
        return G, sortperm([v.components for v in G.vertices]; rev=true)
    end

    if G.is_chordal
        nr_components = [v.components for v in G.vertices]
        return G, sortperm(nr_components; rev=true)
    end

    make_chordal!.(G.vertices)

    PEO = Int[]

    remaining_verts = BitVector(true for _ in 1:nv(G))
    remaining_edges = deepcopy(G.outer_edges)
    while length(PEO) < nv(G)
        components = [
            remaining_verts[i] ? v.components : -1 for (i, v) in enumerate(G.vertices)
        ]

        if strategy == "symmetry"
            min_comp = minimum(filter(x -> x >= 0, components))
            candidates = findall(x -> x == min_comp, components)
            nr_neighbors = [count(!iszero, G.orbit_adjacency[i, :]) for i in candidates]
            min_index = findmin(nr_neighbors)[2]
            new_simplicial_vertex = candidates[min_index]
        elseif strategy == "sparsity"
            max_comp = maximum(components)
            candidates = findall(x -> x == max_comp, components)
            nr_neighbors = [count(!iszero, G.orbit_adjacency[i, :]) for i in candidates]
            min_index = findmin(nr_neighbors)[2]
            new_simplicial_vertex = candidates[min_index]
        else
            return error("Unknown strategy for making chordal!")
        end

        push!(PEO, new_simplicial_vertex)
        remaining_edges = make_simplicial!(
            G, G.vertices[new_simplicial_vertex], remaining_verts, remaining_edges
        )
        remaining_verts[new_simplicial_vertex] = false
        make_chordal!.(G.vertices)
    end

    G.is_chordal = true

    return G, PEO
end

function make_simplicial!(
    G::OrbitGraph,
    v::SingleOrbitGraph,
    subgraph_indicator::BitVector=trues(nv(G)),
    remaining_edges::Set{EdgeOrbit}=G.outer_edges,
)
    # need to complete all triangles involving v
    relevant_vertices = [w.monomial for w in G.vertices[subgraph_indicator]]
    incident_edges = [
        f for f in G.edge_adjacency[v.monomial] if
              f in remaining_edges && subgraph_indicator[G.vertex_index[in_orbit(f)]]
    ]
    # neighbors = unique([in_orbit(f) for f in incident_edges])
    neighbors = Set(in_orbit(f) for f in incident_edges)
    nr_of_cmps = v.components

    # collect all the neighbors which component number is relatively prime to the component number of v (those must be completed to one component!)
    rel_prime_neighbors = [
        w for w in neighbors if gcd(G.vertices[G.vertex_index[w]].components, nr_of_cmps) == 1
    ]

    for w in rel_prime_neighbors  # make all rel. prime neighbors complete
        neighbor = G.vertices[G.vertex_index[w]]
        if neighbor.components == 1
            continue
        end
        make_complete!(neighbor)
    end

    if nr_of_cmps == 1
        rel_prime_neighbors = vcat(rel_prime_neighbors, v.monomial) # also v must be completed to all other vertices
    end
    neighbor_indices = [G.vertex_index[w] for w in rel_prime_neighbors]

    for a in 1:(length(neighbor_indices)-1)
        i1 = neighbor_indices[a]

        for b in (a+1):length(neighbor_indices)
            i2 = neighbor_indices[b]

            if G.orbit_adjacency[i1, i2] == G.upper_adjacency_bound[i1, i2]
                continue
            end

            add_all_edges!(G, G.vertices[i1], G.vertices[i2])
        end
    end
    if nr_of_cmps == 1  # all relevant_vertices are complete, so the induced subgraph is complete
        for e in incident_edges
            delete!(remaining_edges, e)
            delete!(remaining_edges, reverse(e))
        end

        return remaining_edges
    end

    # Case a): one edge within v, one involving another orbit
    for e in v.edges_joint
        out_index = find_index(G, out_orbit(e))
        for f in incident_edges
            in_index = find_index(G, in_orbit(f))
            if G.orbit_adjacency[out_index, in_index] ==
                G.upper_adjacency_bound[out_index, in_index] # already complete, skip!
                continue
            end
            efs = edge_products(e, f, G.n)
            for ef in efs
                add_edge!(G, ef)
            end
        end
    end

    # Cases b + c): both edges have exactly one side in v
    for e in incident_edges
        out_index = find_index(G, in_orbit(e))
        reversed_e = reverse(e)
        for f in incident_edges
            in_index = find_index(G, in_orbit(f))
            if G.orbit_adjacency[out_index, in_index] ==
                G.upper_adjacency_bound[out_index, in_index] # already complete, skip!
                continue
            end
            efs = edge_products(reversed_e, f, G.n)
            for ef in efs
                add_edge!(G, ef)
            end
        end
    end

    for e in incident_edges
        delete!(remaining_edges, e)
        delete!(remaining_edges, reverse(e))
    end

    return remaining_edges
end

# unconstrained case
function supp(G::OrbitGraph)
    support = [product_orbit(e) for e in G.outer_edges]
    for G_single in G.vertices
        #@assert length(G_single.edges_temp) == 0
        append!(support, (product_orbit(e) for e in G_single.edges_joint))
    end
    unique!(support)

    return support
end

# constrained case
function supp(Gs::Vector{OrbitGraph}, constraints)
    support = supp(Gs[1])

    i = 1
    for G in Gs[2:end]
        support_i = supp(G)
        for m1 in support_i
            for m2 in keys(constraints[i])
                prod_supp = monomial_product_support(m1.exponents, m2.exponents)
                append!(support, (MonomialOrbit(p) for p in prod_supp))
            end
        end
        i += 1
    end
    return unique!(support)
end

function add_support_edge!(G::OrbitGraph, e::EdgeOrbit)
    size(e.edge, 2) > G.n && return false
    endpoints = (out_orbit(e), in_orbit(e))

    all(m -> degree(m) <= G.d, endpoints) || return false

    for m in endpoints
        if !is_vertex(G, m)
            add_vertex!(G, SingleOrbitGraph(m, G.n))
        end
    end
    add_edge!(G, e)
    return true
end

"""
    support_extension!(graph; support=supp(graph), basis=nothing)
    support_extension!(graphs, constraints; support=supp(graphs, constraints))

Extend the graph or family of objective and localizing graphs using the current
support. For an individual graph, `basis` can restrict the admissible endpoints.
"""
function support_extension!(G::OrbitGraph; support=supp(G), basis=nothing)
    for orbit in support
        m::MonomialOrbit = orbit
        new_es = split_all_ways(m; max_degree=G.d)

        for e in new_es
            if basis !== nothing && !(out_orbit(e) in basis && in_orbit(e) in basis)
                continue
            end
            add_support_edge!(G, e)
        end
    end
    return G
end

# Add all monomial squares of endpoints of edges!
function support_extension_hybrid_squares!(G::OrbitGraph; support=supp(G), basis=nothing)
    seen = Set{MonomialOrbit}(support)
    todo = Queue{MonomialOrbit}()
    for m in support
        enqueue!(todo, m)
    end

    while !isempty(todo)
        m = dequeue!(todo)
        new_es = split_all_ways(m; max_degree=G.d)

        for e in new_es
            if basis !== nothing && !(out_orbit(e) in basis && in_orbit(e) in basis)
                continue
            end
            if add_support_edge!(G, e)
                m2_out = MonomialOrbit(2 .* out_orbit(e).exponents)
                m2_in = MonomialOrbit(2 .* in_orbit(e).exponents)
                for m2 in (m2_in, m2_out)
                    if !(m2 in seen)
                        push!(seen, m2)
                        enqueue!(todo, m2)
                    end
                end
            end
        end
    end
    return G
end

# constrained case
function support_extension_hybrid_squares!(Gs::Vector{OrbitGraph}, constraints; support=supp(Gs, constraints))
    seen = Set{MonomialOrbit}(support)
    todo = Queue{MonomialOrbit}()
    for m in support
        enqueue!(todo, m)
    end
    while !isempty(todo)
        m = dequeue!(todo)
        new_es = split_all_ways(m; max_degree=Gs[1].d)
        for e in new_es
            if add_support_edge!(Gs[1], e)
                m2_out = MonomialOrbit(2 .* out_orbit(e).exponents)
                m2_in = MonomialOrbit(2 .* in_orbit(e).exponents)
                for m2 in (m2_in, m2_out)
                    if !(m2 in seen)
                        push!(seen, m2)
                        enqueue!(todo, m2)
                    end
                end
            end
        end

        for (i, g) in enumerate(constraints)
            support_i = collect(MonomialOrbit, keys(g))

            l = length(m.exponents)
            for m_c in support_i
                lambda = m_c.exponents
                if length(lambda) > l
                    continue
                else
                    lambda = vcat(lambda, zeros(Int, l - length(lambda)))
                    for sigma_lambda in multiset_permutations(lambda, l)
                        if all(m.exponents .>= sigma_lambda)
                            remainder::Vector{Int} = m.exponents - sigma_lambda
                            new_es = split_all_ways(remainder; max_degree=Gs[i+1].d)
                            for e_raw in new_es
                                e = EdgeOrbit(e_raw)
                                if add_support_edge!(Gs[i+1], e)
                                    # m2_out = MonomialOrbit(2 .* e_raw[1, :] + sigma_lambda)
                                    # m2_in = MonomialOrbit(2 .* e_raw[2, :] + sigma_lambda)
                                    m2_out = MonomialOrbit(2 .* e_raw[1, :])
                                    m2_in = MonomialOrbit(2 .* e_raw[2, :])
                                    for m2 in (m2_in, m2_out)
                                        if !(m2 in seen)
                                            push!(seen, m2)
                                            enqueue!(todo, m2)
                                        end
                                    end
                                end
                            end
                        end
                    end
                end
            end
        end
    end
end
# constrained case
function support_extension!(Gs::Vector{OrbitGraph}, constraints; support=supp(Gs, constraints))
    # support extension for the objective function
    for orbit in support
        m::MonomialOrbit = orbit
        new_es = split_all_ways(m; max_degree=Gs[1].d)

        for e in new_es
            add_support_edge!(Gs[1], e)
        end

        for (i, g) in enumerate(constraints)
            support_i = collect(MonomialOrbit, keys(g))

            l = length(m.exponents)
            for m_c in support_i
                lambda = m_c.exponents
                if length(lambda) > l
                    continue
                else
                    lambda = vcat(lambda, zeros(Int, l - length(lambda)))
                    for sigma_lambda in multiset_permutations(lambda, l)
                        if all(m.exponents .>= sigma_lambda)
                            remainder::Vector{Int} = m.exponents - sigma_lambda
                            new_es = split_all_ways(MonomialOrbit(remainder); max_degree=Gs[i+1].d)
                            for e in new_es
                                add_support_edge!(Gs[i+1], e)
                            end
                        end
                    end
                end
            end
        end
    end
end

# make a complete graph out of the orbit graph
function make_complete!(G::OrbitGraph)
    for v in G.vertices
        make_complete!(v)
    end
    for i in 1:nv(G)
        for j in (i+1):nv(G)
            if G.orbit_adjacency[i, j] < G.upper_adjacency_bound[i, j]
                add_all_edges!(G, G.vertices[i], G.vertices[j])
            end
        end
    end
end
