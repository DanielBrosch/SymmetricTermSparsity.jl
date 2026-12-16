export SingleOrbitGraph,
    add_edge!, make_chordal!, number_of_components, size_of_components, joint_edges
import Graphs.nv

mutable struct SingleOrbitGraph
    n::Int
    monomial::MonomialOrbit
    edges_fixed::Set{EdgeOrbit}
    edges_variable::Set{EdgeOrbit}
    edges_joint::Set{EdgeOrbit}
    exp_graph::ExponentGraph
    is_chordal::Bool
    components::Int

    function SingleOrbitGraph(m::MonomialOrbit, n::Int)
        return new(n,m, Set{EdgeOrbit}(), Set{EdgeOrbit}(), Set{EdgeOrbit}(), ExponentGraph(m), true, size_monomial_orbit(m, n))
    end
end

# With few unused positions, moves of different exponents can remain correlated.
# Keep the full edge relations until there are enough positions for the
# fixed/variable decomposition to describe connected components exactly.
uses_exact_inner_edges(G::SingleOrbitGraph) = G.n <= 2length(G.monomial)

function variable_part(G::SingleOrbitGraph)
    return variable_orbit(G.exp_graph)
end

function fixed_part(G::SingleOrbitGraph)
    return MonomialOrbit(
        filter(x -> !(x ∈ variable_part(G).exponents), G.monomial.exponents)
    )
end

function no_edge_orbits(G::SingleOrbitGraph)
    return length(G.edges_joint)
end

function add_edge!(G::SingleOrbitGraph, e::EdgeOrbit)
    if size(e.edge, 2) > G.n
        return G
    end
    @assert G.monomial == out_orbit(e) == in_orbit(e)

    if e in G.edges_joint
        return G
    end

    G.is_chordal = false

    if uses_exact_inner_edges(G)
        push!(G.edges_joint, e)
        push!(G.edges_joint, reverse(e))
        return G
    end

    var_orb2 = variable_orbit(G.exp_graph)
    add_edge!(G.exp_graph, e)
    var_orb1 = variable_orbit(G.exp_graph)

    var_exps1 = var_orb1.exponents
    # var_exps2 = var_orb2.exponents

    keep_inds = [i for i in axes(e.edge, 2) if all(x -> !(x ∈ var_exps1), e.edge[:, i])]
    e_fix = EdgeOrbit(e.edge[:, keep_inds])

    add_edge_fixed!(G, e_fix)

    if var_orb1 == var_orb2  # only fixed part changed
        return G
    end

    # variable part changed
    new_edges_fixed = Set{EdgeOrbit}()
    for f in G.edges_fixed
        keep_inds = [i for i in axes(f.edge, 2) if all(x -> !(x ∈ var_exps1), f.edge[:, i])]
        push!(new_edges_fixed, EdgeOrbit(f.edge[:, keep_inds]))
    end

    G.edges_fixed = new_edges_fixed

    # new_edges_variable = EdgeOrbit[] # update variable parts (should be improved!)
    m = length(var_exps1)
    # tmp = zeros(Int, 2, 2 * m)

    var_exps1_ext = zeros(Int, 2 * m)
    var_exps1_ext[1:m] .= var_exps1

    # tmp[1, 1:m] .= var_exps1
    # # tmp[2, (m + 1):end] .= var_exps1

    # p = collect(1:(2 * m))
    # tmp2 = collect(1:(2 * m))

    # G.edges_variable = new_edges_variable

    mults = vector_multiplicities(var_exps1_ext)
    labels = unique!(var_exps1_ext)

    G.edges_variable = Set{EdgeOrbit}(EdgeOrbit.(all_assignments(mults, mults; color_labels=labels, box_labels=labels)))

    return G
end

function add_edge_fixed!(G::SingleOrbitGraph, e::EdgeOrbit)
    @assert G.monomial == out_orbit(e) + variable_part(G) == in_orbit(e) + variable_part(G)
    if !(e ∈ G.edges_fixed)
        G.is_chordal = false
        push!(G.edges_fixed, e)
        er = reverse(e)
        if er != e
            push!(G.edges_fixed, er)
        end
    end

    return G
end

function add_edge_fixed!(G::SingleOrbitGraph, edges...)
    for e in edges
        add_edge_fixed!(G, e)
    end
    return G
end

function joint_edges(G::SingleOrbitGraph)
    if uses_exact_inner_edges(G)
        return G.edges_joint
    end

    res = Set{EdgeOrbit}()

    if length(G.edges_variable) == 0
        return Set(e for e in G.edges_fixed if size(e.edge, 2) <= G.n)
    end

    if length(G.edges_fixed) == 0
        return Set(e for e in G.edges_variable if size(e.edge, 2) <= G.n)
    end

    l = length(G.monomial)
    tmp1 = collect(1:(2*l))
    # tmp2 = collect(1:(2*l))
    new_e = zeros(Int, 2, 2*l)

    for e in G.edges_fixed
        for f in G.edges_variable
            size(e.edge, 2) + size(f.edge, 2) > G.n && continue
            new_e = hcat(e.edge, f.edge, zeros(Int, 2, 2*l - size(e.edge, 2) - size(f.edge, 2)))
            # push!(res, EdgeOrbit(new_e, tmp1, tmp2))
            push!(res, EdgeOrbit(new_e, tmp1))
        end
    end

    return res
end

# Adds all edges reachable by paths given by edges
function closure!(G::SingleOrbitGraph)
    if uses_exact_inner_edges(G)
        previous_size = -1
        while previous_size != length(G.edges_joint)
            previous_size = length(G.edges_joint)
            current_edges = collect(G.edges_joint)
            for e in current_edges, f in current_edges
                for ef in edge_products(e, f, G.n)
                    add_edge!(G, ef)
                end
            end
        end
        return G
    end

    last_size = 0
    while last_size != length(G.edges_fixed)
        last_size = length(G.edges_fixed)
        edges_fixed = collect(G.edges_fixed)  # just for iteration! (need something indexable)
        for (e, f) in combinations(edges_fixed, 2)
            for ef in e * f
                add_edge_fixed!(G, ef)
            end
        end
        for e in G.edges_fixed
            for ee in e * e
                add_edge_fixed!(G, ee)
            end
        end
    end

    return G
end

# make_orbit_chordal
function make_chordal!(G::SingleOrbitGraph)

    if G.is_chordal
        return G
    end

    closure!(G)

    G.is_chordal = true

    G.edges_joint = joint_edges(G)

    G.components = number_of_components(G)

    return G
end

# make SingleOrbitGraph complete
function make_complete!(G::SingleOrbitGraph)
    m = length(G.monomial)

    if uses_exact_inner_edges(G)
        exponents = vcat(G.monomial.exponents, zeros(Int, min(G.n, 2m) - m))
        multiplicities = vector_multiplicities(exponents)
        labels = unique!(exponents)
        G.edges_joint = Set(EdgeOrbit.(all_assignments(
            multiplicities,
            multiplicities;
            color_labels=labels,
            box_labels=labels,
        )))
        G.is_chordal = true
        G.components = 1
        return G
    end

    e_mat = zeros(Int, 2, 2 * m)
    e_mat[1, 1:m] .= G.monomial.exponents
    e_mat[2, (m + 1):end] .= G.monomial.exponents

    add_edge!(G, EdgeOrbit(e_mat))  # all exponents in the variable part

    G.is_chordal = true

    G.edges_joint = joint_edges(G)

    G.components = 1
    # G.components = number_of_components(G)

    return G
end

# computes the number of components (= cliques) in one chordal monomial orbit (Lemma 20)
function number_of_components(G::SingleOrbitGraph)
    n = G.n
    # check that the orbit is chordal and for all edge orbits the reversed edge orbit is also in the orbit
    @assert G.is_chordal "Monomial orbit $(G.monomial) is not chordal"
    edges = uses_exact_inner_edges(G) ? G.edges_joint : G.edges_fixed
    @assert all(e -> reverse(e) in edges, edges) "All reverse edge orbits must be added" # jnote: maybe add them here if necessary?

    fixed_orb = uses_exact_inner_edges(G) ? G.monomial : fixed_part(G)
    monomial_nr = BigInt(size_monomial_orbit(fixed_orb, n))

    total_edges = sum(edges; init=BigInt(0)) do e
        if e.edge[1, :] == e.edge[2, :] # self loop, not counted
            return BigInt(0)
        end
        return BigInt(size_edge_orbit(e, n))
    end

    count, remainder = divrem(monomial_nr^2, monomial_nr + total_edges)
    @assert iszero(remainder) "The completed monomial orbit must be a union of equal-sized cliques"
    return Int(count)
end

# computes the size of the cliques in a chordal monomial orbit (Lemma 20)
function size_of_components(G::SingleOrbitGraph, n::T)::T where {T}
    return size_monomial_orbit(G.monomial, n) / G.components
end
