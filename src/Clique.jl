export SymBrokenMonomialOrbit, Clique, determine_maximal_cliques, simplicial_to_clique

struct SymBrokenMonomialOrbit
    fix::Vector{Int}
    var::MonomialOrbit

    function SymBrokenMonomialOrbit(fix::Vector{Int}, var::Vector{Int})
        return new(fix, MonomialOrbit(var))
    end
    SymBrokenMonomialOrbit(fix::Vector{Int}, var::MonomialOrbit) = new(fix, var)
end

function Base.:(==)(v::SymBrokenMonomialOrbit, w::SymBrokenMonomialOrbit)
    return v.fix == w.fix && v.var == w.var
end

function Base.hash(v::SymBrokenMonomialOrbit, h::UInt)
    return hash(:SymBrokenMonomialOrbit, hash(v.fix, hash(v.var, h)))
end

function MonomialOrbit(m::SymBrokenMonomialOrbit)
    return MonomialOrbit(vcat(m.fix, m.var.exponents))
end

struct Clique
    no_sym_broken_positions::Int
    orbits::Vector{SymBrokenMonomialOrbit}
end

"""
    determine_maximal_cliques(G, order)

Return representatives of the maximal clique orbits of a chordal graph, using
the elimination order returned by `make_chordal!`. Each representative is a
set of monomial orbits under the stabilizer of that clique.
"""
function determine_maximal_cliques(G::OrbitGraph, PEO::Vector{Int})
    peo_pos = invperm(PEO)
    cliques = Set{SymBrokenMonomialOrbit}[]
    sizehint!(cliques, length(PEO))

    for v in PEO
        C = simplicial_to_clique(G, peo_pos, v)

        if !any(D -> issubset(C, D), cliques)
            push!(cliques, C)
        end
    end

    return collect(cliques)
end

function simplicial_to_clique(G::OrbitGraph, peo_pos::Vector{Int}, v::Int)
    vertex = G.vertices[v]

    fix = fixed_part(vertex)
    var = variable_part(vertex)

    pos_v = peo_pos[v]

    # Only inspect edges leaving v
    v_outer_edges = EdgeOrbit[]

    for e in G.edge_adjacency[G.vertices[v].monomial]
        w = G.vertex_index[in_orbit(e)]

        if peo_pos[w] > pos_v
            push!(v_outer_edges, e)
        end
    end

    res = Set{SymBrokenMonomialOrbit}()

    # if number_of_components(vertex, 3 * G.k) == 1
    if vertex.components == 1     # v and all its (in the PEO) remaining neighbors are complete => the clique is just all of them
        push!(res, SymBrokenMonomialOrbit(Int[], vertex.monomial))
        for e in v_outer_edges
            push!(res, SymBrokenMonomialOrbit(Int[], in_orbit(e)))
        end
    else        # general case
        start_monomial = SymBrokenMonomialOrbit(fix.exponents, var.exponents)
        push!(res, start_monomial)
        # First: Inner clique
        for e in vertex.edges_joint
            union!(res, monomial_neighbors(start_monomial, e, G.n))
        end
        # Now: Parts of the cliques reachable from v with outer edges
        for e in v_outer_edges
            union!(res, monomial_neighbors(start_monomial, e, G.n))
        end
    end

    return res
end

function Base.:*(m::SymBrokenMonomialOrbit, f::EdgeOrbit)::Set{SymBrokenMonomialOrbit}
    n0 = max(length(m.fix) + length(m.var), size(f.edge, 2))
    n = 2n0 - length(MonomialOrbit(m))
    return monomial_neighbors(m, f, n)
end

# Enumerate neighbors using only the zero positions available in n variables.
# In particular, a zero in the fixed part still consumes a variable position.
function monomial_neighbors(
    m::SymBrokenMonomialOrbit, f::EdgeOrbit, n::Int
)::Set{SymBrokenMonomialOrbit}
    m_full = MonomialOrbit(m)

    @assert m_full == out_orbit(f) """
        Cannot multiply monomial $m_full with edge with out orbit $(out_orbit(f)).
    """

    k = length(m.fix)
    nf = size(f.edge, 2)
    if max(k + length(m.var), nf) > n
        return Set{SymBrokenMonomialOrbit}()
    end

    # Largest exponent appearing in either row
    max_a = isempty(m.fix) ? 0 : maximum(m.fix)
    max_b = 0

    @inbounds for j in 1:nf
        max_a = max(max_a, f.edge[1, j])
        max_b = max(max_b, f.edge[2, j])
    end

    # counts[a+1, b+1] =
    # number of columns (a,b) available
    counts = zeros(Int, max_a + 1, max_b + 1)

    # Total multiplicities of second-row values that have
    # not yet been assigned to fixed positions
    remaining_b = zeros(Int, max_b + 1)

    @inbounds for j in 1:nf
        a = f.edge[1, j]
        b = f.edge[2, j]

        counts[a + 1, b + 1] += 1
        remaining_b[b + 1] += 1
    end

    # EdgeOrbit drops (0,0) columns, so add the necessary
    # implicit zero columns.
    n_zero_columns = n - nf
    counts[1, 1] += n_zero_columns
    remaining_b[1] += n_zero_columns

    fixed_out = Vector{Int}(undef, k)
    res = Set{SymBrokenMonomialOrbit}()

    function recurse(pos::Int)
        if pos > k
            # Everything that remains belongs to the variable orbit.
            # Zeros need not be included because MonomialOrbit removes them.
            var_out = Int[]
            sizehint!(var_out, n - k)

            # Build already in decreasing order
            @inbounds for b in max_b:-1:1
                for _ in 1:remaining_b[b + 1]
                    push!(var_out, b)
                end
            end

            push!(res, SymBrokenMonomialOrbit(copy(fixed_out), var_out))

            return nothing
        end

        # This fixed position has first-row exponent a
        a = m.fix[pos]
        row = a + 1

        # Only DISTINCT possible second-row values b are considered.
        @inbounds for b in 0:max_b
            c = counts[row, b + 1]

            c == 0 && continue

            # Assign b to this fixed position
            fixed_out[pos] = b
            counts[row, b + 1] = c - 1
            remaining_b[b + 1] -= 1

            recurse(pos + 1)

            # Restore state
            counts[row, b + 1] = c
            remaining_b[b + 1] += 1
        end
    end

    recurse(1)

    return res
end
