export EdgeOrbit, size_edge_orbit, cnt_edge_orbs, reverse

using LinearAlgebra, Combinatorics

@inline function column_isless(A::Matrix{Int}, i::Int, j::Int)
    a = A[1, i]
    b = A[1, j]
    return a < b || (a == b && A[2, i] < A[2, j])
end

function sort_column_indices!(permutation::Vector{Int}, A::Matrix{Int}, n::Int)
    @inbounds for i in 2:n
        column = permutation[i]
        j = i - 1

        while j >= 1 && column_isless(A, column, permutation[j])
            permutation[j + 1] = permutation[j]
            j -= 1
        end

        permutation[j + 1] = column
    end
end

"""
    EdgeOrbit(exponents::Matrix{Int})

Represent an orbit of ordered monomial pairs. The two rows contain the exponent
vectors of the endpoints. Simultaneous permutations of their columns give the
same edge orbit.
"""
struct EdgeOrbit
    edge::Matrix{Int}

    function EdgeOrbit(
        edge::Matrix{Int},
        permutation::Vector{Int}=collect(1:size(edge, 2)),
        tmp::Matrix{Int}=Matrix{Int}(undef, 2, size(edge, 2)),
    )
        @assert size(edge, 1) == 2

        n = size(edge, 2)
        if length(permutation) < n
            resize!(permutation, n)
        end

        # Collect nonzero columns directly.
        k = 0
        @inbounds for j in 1:n
            if edge[1, j] != 0 || edge[2, j] != 0
                k += 1
                permutation[k] = j
            end
        end

        sort_column_indices!(permutation, edge, k)

        canonical_edge = @view tmp[:, 1:k]
        @inbounds for new_j in 1:k
            old_j = permutation[new_j]
            canonical_edge[1, new_j] = edge[1, old_j]
            canonical_edge[2, new_j] = edge[2, old_j]
        end

        return new(canonical_edge)
    end
end

function Base.:(==)(v::EdgeOrbit, w::EdgeOrbit)
    return v.edge == w.edge
end

function Base.hash(v::EdgeOrbit, h::UInt)
    return hash(:EdgeOrbit, hash(v.edge, h))
end

function in_orbit(e::EdgeOrbit)::MonomialOrbit
    return MonomialOrbit(e.edge[2, :])
end

function out_orbit(e::EdgeOrbit)::MonomialOrbit
    return MonomialOrbit(e.edge[1, :])
end

function product_orbit(e::EdgeOrbit)::MonomialOrbit
    return MonomialOrbit(vec(sum(e.edge; dims=1)))
end

function Base.reverse(e::EdgeOrbit)::EdgeOrbit
    return EdgeOrbit(LinearAlgebra.reverse(e.edge; dims=1))
end

"""
    *(e::EdgeOrbit, f::EdgeOrbit)

Compose two edge orbits with the same middle monomial orbit. Return the set of
endpoint orbits obtained over all possible alignments of the middle variables.
"""
function Base.:*(e::EdgeOrbit, f::EdgeOrbit)::Set{EdgeOrbit}
    n = size(e.edge, 2) + size(f.edge, 2) - length(in_orbit(e))
    return edge_products(e, f, n)
end

# Compose paths using at most n variables, including the middle monomial.
# Filtering only the endpoint edge is insufficient: middle-only columns disappear.
function edge_products(e::EdgeOrbit, f::EdgeOrbit, n::Int)::Set{EdgeOrbit}
    middle_e = in_orbit(e)
    middle_f = out_orbit(f)

    @assert middle_e == middle_f """
    Cannot multiply edges with middle orbits $middle_e and $middle_f.
    """

    ne = size(e.edge, 2)
    nf = size(f.edge, 2)
    middle_length = length(middle_e.exponents)

    max(ne, nf) <= n || return Set{EdgeOrbit}()
    n = min(n, ne + nf - middle_length)

    e_mat = zeros(Int, 2, n)
    f_mat = zeros(Int, 2, n)

    @views e_mat[:, 1:ne] .= e.edge
    @views f_mat[:, 1:nf] .= f.edge

    # Group both matrices by their middle exponent.
    pe = sortperm(@view e_mat[2, :])
    pf = sortperm(@view f_mat[1, :])

    e_mat = e_mat[:, pe]
    f_mat = f_mat[:, pf]

    @assert e_mat[2, :] == f_mat[1, :]

    # Compute all distinct matchings separately for every middle exponent.
    block_options = Set{EdgeOrbit}[]

    first_index = 1

    while first_index <= n
        middle_value = e_mat[2, first_index]
        last_index = first_index

        while last_index < n &&
              e_mat[2, last_index + 1] == middle_value
            last_index += 1
        end

        block = first_index:last_index

        # Values a and c in paths a -> b -> c.
        a_values = sort!(collect(@view e_mat[1, block]))
        c_values = sort!(collect(@view f_mat[2, block]))

        a_multiplicities = vector_multiplicities(a_values)
        c_multiplicities = vector_multiplicities(c_values)

        a_labels = unique!(a_values)
        c_labels = unique!(c_values)

        matrices = all_assignments(
            a_multiplicities,
            c_multiplicities;
            color_labels=a_labels,
            box_labels=c_labels,
        )

        # Usually all_assignments is already unique, but different matrices
        # may become equal after zero columns are removed.
        options = Set{EdgeOrbit}()

        for matrix in matrices
            push!(options, EdgeOrbit(matrix))
        end

        push!(block_options, options)
        first_index = last_index + 1
    end

    # Combining smaller blocks first generally keeps intermediate sets smaller.
    sort!(block_options; by=length)

    partial_products = Set{EdgeOrbit}()
    push!(partial_products, EdgeOrbit(zeros(Int, 2, 0)))

    for options in block_options
        new_products = Set{EdgeOrbit}()

        for partial in partial_products
            for option in options
                combined = hcat(partial.edge, option.edge)
                push!(new_products, EdgeOrbit(combined))
            end
        end

        # Deduplicate immediately because the middle exponent b is forgotten
        # in the resulting EdgeOrbit.
        partial_products = new_products
    end

    return partial_products
end

# computes the size of one edge orbit (nr. of edges) for n variables
@memoize Dict function size_edge_orbit(e::EdgeOrbit, n::T)::T where {T<:Integer}
    @assert n >= size(e.edge, 2) "Need at least $(size(e.edge, 2)) variables for edge orbit $(e.edge), got $n."

    # "inflate" the edge orbit e to a matrix of size 2 x n by adding zero columns
    e_new = zeros(Int, 2, Int(n))
    e_new[:, 1:size(e.edge, 2)] .= e.edge

    # count the multiplicities nu_i of the columns of e (Lemma 19)
    nus = column_multiplicities(e_new)

    return multinomial(nus...)
end

"""Count joint edge orbits when there are enough variables for disjoint supports."""
function cnt_edge_orbs(m1::MonomialOrbit, m2::MonomialOrbit)::Int
    exps1 = m1.exponents
    exps2 = m2.exponents

    if isempty(exps1) || isempty(exps2)
        return 1
    end

    # A joint orbit is a contingency table for the two sets of exponents,
    # including zero exponents for disjoint positions.
    color_counts = push!(vector_multiplicities(exps1), length(exps2))
    capacities = push!(vector_multiplicities(exps2), length(exps1))
    return count_assignments(color_counts, capacities)
end
