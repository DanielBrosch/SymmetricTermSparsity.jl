export in_symconvex_hull, newton_basis_orbits, drop_zero_columns, column_multiplicities, vector_multiplicities, count_assignments, all_assignments, monomial_product_support, multisetdiff

using JuMP, MathOptInterface
import HiGHS
using Combinatorics, Memoization

function drop_zero_columns(A::AbstractMatrix)::AbstractMatrix
    # keep = Int[]
    n = size(A, 2)
    keep = falses(n)
    for j in 1:n
        if !all(iszero, @view A[:, j])
            # push!(keep, j)
            keep[j] = true
        end
    end

    if all(keep)
        return A
    end

    return @view A[:, keep]
end

# computes column multiplicities of a matrix (in decreasing order)
function column_multiplicities(A::AbstractMatrix)

    return BigInt[BigInt(count(x->x==col, eachcol(A))) for col in unique(eachcol(A))]

end

# computes the multiplicities of a sorted integer vector
function vector_multiplicities(v::Vector{Int})
    isempty(v) && return Int[]
    @assert v == sort(v; rev=true) || v == sort(v) "$v must be sorted"
    etas = Int[]
    cnt = 1
    for i in 2:length(v)
        if v[i] == v[i - 1]
            cnt += 1
        else
            push!(etas, cnt)
            cnt = 1
        end
    end
    push!(etas, cnt)

    return etas
end

function multisetdiff(v, remove)
    counts = Dict{eltype(v),Int}()
    for x in remove
        counts[x] = get(counts, x, 0) + 1
    end

    [x for x in v if get(counts, x, 0) == 0 || (counts[x] -= 1; false)]
end

# helper function for symmetric Newton polytope

"""
Check if x is in the convex hull of all permutations of the given base vectors.
 - bases: Vector{Vector{Float64}} of length m, each of length n
 - x: Vector{Float64} of length n
Returns true if feasible (x in the symmetric convex hull), false otherwise.
"""
function in_symconvex_hull(bases::Vector{Vector{Float64}}, x::Vector{<:Real})::Bool
    m = length(bases)
    n = length(x)
    # basic checks
    for b in 1:m
        @assert length(bases[b]) == n "All bases must have same dimension n"
    end

    model = Model(HiGHS.Optimizer)
    set_silent(model)

    # λ[b] weights (outer convex combination)
    @variable(model, λ[1:m] >= 0)

    # Z[b,j,c] = λ[b] * M_b[j,c], nonnegative
    @variable(model, Z[1:m, 1:n, 1:n] >= 0)

    # row-sum constraint for each b,j: sum_c Z[b,j,c] == λ[b]
    for b in 1:m, j in 1:n
        @constraint(model, sum(Z[b, j, c] for c in 1:n) == λ[b])
    end

    # col-sum constraint for each b,c: sum_j Z[b,j,c] == λ[b]
    for b in 1:m, c in 1:n
        @constraint(model, sum(Z[b, j, c] for j in 1:n) == λ[b])
    end

    # mixture reproduces x: for each coordinate j
    for j in 1:n
        @constraint(model,
            sum( Z[b, j, c] * bases[b][c] for b in 1:m, c in 1:n ) == x[j]
        )
    end

    # convex mixture weights sum to 1
    @constraint(model, sum(λ) == 1)

    @objective(model, Min, 0.0)
    optimize!(model)

    return termination_status(model) == MathOptInterface.OPTIMAL &&
           primal_status(model) == MathOptInterface.FEASIBLE_POINT
end

"""
    newton_basis_orbits(support, lvl, n)

Return all monomial orbits β of degree ≤ lvl satisfying

    2β ∈ Newt(support),

where `support` contains orbit representatives of an Sₙ-symmetric polynomial.
"""
function newton_basis_orbits(
    support::AbstractVector{MonomialOrbit},
    lvl::Int,
    n::Int;
    homogeneous::Bool = false,
)
    max_support_length =
        isempty(support) ? 0 : maximum(length(m) for m in support)

    # Once n is large enough, Newton membership stabilizes.
    n_eff = min(n, max(max_support_length, lvl))

    bases = [
        vcat(
            Float64.(m.exponents),
            zeros(Float64, n_eff - length(m)),
        )
        for m in support
    ]

    B = Set{MonomialOrbit}()

    if !homogeneous
        # In our nonhomogeneous POP formulation 0 is in the support.
        push!(B, MonomialOrbit(Int[]))
        degrees = 1:lvl
    else
        # A homogeneous SOS of degree 2*lvl only needs degree-lvl
        # monomials.
        degrees = lvl:lvl
    end

    for d in degrees
        for λ in partitions(d)
            length(λ) <= n_eff || continue

            β = MonomialOrbit(collect(λ))

            βpad = vcat(
                Float64.(β.exponents),
                zeros(Float64, n_eff - length(β)),
            )

            if in_symconvex_hull(bases, 2 .* βpad)
                push!(B, β)
            end
        end
    end

    return B
end

# helper function to determine the support for the constrained case

function monomial_product_support(α::Vector{Int}, β::Vector{Int})
    ℓ = length(α) + length(β)
    ℓ == 0 && return [Int[]]

    αpad = sort!(vcat(α, zeros(Int, ℓ - length(α))); rev=true)
    βpad = sort!(vcat(β, zeros(Int, ℓ - length(β))); rev=true)
    αcounts = vector_multiplicities(αpad)
    βcounts = vector_multiplicities(βpad)

    supports = Set{Vector{Int}}()

    # Only relative pairings of exponent multiplicities affect the product orbit.
    foreach_assignment(αcounts, βcounts;
        color_labels=unique!(αpad), box_labels=unique!(βpad),
    ) do assignment
        γ = vec(sum(assignment; dims=1))
        push!(supports, sort!(filter!(!iszero, γ); rev=true))
    end

    return collect(supports)
end

"""
    foreach_assignment(f, n_vec, caps; color_labels, box_labels)

Call `f(M)` for every assignment matrix `M`.

The assignment is generated by enumerating all nonnegative integer
contingency tables with row sums `n_vec` and column sums `caps`.
"""
function foreach_assignment(
    emit::F,
    n_vec::Vector{Int},
    caps::Vector{Int};
    color_labels::Vector{Int}=collect(1:length(n_vec)),
    box_labels::Vector{Int}=collect(1:length(caps)),
) where {F}

    r = length(n_vec)
    m = length(caps)

    @assert sum(n_vec) == sum(caps) "Totals must match"
    @assert length(color_labels) == r "color_labels length mismatch"
    @assert length(box_labels) == m "box_labels length mismatch"
    @assert all(>=(0), n_vec)
    @assert all(>=(0), caps)

    total = sum(n_vec)

    if total == 0
        emit(Matrix{Int}(undef, 2, 0))
        return nothing
    end

    @assert r > 0 && m > 0

    # Current contingency table.
    table = zeros(Int, r, m)

    # Remaining capacity of every box.
    remaining = copy(caps)

    # Compute the canonical order of the output pairs once.
    #
    # Each tuple contains:
    # (color label, box label, row index, column index)
    ordered_pairs = NTuple{4,Int}[]
    sizehint!(ordered_pairs, r * m)

    for i in 1:r
        for j in 1:m
            push!(
                ordered_pairs,
                (color_labels[i], box_labels[j], i, j),
            )
        end
    end

    sort!(ordered_pairs)

    function emit_current!()
        result = Matrix{Int}(undef, 2, total)
        position = 1

        @inbounds for (color_label, box_label, i, j) in ordered_pairs
            multiplicity = table[i, j]

            for _ in 1:multiplicity
                result[1, position] = color_label
                result[2, position] = box_label
                position += 1
            end
        end

        emit(result)
        return nothing
    end

    function rec(i::Int, j::Int, row_remaining::Int)
        # The last row is completely determined by the remaining
        # column capacities.
        if i == r
            total_remaining = 0

            @inbounds for k in 1:m
                total_remaining += remaining[k]
            end

            total_remaining == row_remaining || return

            @inbounds for k in 1:m
                table[i, k] = remaining[k]
            end

            emit_current!()
            return
        end

        # The last entry of the current row is forced.
        if j == m
            take = row_remaining

            if take <= remaining[j]
                table[i, j] = take
                remaining[j] -= take

                rec(i + 1, 1, n_vec[i + 1])

                remaining[j] += take
            end

            return
        end

        # The current row must fit into columns j:m. Hence some balls
        # may be forced into the current column.
        later_capacity = 0

        @inbounds for k in (j + 1):m
            later_capacity += remaining[k]
        end

        min_take = max(0, row_remaining - later_capacity)
        max_take = min(row_remaining, remaining[j])

        @inbounds for take in min_take:max_take
            table[i, j] = take
            remaining[j] -= take

            rec(i, j + 1, row_remaining - take)

            remaining[j] += take
        end

        return
    end

    rec(1, 1, n_vec[1])
    return nothing
end

function all_assignments(
    n_vec::Vector{Int},
    caps::Vector{Int};
    color_labels::Vector{Int}=collect(1:length(n_vec)),
    box_labels::Vector{Int}=collect(1:length(caps)),
)
    results = Matrix{Int}[]

    foreach_assignment(
        n_vec,
        caps;
        color_labels=color_labels,
        box_labels=box_labels,
    ) do assignment
        push!(results, assignment)
    end

    return results
end

function count_assignments(
    n_vec::Vector{Int},
    caps::Vector{Int},
)::BigInt
    @assert sum(n_vec) == sum(caps) "Totals must match"

    return _count_assignments(Tuple(n_vec), Tuple(caps))
end

function _count_assignments(
    row_sums::NTuple{R,Int},
    initial_caps::NTuple{M,Int},
)::BigInt where {R,M}

    if R == 0 || M == 0
        return BigInt(1)
    end

    memo = Dict{Tuple{Int,NTuple{M,Int}},BigInt}()

    function count_from_row(
        i::Int,
        remaining::NTuple{M,Int},
    )::BigInt
        # The last row is forced.
        if i == R
            return BigInt(sum(remaining) == row_sums[i])
        end

        key = (i, remaining)

        if haskey(memo, key)
            return memo[key]
        end

        value = distribute_row(
            i,
            1,
            row_sums[i],
            remaining,
        )

        memo[key] = value
        return value
    end

    function distribute_row(
        i::Int,
        j::Int,
        row_remaining::Int,
        remaining::NTuple{M,Int},
    )::BigInt
        # Last column is forced.
        if j == M
            take = row_remaining

            take <= remaining[j] || return BigInt(0)

            new_remaining = Base.setindex(
                remaining,
                remaining[j] - take,
                j,
            )

            return count_from_row(i + 1, new_remaining)
        end

        later_capacity = 0

        @inbounds for k in (j + 1):M
            later_capacity += remaining[k]
        end

        min_take = max(0, row_remaining - later_capacity)
        max_take = min(row_remaining, remaining[j])

        result = BigInt(0)

        for take in min_take:max_take
            new_remaining = Base.setindex(
                remaining,
                remaining[j] - take,
                j,
            )

            result += distribute_row(
                i,
                j + 1,
                row_remaining - take,
                new_remaining,
            )
        end

        return result
    end

    return count_from_row(1, initial_caps)
end
