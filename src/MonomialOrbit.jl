export MonomialOrbit, size_monomial_orbit

using Combinatorics

import Base.length

"""
    MonomialOrbit(exponents::Vector{Int})

Represent all monomials obtained by permuting the variable positions in an
exponent vector. Zeros are omitted and the remaining exponents are sorted in
decreasing order. The empty vector represents the constant monomial.

```jldoctest
julia> size_monomial_orbit(MonomialOrbit([1, 0, 2]), 4)
12
```
"""
struct MonomialOrbit
    exponents::Vector{Int}

    function MonomialOrbit(exponents::Vector{Int})
        return new(sort!(filter(!iszero, exponents); rev=true))
    end
end

function length(m::MonomialOrbit)
    return length(m.exponents)
end

function degree(m::MonomialOrbit)
    return sum(m.exponents)
end

function Base.:(==)(v::MonomialOrbit, w::MonomialOrbit)
    return v.exponents == w.exponents
end

function Base.:(+)(v::MonomialOrbit, w::MonomialOrbit)
    return MonomialOrbit(vcat(v.exponents, w.exponents))
end

function Base.hash(v::MonomialOrbit, h::UInt)
    return hash(:VertexOrbit, hash(v.exponents, h))
end

"""Return the number of distinct monomials in orbit `m` on `n` variables."""
function size_monomial_orbit(m::MonomialOrbit, n::T)::T where {T}

    # count the multiplicities eta_i of the exponents (Lemma 18)
    etas = vector_multiplicities(m.exponents)

    return binomial(n, length(m.exponents)) * multinomial(etas...)
end

function split_all_ways(v::Vector{Int}; max_degree::Int=sum(v))
    n = length(v)
    splits = Matrix{Int}[]
    lower, upper = max(0, sum(v) - max_degree), min(max_degree, sum(v))
    (lower > upper || any(<(0), v)) && return splits
    # For each possible choice of the first vector (from 0 to v[i] for each i)
    function helper(idx, a, first_degree, remaining)
        first_degree + remaining < lower && return nothing
        if idx > n
            b = v .- a
            push!(splits, vcat(a', b'))
            return nothing
        end
        for ai in 0:min(v[idx], upper - first_degree)
            a[idx] = ai
            helper(idx + 1, a, first_degree + ai, remaining - v[idx])
        end
    end
    helper(1, zeros(Int, n), 0, sum(v))
    return splits
end

function split_all_ways(m::MonomialOrbit; max_degree::Int=degree(m))
    v = m.exponents
    l = length(m)
    res = EdgeOrbit[]
    lower, upper = max(0, degree(m) - max_degree), min(max_degree, degree(m))
    (lower > upper || any(<(0), v)) && return res
    edge = zeros(Int, 2, l)
    permutation = collect(1:l)
    scratch = similar(edge)
    function helper(idx, first_degree, remaining)
        first_degree + remaining < lower && return nothing
        if idx > l
            push!(res, EdgeOrbit(edge, permutation, scratch))
            return nothing
        end
        # Equal product exponents have interchangeable columns.
        start = idx > 1 && v[idx] == v[idx - 1] ? edge[1, idx - 1] : 0
        for a in start:min(v[idx], upper - first_degree)
            edge[1, idx] = a
            edge[2, idx] = v[idx] - a
            helper(idx + 1, first_degree + a, remaining - v[idx])
        end
        return nothing
    end
    helper(1, 0, degree(m))
    return res
end
