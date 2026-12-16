# Based on implementation of YoungGroup in AbstractAlgebra.jl
using AbstractAlgebra: Perm

export YoungGroup

@inline function _initialize_c!(c, ns)
    c .= 1
    pos = 0
    for ni in ns[1:(end - 1)]
        pos += ni
        c[(pos + 1):end] .+= ni
    end
    return c
end

"""
    YoungGroup(ns::Vector{T}) where T

Return an iterator over arrays representing permutations in the young group of type ns of `1:sum(ns)`.
"""
struct YoungGroup{T<:Integer}
    all::BigInt
    n::Int
    ns::Vector{Int}
    c::Vector{Int}
    elts::Perm{T}

    function YoungGroup(ns::Vector{T}) where {T}
        n = sum(ns)
        return new{T}(
            prod(factorial, BigInt.(ns)),
            n,
            ns,
            _initialize_c!(ones(Int64, n), ns),
            Perm(collect(T, 1:n), false),
        )
    end
end

@inline Base.iterate(A::YoungGroup) = (
    _initialize_c!(A.c, A.ns); A.elts.d .= 1:(A.n); (A.elts, 1)
)

@inline function Base.iterate(A::YoungGroup{<:Integer}, count)
    count >= A.all && return nothing

    k = 0
    n = 1
    shift = 0

    @inbounds while true
        if A.c[n] < n
            k = ifelse(isodd(n - shift), shift + 1, A.c[n])
            A.elts[k], A.elts[n] = A.elts[n], A.elts[k]
            A.c[n] += 1
            return A.elts, count + 1
        else
            A.c[n] = shift + 1
            n += 1
            tmp = 0
            for ni in A.ns
                tmp += ni
                if tmp == n - 1
                    shift += ni
                elseif tmp > n
                    break
                end
            end
        end
    end
end

Base.eltype(::Type{YoungGroup{T}}) where {T<:Integer} = Perm{T}

Base.length(A::YoungGroup) = A.all

