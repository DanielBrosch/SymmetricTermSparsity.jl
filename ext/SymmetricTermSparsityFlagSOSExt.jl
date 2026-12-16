module SymmetricTermSparsityFlagSOSExt

using SymmetricTermSparsity
using SymmetricTermSparsity: degree
import SymmetricTermSparsity: solve_relaxation, solve_sdp, solve_sdp_dense
using Combinatorics: partitions, multiset_permutations
using FlagSOS
using JuMP
using SparseArrays: sparse

# Labeled flags and localizing constraints are supported only for a finite
# number of variables.
function require_supported_limit(N, constraints, Cliques)
    N === :limit || return nothing
    symmetric = all(isempty(m.fix) for cliques in Cliques for C in cliques for m in C)
    isempty(constraints) && symmetric && return nothing
    throw(ArgumentError(
        "N = :limit supports only unconstrained problems whose cliques keep the full " *
        "symmetry. Pass the number of variables as N.",
    ))
end

# These fields identify the basis vector of a Specht flag.
specht_key(sp) = (sp.F.F, sp.T, sp.freePos)
gram_model(sm::FlagSOS.LasserreModel) = sm
gram_model(sm::FlagSOS.QuadraticModule) = sm.baseModel

# Cliques can share isotypic blocks, and the block of one clique can be contained
# in the block of another. A smaller Gram block embeds into a larger one by padding
# with zeros, so only the maximal blocks are kept. This is valid only for the same
# representation and the same inequality multiplier.
function prune_sdp_blocks!(m)
    blocks = []
    for sm in m.subModels
        lm = gram_model(sm)
        multiplier = sm isa FlagSOS.LasserreModel ? nothing :
            (typeof(sm.inequality), sm.reservedVerts, Set(sm.inequality.coeff))
        for (mu, basis) in lm.basis
            push!(blocks, (lm=lm, mu=mu, group=(typeof(lm), multiplier, mu),
                           vectors=Set(specht_key.(basis))))
        end
    end
    sort!(blocks; by=b -> length(b.vectors), rev=true)
    kept = Dict()
    for b in blocks
        previous = get!(() -> [], kept, b.group)
        if any(v -> issubset(b.vectors, v), previous)
            delete!(b.lm.basis, b.mu)
        else
            push!(previous, b.vectors)
        end
    end
    filter!(sm -> !isempty(gram_model(sm).basis), m.subModels)
    return m
end

# Compute the Gram matrices of one model. `ids` and `products` are shared by all
# models of one assembly, so that a product of two basis vectors is computed once
# even when overlapping cliques and localizing bases contain it several times.
function compute_gram!(lm::FlagSOS.LasserreModel{T,N,D}, reserved, ids, products) where {T,N,D}
    empty!(lm.sdpData)
    for (mu, basis) in lm.basis
        indices = [get!(() -> length(ids) + 1, ids, specht_key(sp)) for sp in basis]
        entries = Dict{T,Tuple{Vector{Int},Vector{Int},Vector{D}}}()
        for i in eachindex(basis), j in i:length(basis)
            a, b = minmax(indices[i], indices[j])
            # The model type includes the flag type, N and the coefficient type.
            coefficients = get!(products, (typeof(lm), reserved, a, b)) do
                FlagSOS.multiplyPolytabsAndSymmetrize(
                    lm, basis[i], basis[j], -1, false, false, reserved)
            end
            for (flag, c) in coefficients
                rows, cols, values = get!(() -> (Int[], Int[], D[]), entries, flag)
                push!(rows, i)
                push!(cols, j)
                push!(values, c)
            end
        end
        # Build each sparse matrix once instead of inserting into CSC storage.
        for (flag, (rows, cols, values)) in entries
            data = get!(() -> valtype(typeof(lm.sdpData))(), lm.sdpData, flag)
            data[mu] = sparse(rows, cols, values, length(basis), length(basis))
        end
    end
end

# Apply the same localizing multiplier as FlagSOS, after sharing the Gram work.
function localize_sdp!(sm::FlagSOS.QuadraticModule{SymmetricFunction,U,B,N,D}) where {U,B,N,D}
    empty!(sm.sdpData)
    for (flag, data) in sm.baseModel.sdpData
        product = FlagSOS.glueFinite(N, flag, sm.inequality; base_model=sm.baseModel.parentModel)
        polynomial = FlagSOS.labelCanonically(FlagSOS.removeIsolated(
            FlagSOS.QuantumFlag{SymmetricFunction}(product)))
        for (monomial, c) in polynomial.coeff
            target = get!(() -> Dict(), sm.sdpData, monomial)
            for (mu, matrix) in data
                if haskey(target, mu)
                    target[mu] += c * matrix
                else
                    target[mu] = c * matrix
                end
            end
        end
    end
end

# Same matrices as `FlagSOS.computeSDP!`, with one cache per assembly.
function compute_sdp!(m::FlagModel{SymmetricFunction})
    ids, products = Dict(), Dict()
    for sm in m.subModels
        reserved = sm isa FlagSOS.LasserreModel ? 0 : sm.reservedVerts
        compute_gram!(gram_model(sm), reserved, ids, products)
        sm isa FlagSOS.QuadraticModule && localize_sdp!(sm)
    end
    return m
end

# Same model as `FlagSOS.buildJuMPModel`, without copying the accumulated
# expressions for every clique.
function build_sdp_model(m::FlagModel{SymmetricFunction})
    @assert m.objective !== nothing && !m.onlyFeasibility
    model = Model()
    set_string_names_on_creation(model, false)
    variables = Dict{SymmetricFunction,AffExpr}()
    blocks, constraints = [], []
    for sm in m.subModels
        jm = buildJuMPModel(sm, Dict(), model)
        mergewith!(add_to_expression!, variables, jm.variables)
        push!(blocks, jm.blocks)
        push!(constraints, jm.constraints)
    end
    objective = FlagSOS.labelCanonically(m.objective)
    all(pair -> iszero(pair.second) || haskey(variables, pair.first), objective.coeff) ||
        error("Not all objective monomials appear in the SDP.")
    t = @variable(model)
    equations = Dict(flag => @constraint(model,
        expression == get(objective.coeff, flag, 0) - (flag == one(flag) ? t : 0))
        for (flag, expression) in variables)
    push!(constraints, equations)
    @objective(model, Max, t)
    return (; model, variables, blocks, constraints, t)
end

function sym_broken_mon_to_sym_function(m::SymBrokenMonomialOrbit; N=:limit)
    k = length(m.fix)
    if N != :limit
        k + length(m.var) <= N || throw(ArgumentError(
            "Clique monomial needs $(k + length(m.var)) positions, but N=$N."
        ))
        # With every coordinate fixed the remaining symmetry group is trivial.
        # Leaving one coordinate unlabeled gives the same group and avoids
        # empty tableaux in the FlagSOS decomposition of fully labeled flags.
        if k > 0 && k == N
            k -= 1
        end
    end

    exponents = vcat(m.fix, m.var.exponents)
    if k == 0
        return SymmetricFunction(exponents)
    end

    return PartiallyLabeledFlag(SymmetricFunction(exponents); n=k)
end

# Write the monomial mean `m` in `N` variables as a combination of monomial
# means with `k` labeled positions. The coefficients sum to one.
function label_monomial(m::SymmetricFunction, N, k)
    exps = sort!(collect(values(m.exponents)); rev=true)
    orbit_size = size_monomial_orbit(MonomialOrbit(exps), big(N))
    exps = vcat(exps, zeros(Int, k))

    labeled_exps = multiset_permutations(exps, k)

    summands = SymmetricFunction[]
    coefficients = Float64[]

    for le in labeled_exps
        rem = multisetdiff(exps, le)
        v = vcat(le, rem)  # labeled exponents followed by the remaining ones
        v_trim = deepcopy(v[1:something(findlast(!iszero, v), 0)]) # trim zeros at the end
        if length(v_trim) <= k
            v_trim = vcat(v_trim, zeros(Int, k - length(v_trim)))
        end
        push!(summands, SymmetricFunction(v_trim))
        rem_orb = MonomialOrbit(rem)
        push!(
            coefficients,
            size_monomial_orbit(rem_orb, big(N - k)) / orbit_size,
        )
    end

    return summands, coefficients
end

function solve_sdp(p, cliques; N=:limit, optimizer, on_blocks=identity)
    return solve_sdp(p, [], [cliques]; N=N, optimizer=optimizer, on_blocks=on_blocks)
end

function solve_sdp(p, constraints, Cliques; N=:limit, optimizer, on_blocks=identity)
    require_supported_limit(N, constraints, Cliques)
    m = FlagModel{SymmetricFunction,N,Float64}()

    for (i, cliques) in enumerate(Cliques)
        for C in cliques
            flags = sym_broken_mon_to_sym_function.(C; N=N)

            if eltype(flags) == SymmetricFunction
                if i == 1
                    lm = addLasserreBlock!(m, 0)
                    for F in flags
                        addFlag!(lm, F)
                    end
                else
                    constraint = constraints[i - 1]
                    g = sum(
                        Float64(c) * SymmetricFunction(m.exponents) for (m, c) in constraint
                    )
                    lm = addInequality_Lasserre!(m, g, 0)
                    for F in flags
                        addFlag!(lm.baseModel, F)
                    end
                end
            else
                ks = [F.n for F in flags]
                @assert allequal(ks)
                k = ks[1]
                if i == 1
                    lm = addInequality_Lasserre!(
                        m,
                        1.0 * PartiallyLabeledFlag(SymmetricFunction(zeros(Int, k)); n=k),
                        0,
                    )
                else
                    constraint = constraints[i - 1]
                    g = 0.0
                    for (m, c) in constraint
                        summands_lab, coefs_lab = label_monomial(
                            SymmetricFunction(m.exponents), N, k
                        )
                        g += sum(
                            Float64(c * coef_lab) * PartiallyLabeledFlag(summand_lab; n=k)
                            for (summand_lab, coef_lab) in zip(summands_lab, coefs_lab)
                        )
                    end
                    lm = addInequality_Lasserre!(m, g, 0)
                end

                for F in flags
                    addFlag!(lm.baseModel, F)
                end
            end
        end
    end

    prune_sdp_blocks!(m)
    on_blocks(modelSize(m)) # Bases are complete; matrix entries are not needed for block sizes.
    compute_sdp!(m)

    m.objective = sum(Float64(c) * SymmetricFunction(orbit.exponents) for (orbit, c) in p)
    jm = build_sdp_model(m)
    set_optimizer(jm.model, optimizer)
    set_silent(jm.model)
    sdp_time = @elapsed optimize!(jm.model)

    bound = has_values(jm.model) ? objective_value(jm.model) : NaN
    return bound, modelSize(m), sdp_time, m, jm
end

# MOSEK is the default solver. Loading MosekTools makes it available.
function default_optimizer()
    mosek = Base.get_extension(SymmetricTermSparsity, :SymmetricTermSparsityMosekToolsExt)
    mosek === nothing && throw(ArgumentError(
        "The default solver is MOSEK, which needs MosekTools to be loaded. Run " *
        "`using MosekTools`, or pass another solver, for example `optimizer=CSDP.Optimizer`.",
    ))
    return mosek.Optimizer
end

function solve_relaxation(
    p,
    n::Int;
    constraints=[],
    level::Union{Nothing,Int}=nothing,
    sparse_level::Int=1,
    strategy::AbstractString="symmetry",
    optimizer=nothing,
)
    # Resolve the solver first, so that a missing one fails before any computation.
    solver = optimizer === nothing ? default_optimizer() : optimizer
    cliques = term_sparsity_cliques(p, n; constraints, level, sparse_level, strategy)
    bound, blocks, seconds, model, jump = solve_sdp(
        p, constraints, cliques; N=n, optimizer=solver,
    )
    status = termination_status(jump.model)
    status == OPTIMAL ||
        @warn "The solver stopped with status $status, so the bound can be inaccurate."
    return (; bound, blocks, seconds, model, jump, status, cliques)
end

function solve_sdp_dense(p; N=:limit, optimizer, homogeneous=false, on_blocks=identity)
    lvl = cld(maximum(degree, keys(p)), 2)
    return solve_sdp_dense(p, [], lvl; N, optimizer, homogeneous, on_blocks)
end

function solve_sdp_dense(p, constraints, lvl; N=:limit, optimizer, homogeneous=false, on_blocks=identity)
    degs = [Int(ceil(maximum(degree.(keys(p))) / 2))]
    degs = vcat(degs, [Int(ceil(maximum(degree.(keys(g))) / 2)) for g in constraints])
    min_lvl = maximum(degs)
    if lvl < min_lvl
        @warn "Level too small for the given polynomial and constraints. Consider increasing lvl to at least $min_lvl."
    end

    graph_n = N === :limit ? 2 * lvl : N
    Gs = Vector{OrbitGraph}(undef, length(constraints) + 1)

    if isempty(constraints) && homogeneous  # unconstrained homogeneous reduction
        monomials = Set(
            MonomialOrbit(collect(λ)) for λ in partitions(lvl) if N == :limit || length(λ) <= N
        )
        Gs[1] = OrbitGraph(monomials, graph_n)
    else
        Gs[1] = OrbitGraph(lvl, graph_n)   # graph for the objective
    end

    for j in 1:length(constraints)
        Gs[j + 1] = OrbitGraph(lvl - degs[j + 1], graph_n)
    end

    cliques = [[[SymBrokenMonomialOrbit(Int[], v.monomial) for v in G.vertices]] for G in Gs]
    return solve_sdp(p, constraints, cliques; N, optimizer, on_blocks)
end

end
