## Setup and helper functions
using SymmetricTermSparsity, Combinatorics, Random, CSV, DataFrames, Plots
using Printf: @sprintf

include(joinpath(@__DIR__, "BivariateInstances2Worker.jl"))

# Original four colors, plus a fifth from the same palette.
COLORS = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00"]
STRATEGIES = ("dense", "symmetry", "sparsity")

# Fix one placement of u, then place v's parts without replacement. Positions
# with equal u-exponents are interchangeable, so only their counts are needed.
# Each path's probability is its coefficient in the monomial-mean basis.
function mean_product(u, v, N)
    max(length(u), length(v)) <= N || error("Partition length exceeds N.")
    counts = countmap(u.exponents)
    counts[0] = N - length(u)
    exponents = sort!(collect(keys(counts)); rev=true)
    remaining = [counts[a] for a in exponents]
    sums = zeros(Int, length(v))
    result = Dict{MonomialOrbit,Float64}()
    function place(j, weight)
        if j > length(v)
            parts = copy(sums)
            for (a, count) in zip(exponents, remaining)
                a > 0 && append!(parts, fill(a, count))
            end
            m = MonomialOrbit(parts)
            result[m] = get(result, m, 0.0) + weight
            return
        end
        for i in eachindex(exponents)
            count = remaining[i]
            count == 0 && continue
            remaining[i] -= 1
            sums[j] = exponents[i] + v.exponents[j]
            place(j + 1, weight * count / (N - j + 1))
            remaining[i] += 1
        end
    end
    place(1, 1.0)
    return result
end

# Allow any subset of U, V, U², UV, V² that uses both variables and at least
# one quadratic term. Active terms must have degree ≤ d, with at least one
# of degree d. Positive coefficients prevent support cancellation.
function bivariate_catalog(d, N)
    generators = [[MonomialOrbit(p) for p in partitions(k) if length(p) <= N] for k in 1:d]
    squares = Dict(u => mean_product(u, u, N) for k in 1:(d ÷ 2) for u in generators[k])
    subsets = [findall(k -> !iszero(mask & (1 << (k - 1))), 1:5) for mask in 1:31]
    absent = Dict{MonomialOrbit,Float64}()
    catalog = Dict{Int,Vector{NamedTuple}}()
    for du in 1:d, dv in du:d
        degrees = (du, dv, 2du, du + dv, 2dv)
        choices = filter(subsets) do chosen
            maximum(degrees[k] for k in chosen) == d &&
                any(k -> k in (1, 3, 4), chosen) && # uses U
                any(k -> k in (2, 4, 5), chosen) && # uses V
                any(k -> k >= 3, chosen)           # nonlinear F
        end
        isempty(choices) && continue
        for (i, u) in enumerate(generators[du]), (j, v) in enumerate(generators[dv])
            du == dv && i >= j && continue # distinct partitions, unordered pairs
            terms = [Dict(u => 1.0), Dict(v => 1.0), get(squares, u, absent),
                     du + dv <= d ? mean_product(u, v, N) : absent, get(squares, v, absent)]
            for chosen in choices
                active = terms[chosen]
                t = length(union((keys(term) for term in active)...))
                push!(get!(catalog, t, NamedTuple[]), (terms=active,))
            end
        end
    end
    return catalog
end

function matched_pair(rng, templates, pool, d)
    p = Dict{MonomialOrbit,Float64}()
    for term in rand(rng, templates).terms
        weight = rand(rng, 1:10)
        for (m, c) in term
            p[m] = get(p, m, 0.0) + weight * c
        end
    end
    # Uniform support of the same size, conditional on having degree exactly d.
    support = pool[randperm(rng, length(pool))[1:length(p)]]
    while maximum(degree, support) != d
        support = pool[randperm(rng, length(pool))[1:length(p)]]
    end
    # Match coefficient scales as well as orbit density.
    ordered = sort!(collect(keys(p)); by=m -> (degree(m), Tuple(m.exponents)))
    random = Dict(zip(support, shuffle(rng, [p[m] for m in ordered])))
    @assert length(p) == length(random) && maximum(degree, keys(p)) == d
    return (structured=p, random=random)
end

function target_orbit_counts(available, total, densities)
    counts = [available[argmin(abs.(available ./ total .- density))] for density in densities]
    length(unique(counts)) == length(counts) || error(
        "Some targets map to the same attainable density. Choose more widely spaced targets. " *
        "Attainable densities: $(available ./ total)")
    return counts
end

# The substitution x = N^(1/4) y maps the unit ball in y onto the ball sum(xᵢ²) ≤ √N and
# multiplies the coefficient of an orbit of degree k by N^(k/4). Optimal values, relaxation
# bounds and term-sparsity graphs are the same for both forms of the problem.
unit_ball_scaling(p, N) = Dict(m => c * N^(degree(m) / 4) for (m, c) in p)

# Format only CSV output; calculations keep their full precision.
bivariate_csv_value(_, value) = value isa AbstractFloat ? @sprintf("%.4f", value) : value

# Normalize legacy files before appending, keeping every historical row.
function bivariate_history(output)
    isfile(output) && filesize(output) > 0 || return DataFrame()
    history = CSV.read(output, DataFrame)
    if !("bound" in names(history))
        history.bound = fill(missing, nrow(history))
    end
    select!(history, Not(:blocksizes), :blocksizes)
    mktemp(dirname(abspath(output))) do temporary, io
        CSV.write(io, history; transform=bivariate_csv_value)
        close(io)
        mv(temporary, output; force=true)
    end
    return history
end

function plot_profiles(df, output; logscale=false)
    included_statuses = ("OPTIMAL", "SLOW_PROGRESS")
    for strategy in STRATEGIES[2:end]
        # Leave room for the axis labels when exporting to SVG.
        fig = plot(; xlabel="Fraction of instances (sorted)",
                   ylabel="Full runtime / corresponding dense runtime", title="$strategy promotion",
                   yscale=logscale ? :log10 : :identity,
                   legend=:outerright, size=(950, 480),
                   margin=5Plots.mm, left_margin=8Plots.mm, bottom_margin=7Plots.mm)
        for (j, density) in enumerate(sort(unique(df.density)))
            for kind in ("structured", "random")
                kind in df.kind || continue
                subset = df[(df.density .== density) .& (df.kind .== kind), :]
                sparse = sort(subset[subset.strategy .== strategy, :], :instance)
                dense = sort(subset[subset.strategy .== "dense", :], :instance)
                # Other statuses remain in the sample count, with no plotted ratio.
                ratios = [s.status in included_statuses && b.status in included_statuses ?
                          s.full_time / b.full_time : NaN
                          for (s, b) in zip(eachrow(sparse), eachrow(dense))]
                plot!(fig, (1:length(ratios)) ./ length(ratios), sort(ratios);
                      color=COLORS[j], linestyle=kind == "structured" ? :solid : :dash,
                      label=kind == "structured" ? "ρ = $(round(density; digits=4))" : "")
            end
        end
        plot!(fig, [NaN]; color=:black, label="structured", linestyle=:solid)
        plot!(fig, [NaN]; color=:black, label="random", linestyle=:dash)
        hline!(fig, [1.0]; color=:gray, linestyle=:dot, label="ratio = 1")
        savefig(fig, splitext(output)[1] * "_$(strategy).svg")
    end
end

"""
    run_bivariate_instances(; d=12, N=30, nr_instances=100,
                             densities=[0.02, 0.05, 0.10, 0.15, 0.20], time_limit=60,
                             memory_limit_gb=8.0, memory_reserve_gb=6.0,
                             seed=2026, kinds=("structured", "random"),
                             pl=false, logscale=false)

Map each target to the nearest attainable density, then sample partition pairs
and sparse quadratic F with replacement within each count. Both generators
remain active; forms such as U²+V and UV are included alongside U²+UV+V².
Each structured polynomial is paired with a random polynomial of the same degree,
support size and coefficients. `kinds` selects which of the two are solved; the
instances do not depend on it.
The polynomials are minimized over the unit ball sum(xᵢ²) ≤ 1. The generated
coefficients refer to the ball sum(xᵢ²) ≤ √N and are rescaled by `unit_ball_scaling`.
Density = nonzero orbits / all nonconstant orbits
of degree ≤ d in N variables (the convention of BivariateInstances.jl).
CSV: one row per solve, with decimal values formatted to four places;
blocksizes is the last column and stores size x multiplicity. The bound column
stores the returned objective value (blank if unavailable). Both polynomials
get their own dense baseline. The limit covers graph construction, model building
and optimization; worker startup and warmup are excluded. Timeouts have status
TIME_LIMIT and retain block sizes if the bases were built before the timeout;
they are excluded from the plotted ratios. Plots include OPTIMAL and SLOW_PROGRESS
results for both the sparse method and its dense baseline.
On Linux, the parent checks worker memory every 0.05 seconds, including startup
and warmup. A worker using at least memory_limit_gb GiB (RAM plus swap), or system
available RAM falling to memory_reserve_gb GiB, triggers MEMORY_LIMIT. The worker
is killed, its block sizes are retained if available, and the next solve gets a
fresh worker. If available RAM is already too low, skip without starting a worker.
These are sampled safeguards, not an OS-enforced hard memory cap. The catalogue
is built in the parent and is not covered by the worker memory limit.
Set pl=true to save plots, and logscale=true for a logarithmic runtime-ratio axis.
After building the bases, skip matrix assembly and optimization only when both
block-cost estimates exceed four times the limit. Estimates use the fastest
OPTIMAL runs for the same strategy and N, at degrees no higher than d. Without
such history, attempt the solve normally. This is a heuristic, not a runtime guarantee.
Skipped runs have status SKIPPED_TIME_LIMIT, their block sizes, and a blank bound.
Results are appended to the output CSV after every solve, preserving earlier runs.
Older rows receive a blank bound; the returned DataFrame contains only the new run.
"""
function run_bivariate_instances(; d=12, N=30, nr_instances=100,
                                densities=[0.02, 0.05, 0.10, 0.15, 0.20], time_limit=60,
                                memory_limit_gb=8.0, memory_reserve_gb=6.0,
                                seed=2026, kinds=("structured", "random"),
                                pl=false, logscale=false,
                                output=joinpath(@__DIR__, "bivariate_instances2.csv"))
    iseven(d) && d >= 4 && N > 0 && nr_instances > 0 || error("Use even d ≥ 4, N > 0, instances > 0.")
    1 <= length(densities) <= length(COLORS) && all(x -> isfinite(x) && 0 < x <= 1, densities) ||
        error("Choose between 1 and 5 target densities in (0, 1].")
    isfinite(time_limit) && time_limit > 0 || error("time_limit must be positive and finite.")
    !isempty(kinds) && allunique(kinds) && all(in(("structured", "random")), kinds) ||
        error("kinds must be a nonempty selection of \"structured\" and \"random\".")
    memory = bivariate_memory_limits(; memory_limit_gb, memory_reserve_gb)
    println("Memory watchdog: worker limit $memory_limit_gb GiB; system reserve $memory_reserve_gb GiB.")
    rates = Dict(strategy => (Inf, Inf) for strategy in STRATEGIES)
    for row in eachrow(bivariate_history(output))
        row.variables == N && row.degree <= d && haskey(rates, row.strategy) || continue
        record_bivariate_time!(rates, row)
    end
    println("Building partition-pair catalogue for degree $d…")
    catalog_time = @elapsed catalog = bivariate_catalog(d, N)
    println("Catalogue ready in $(round(catalog_time; digits=2)) seconds.")
    available = sort!(collect(keys(catalog)))
    pool = [MonomialOrbit(p) for k in 1:d for p in partitions(k) if length(p) <= N]
    counts = target_orbit_counts(available, length(pool), densities)
    println("Target densities: $densities; actual densities: $(counts ./ length(pool))")
    g1 = Dict(MonomialOrbit([2]) => -N, MonomialOrbit(Int[]) => 1.0) # 1 - sum(xᵢ²) ≥ 0
    constraints = [g1]
    rows = NamedTuple[]
    mkpath(dirname(abspath(output)))
    worker = nothing
    try
        for (j, t) in enumerate(counts), i in 1:nr_instances
            instance_seed = seed + (j - 1) * nr_instances + i
            rng = Xoshiro(instance_seed)
            pair = matched_pair(rng, catalog[t], pool, d)
            @assert length(pair.structured) == length(pair.random) == t
            # Vary solve order to avoid consistently favoring one method.
            jobs = shuffle(rng, [(kind, strategy) for kind in kinds for strategy in STRATEGIES])
            for (kind, strategy) in jobs
                println("Starting $kind/$strategy (density $j/$(length(densities)), instance $i/$nr_instances)…")
                worker === nothing && (worker = start_bivariate_worker(N; memory))
                if worker === nothing
                    result = (full_time=0.0, blocksizes="", status="MEMORY_LIMIT", bound=missing)
                else
                    job = (unit_ball_scaling(getproperty(pair, Symbol(kind)), N), constraints, d ÷ 2, N, strategy)
                    result = timed_benchmark(worker, job, time_limit; rates=rates[strategy], memory)
                    if process_exited(worker.process)
                        stop_bivariate_worker(worker)
                        worker = nothing
                    end
                end
                row = (; instance=i, target_density=densities[j], density=t / length(pool), degree=d, variables=N,
                       seed=instance_seed, kind, strategy, full_time=result.full_time,
                       status=result.status, bound=result.bound, blocksizes=result.blocksizes)
                push!(rows, row)
                CSV.write(output, [row]; append=isfile(output) && filesize(output) > 0,
                          transform=bivariate_csv_value)
                record_bivariate_time!(rates, row)
                println("density $j/$(length(densities)), instance $i/$nr_instances, $kind/$strategy: $(result.status)")
            end
        end
    finally
        worker === nothing || stop_bivariate_worker(worker)
    end
    df = DataFrame(rows)
    if pl
        plot_profiles(df, output; logscale)
    end
    return df
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_bivariate_instances(; d=14, N=30, nr_instances=1, densities=[0.003, 0.005, 0.01, 0.05],
                            time_limit=60, seed=2026)
end
