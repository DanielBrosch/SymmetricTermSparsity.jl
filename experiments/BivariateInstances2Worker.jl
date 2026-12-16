# Separate process so the full wall-clock limit also covers Julia code and native solver calls.
using SymmetricTermSparsity, Combinatorics, Logging, Serialization
using FlagSOS, JuMP, MosekTools, Memoization
using SymmetricTermSparsity: degree, out_orbit, in_orbit, split_all_ways
using StatsBase: countmap
include(joinpath(@__DIR__, "BivariateWorkerControl.jl"))

struct SkipBivariateSolve <: Exception end

# Two cost proxies: matrix assembly and PSD block operations, including multiplicity.
function bivariate_block_work(blocks)
    entries, cubes = 0.0, 0.0
    for block in split(blocks, ';'; keepempty=false)
        size, count = parse.(Float64, split(block, 'x'))
        entries += count * size * (size + 1) / 2
        cubes += count * size^3
    end
    return entries, cubes
end

function record_bivariate_time!(rates, row)
    row.status == "OPTIMAL" && row.full_time > 0 && !ismissing(row.blocksizes) || return
    work = bivariate_block_work(row.blocksizes)
    all(>(0), work) || return
    rates[row.strategy] = min.(rates[row.strategy], row.full_time ./ work)
end

function benchmark(p, constraints, lvl, N, strategy;
                   blockfile=nothing, time_limit=Inf, rates=(Inf, Inf))
    Memoization.empty_all_caches!()
    GC.gc()
    result = nothing
    blocks = ""
    status = "ERROR"
    function record_blocks(sizes)
        counts = countmap(collect(sizes))
        blocks = join(("$(b)x$(counts[b])" for b in sort!(collect(keys(counts)); rev=true)), ";")
        if blockfile !== nothing
            write(blockfile * ".tmp", blocks)
            mv(blockfile * ".tmp", blockfile; force=true) # Publish a complete checkpoint.
        end
        # Deliberately optimistic: use the faster prediction and a fourfold margin.
        # No historical calibration means no predictive skip; the hard limit still applies.
        estimate = minimum(rates .* bivariate_block_work(blocks))
        isfinite(estimate) && estimate > 4 * time_limit && throw(SkipBivariateSolve())
    end
    quiet_display = TextDisplay(devnull)
    pushdisplay(quiet_display)
    elapsed = @elapsed try
        result = with_logger(NullLogger()) do
            redirect_stdout(devnull) do
                if strategy == "dense"
                    return solve_sdp_dense(p, constraints, lvl; N=N, optimizer=Mosek.Optimizer, on_blocks=record_blocks)
                end
                graphs = term_sparsity_graphs(p, N, constraints, lvl; squares=true)
                cliques = []
                for G in graphs
                    strategy == "symmetry" && make_complete!.(G.vertices)
                    _, peo = make_chordal!(G; strategy=strategy)
                    push!(cliques, determine_maximal_cliques(G, peo))
                end
                # First sparsity level: no subsequent support extensions.
                solve_sdp(p, constraints, cliques; N=N, optimizer=Mosek.Optimizer, on_blocks=record_blocks)
            end
        end
    catch err
        err isa InterruptException && rethrow()
        if err isa SkipBivariateSolve
            status = "SKIPPED_TIME_LIMIT"
        else
            @warn "Solve failed" strategy exception=err
        end
    finally
        popdisplay(quiet_display)
    end
    result === nothing && return (full_time=elapsed, blocksizes=blocks, status=status, bound=missing)
    bound, _, _, _, jm = result
    return (full_time=elapsed, blocksizes=blocks, status=string(termination_status(jm.model)),
            bound=isfinite(bound) ? bound : missing)
end

if abspath(PROGRAM_FILE) == @__FILE__
    dir, N = ARGS[1], parse(Int, ARGS[2])
    constraints = [Dict(MonomialOrbit([2]) => -N, MonomialOrbit(Int[]) => 1.0)] # unit ball
    warmup = Dict(MonomialOrbit([4]) => 1.0, MonomialOrbit([2, 1]) => 0.5)
    N == 1 && delete!(warmup, MonomialOrbit([2, 1]))
    for strategy in ("dense", "symmetry", "sparsity")
        benchmark(warmup, constraints, 2, N, strategy).status == "OPTIMAL" || error("Warmup failed.")
    end
    touch(joinpath(dir, "ready"))
    while true
        request = joinpath(dir, "request")
        if isfile(request)
            job, time_limit, rates = deserialize(request)
            rm(request)
            result = benchmark(job...; blockfile=joinpath(dir, "blocks"), time_limit, rates)
            serialize(joinpath(dir, "result.tmp"), result)
            mv(joinpath(dir, "result.tmp"), joinpath(dir, "result"); force=true)
        end
        sleep(0.01)
    end
end
