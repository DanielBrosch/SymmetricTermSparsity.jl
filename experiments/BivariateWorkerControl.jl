# Keep supervision in the parent process, independent of Julia GC and native solver calls.
using Serialization

function bivariate_memory_limits(; memory_limit_gb=8.0, memory_reserve_gb=6.0)
    isfinite(memory_limit_gb) && memory_limit_gb > 0 ||
        throw(ArgumentError("memory_limit_gb must be positive and finite."))
    isfinite(memory_reserve_gb) && memory_reserve_gb >= 0 ||
        throw(ArgumentError("memory_reserve_gb must be nonnegative and finite."))
    Sys.islinux() || error("The benchmark memory watchdog requires Linux /proc.")
    return (limit=memory_limit_gb * 2.0^30, reserve=memory_reserve_gb * 2.0^30)
end

function bivariate_available_memory()
    # MemAvailable includes reclaimable caches; MemFree alone would skip too early.
    for line in eachline("/proc/meminfo")
        startswith(line, "MemAvailable:") && return parse(Int, split(line)[2]) * 1024
    end
    error("Cannot read MemAvailable; refusing to run without the memory watchdog.")
end

function bivariate_worker_memory(process)
    process_exited(process) && return 0
    try
        path = "/proc/$(getpid(process))/status"
        used = 0
        for line in eachline(path)
            # Include native allocations and swapped-out pages, not just Julia's heap.
            if startswith(line, "VmRSS:") || startswith(line, "VmSwap:")
                used += parse(Int, split(line)[2]) * 1024
            end
        end
        return used
    catch err
        # The process can exit before getpid, or /proc can disappear before open.
        if (err isa SystemError && err.errnum == Base.Libc.ENOENT) ||
           (err isa Base.IOError && err.code == Base.UV_ESRCH)
            return 0
        end
        rethrow()
    end
end

function kill_bivariate_worker(worker)
    process_running(worker.process) && kill(worker.process, Base.SIGKILL)
    wait(worker.process)
end

function stop_bivariate_worker(worker)
    kill_bivariate_worker(worker)
    rm(worker.dir; recursive=true, force=true)
end

function wait_bivariate_worker(worker, checkpoint, time_limit; memory)
    started = time_ns()
    while true
        process_exited(worker.process) && return "ERROR"
        used = bivariate_worker_memory(worker.process)
        available = bivariate_available_memory()
        if used >= memory.limit || available <= memory.reserve
            kill_bivariate_worker(worker) # Release memory before formatting/logging anything.
            @warn "Skipping run: memory limit reached" worker_gib=round(used / 2.0^30; digits=2) available_gib=round(available / 2.0^30; digits=2)
            return "MEMORY_LIMIT"
        end
        isfile(checkpoint) && return "READY"
        if (time_ns() - started) / 1e9 >= time_limit
            kill_bivariate_worker(worker)
            return "TIME_LIMIT"
        end
        sleep(0.05)
    end
end

function start_bivariate_worker(N; memory=bivariate_memory_limits())
    if bivariate_available_memory() <= memory.reserve
        @warn "Skipping run: insufficient available RAM to start a worker."
        return nothing
    end
    dir = mktempdir()
    project = dirname(Base.active_project())
    script = joinpath(@__DIR__, "BivariateInstances2Worker.jl")
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$project $script $dir $N`
    worker = nothing
    println("Loading and warming benchmark worker…")
    try
        worker = (; dir, process=run(pipeline(cmd; stdout=devnull); wait=false))
        status = wait_bivariate_worker(worker, joinpath(dir, "ready"), 600; memory)
        if status == "MEMORY_LIMIT"
            stop_bivariate_worker(worker)
            return nothing
        end
        status == "READY" || error("Benchmark worker failed to initialize ($status).")
        return worker
    catch
        worker === nothing ? rm(dir; recursive=true, force=true) : stop_bivariate_worker(worker)
        rethrow()
    end
end

function timed_benchmark(worker, job, time_limit; rates=(Inf, Inf), memory=bivariate_memory_limits())
    request, result = joinpath(worker.dir, "request"), joinpath(worker.dir, "result")
    blockfile = joinpath(worker.dir, "blocks")
    rm(blockfile; force=true) # Never reuse a previous instance's block sizes.
    serialize(request * ".tmp", (job, time_limit, rates))
    started = time_ns()
    mv(request * ".tmp", request; force=true)
    status = wait_bivariate_worker(worker, result, time_limit; memory)
    if status == "READY"
        answer = deserialize(result)
        rm(result)
        return answer
    end
    wait(worker.process)
    blocks = isfile(blockfile) ? read(blockfile, String) : ""
    return (full_time=(time_ns() - started) / 1e9, blocksizes=blocks, status=status, bound=missing)
end
