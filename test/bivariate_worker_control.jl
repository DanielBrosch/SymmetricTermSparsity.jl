module BivariateWorkerControlTests
using Test
include(joinpath(@__DIR__, "..", "experiments", "BivariateWorkerControl.jl"))

# Real child processes exercise termination and the request/checkpoint protocol
# without loading a solver or putting the machine under memory pressure.
const TEST_WORKER = raw"""
using Serialization
dir = only(ARGS)
touch(joinpath(dir, "ready"))
while true
    request = joinpath(dir, "request")
    if isfile(request)
        job, _, _ = deserialize(request)
        rm(request)
        if job == :allocate
            write(joinpath(dir, "blocks"), "7x2;3x1")
            allocations = Vector{UInt8}[]
            for _ in 1:8
                push!(allocations, fill(UInt8(0x7f), 16 * 1024^2))
                sleep(0.1)
            end
            ccall(:sleep, Cuint, (Cuint,), 30)
        elseif job == :timeout
            ccall(:sleep, Cuint, (Cuint,), 30)
        elseif job == :crash
            exit(2)
        else
            answer = (full_time=0.1, blocksizes="2x1", status="OPTIMAL", bound=1.0)
            serialize(joinpath(dir, "result.tmp"), answer)
            mv(joinpath(dir, "result.tmp"), joinpath(dir, "result"))
        end
    end
    sleep(0.01)
end
"""

function with_test_worker(f)
    dir = mktempdir()
    cmd = `$(Base.julia_cmd()) --startup-file=no --history-file=no --threads=1 -e $TEST_WORKER $dir`
    worker = (; dir, process=run(pipeline(cmd; stdout=devnull); wait=false))
    try
        @test wait_bivariate_worker(worker, joinpath(dir, "ready"), 30;
                                    memory=(limit=2.0^30, reserve=0.0)) == "READY"
        f(worker)
    finally
        stop_bivariate_worker(worker)
        @test !isdir(dir)
        @test process_exited(worker.process)
    end
end

@testset "Bivariate worker memory watchdog" begin
    if Sys.islinux()
        @test bivariate_available_memory() > 0
        @test_throws ArgumentError bivariate_memory_limits(memory_limit_gb=0)
        @test_throws ArgumentError bivariate_memory_limits(memory_limit_gb=Inf)
        @test_throws ArgumentError bivariate_memory_limits(memory_reserve_gb=-1)
        @test_throws ArgumentError bivariate_memory_limits(memory_reserve_gb=NaN)

        # Low system headroom skips before creating a process. A tiny worker cap
        # also stops startup, which used to be outside all memory supervision.
        unavailable = (limit=2.0^30, reserve=2.0 * Sys.total_memory())
        @test start_bivariate_worker(1; memory=unavailable) === nothing
        @test start_bivariate_worker(1; memory=(limit=1.0, reserve=0.0)) === nothing

        with_test_worker() do worker
            @test timed_benchmark(worker, :ok, 15;
                                  memory=(limit=2.0^30, reserve=0.0)).status == "OPTIMAL"
            baseline = bivariate_worker_memory(worker.process)
            @test baseline > 0
            memory = (limit=baseline + 32 * 1024^2, reserve=0.0)
            answer = timed_benchmark(worker, :allocate, 15; memory)
            @test answer.status == "MEMORY_LIMIT"
            @test answer.blocksizes == "7x2;3x1"
            @test ismissing(answer.bound)
            @test answer.full_time < 15
            @test process_exited(worker.process)
            @test worker.process.termsignal == Base.SIGKILL
        end

        # Continue successfully with a new worker after the memory interruption.
        with_test_worker() do worker
            memory = (limit=2.0^30, reserve=0.0)
            for _ in 1:2
                answer = timed_benchmark(worker, :ok, 15; memory)
                @test answer.status == "OPTIMAL"
                @test answer.bound == 1.0
                @test process_running(worker.process)
                @test !isfile(joinpath(worker.dir, "result"))
            end
            write(joinpath(worker.dir, "blocks"), "stale")
            answer = timed_benchmark(worker, :timeout, 0.2; memory)
            @test answer.status == "TIME_LIMIT"
            @test answer.blocksizes == ""
            @test process_exited(worker.process)
        end

        with_test_worker() do worker
            answer = timed_benchmark(worker, :timeout, 15; memory=unavailable)
            @test answer.status == "MEMORY_LIMIT"
            @test process_exited(worker.process)
        end

        with_test_worker() do worker
            answer = timed_benchmark(worker, :crash, 15;
                                     memory=(limit=2.0^30, reserve=0.0))
            @test answer.status == "ERROR"
            @test ismissing(answer.bound)
        end
    else
        @test_throws ErrorException bivariate_memory_limits()
    end
end
end
