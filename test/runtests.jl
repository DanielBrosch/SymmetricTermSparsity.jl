using SymmetricTermSparsity
using Test
using Aqua

@testset "SymmetricTermSparsity.jl" begin
    include("orbit_graph.jl")
    include("maximum_chordal.jl")
    include("finite_variables.jl")
    include("support_extension.jl")
    include("tsp_graphs.jl")
    include("relaxations.jl")
    include("sdp_assembly.jl")
    include("bivariate_worker_control.jl")

    @testset "Doctests" begin
        using Documenter
        DocMeta.setdocmeta!(
            SymmetricTermSparsity,
            :DocTestSetup,
            :(using SymmetricTermSparsity);
            recursive=true,
        )
        doctest(SymmetricTermSparsity)
    end

    @testset "Code quality (Aqua.jl)" begin
        Aqua.test_all(SymmetricTermSparsity)
    end

    # JET's findings depend on the Julia version. They were checked on Julia 1.11,
    # and later versions do not load JET.
    if VERSION < v"1.12"
        @testset "Code linting (JET.jl)" begin
            using JET
            JET.test_package(SymmetricTermSparsity; target_modules=(SymmetricTermSparsity,))
        end
    end
end
