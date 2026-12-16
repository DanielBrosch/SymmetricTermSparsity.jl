using SymmetricTermSparsity
using Test

@testset "Graph and clique construction" begin
    include("orbit_graph.jl")
    include("maximum_chordal.jl")
    include("finite_variables.jl")
    include("support_extension.jl")
    include("tsp_graphs.jl")
end
