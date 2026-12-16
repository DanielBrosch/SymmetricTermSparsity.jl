module SymmetricTermSparsity

include("MonomialOrbit.jl")
include("utils.jl")
include("EdgeOrbit.jl")
include("ExponentGraph.jl")
include("SingleOrbitGraphJoint.jl")
include("OrbitGraph.jl")
include("YoungGroup.jl")
include("Clique.jl")
include("TSPGraphs.jl")

export solve_relaxation, solve_sdp, solve_sdp_dense

"""
    solve_relaxation(p, n; constraints=[], level=nothing, sparse_level=1,
                     strategy="symmetry", optimizer=nothing)

Compute a lower bound on the minimum of the symmetric polynomial `p` in `n`
variables, subject to `g ≥ 0` for every `g` in `constraints`. Polynomials are
dictionaries from monomial orbits to coefficients in the monomial-mean basis.
The function computes the clique families with [`term_sparsity_cliques`](@ref)
and solves the symmetry-reduced sparse relaxation with [`solve_sdp`](@ref).
Load `FlagSOS` to activate this method. It needs FlagSOS 0.2.

# Keywords
- `constraints`: symmetric polynomials that are constrained to be nonnegative.
- `level`: relaxation order of the Lasserre hierarchy. The default is the
  smallest order that the degrees of `p` and of the constraints allow.
- `sparse_level`: sparse order of the term-sparsity hierarchy, at least 1.
- `strategy`: chordal extension, one of `"symmetry"`, `"sparsity"`, and
  `"maximum"`, as described for [`term_sparsity_cliques`](@ref).
- `optimizer`: a JuMP-compatible semidefinite optimizer. The default is MOSEK,
  which needs `MosekTools` to be loaded.

Return a named tuple. Its fields `bound`, `blocks`, `seconds`, `model`, and
`jump` are the five entries that `solve_sdp` returns, in the same order. The
field `status` is the termination status of the solver, and `cliques` holds
the clique families of the relaxation.
"""
function solve_relaxation end

"""
    solve_sdp(p, cliques; N=:limit, optimizer, on_blocks=identity)
    solve_sdp(p, constraints, clique_families; N=:limit, optimizer, on_blocks=identity)

Build and solve the symmetry-reduced sparse relaxation with FlagSOS and a
JuMP-compatible semidefinite optimizer. Load `FlagSOS` to activate this method.
It needs FlagSOS 0.2.

Supply one clique family for the objective and one for each constraint.
`N` is the number of variables. The default `N = :limit` lets it tend to
infinity, which is supported only for unconstrained problems whose cliques
keep the full symmetry.

Return the bound, block sizes, solver time in seconds, FlagSOS model, and JuMP result.
"""
function solve_sdp end

"""
    solve_sdp_dense(p; N=:limit, optimizer, homogeneous=false, on_blocks=identity)
    solve_sdp_dense(p, constraints, lvl; N=:limit, optimizer, homogeneous=false, on_blocks=identity)

Solve the dense symmetry-reduced relaxation with FlagSOS. Inputs use the
same monomial-mean coefficients and the result has the same five entries as
`solve_sdp`. Load `FlagSOS` to activate this method. The requirements on
FlagSOS and on `N` are those of `solve_sdp`.
"""
function solve_sdp_dense end

end
