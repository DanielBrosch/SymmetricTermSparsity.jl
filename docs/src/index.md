```@meta
CurrentModule = SymmetricTermSparsity
```

# Symmetric term sparsity

For a polynomial invariant under the symmetric group, a partition such as `[2, 1]` represents every monomial obtained by permuting the variables in `x₁²x₂`. Graph construction uses the support of this representation. When solving an SDP, coefficients are expressed in the monomial-mean basis used in the paper.

## Solving a problem in one call

`solve_relaxation` takes a polynomial and the number of variables and returns a lower bound on the minimum. It constructs the term-sparsity graphs, their chordal extensions, and the maximal cliques, and it solves the resulting relaxation. Install FlagSOS 0.2 and a JuMP-compatible SDP solver in the active environment. Loading FlagSOS enables the function. The default solver is MOSEK, which needs a license and a loaded MosekTools. The following example minimizes a quadratic objective on a ball in four variables and has lower bound −1.

```julia
using SymmetricTermSparsity, FlagSOS, MosekTools
constant = MonomialOrbit(Int[])
squares = MonomialOrbit([2])
p = Dict(squares => -1.0)
constraints = [Dict(constant => 1.0, squares => -1.0)]
result = solve_relaxation(p, 4; constraints)
result.bound
```

Here the constraint is `1 − (x₁² + ⋯ + x₄²)/4 ≥ 0`. Keywords select the relaxation and the solver.

- `level` is the relaxation order of the Lasserre hierarchy. Its default is the smallest order that the degrees of the objective and of the constraints allow.
- `sparse_level` is the sparse order of the term-sparsity hierarchy, with default 1. Each further order extends the support by the edges of the previous chordal extension and extends the graphs again.
- `strategy` selects the chordal extension. The default `"symmetry"` completes every orbit, so every clique keeps the full symmetry. The alternatives are `"sparsity"` and `"maximum"`.
- `optimizer` accepts any JuMP-compatible SDP optimizer, for example `optimizer=CSDP.Optimizer`.

The result is a named tuple. `result.bound` is the lower bound, and `result.status` is the termination status of the solver. `result.blocks` gives the PSD block sizes, and `result.seconds` measures the optimizer call. `result.model` and `result.jump` are the FlagSOS model and the JuMP result. `result.cliques` holds one clique family for the objective, followed by one for each constraint.

`term_sparsity_cliques` computes these clique families without solving. It takes the same keywords except `optimizer` and does not need FlagSOS.

```@example cliques
using SymmetricTermSparsity
p = Dict(MonomialOrbit([2]) => -1.0)
constraints = [Dict(MonomialOrbit(Int[]) => 1.0, MonomialOrbit([2]) => -1.0)]
families = term_sparsity_cliques(p, 4; constraints, sparse_level=2)
length.(families)
```

## Graphs and cliques

The individual steps remain available. Use `term_sparsity_graph` for a single objective or `term_sparsity_graphs` for a problem with symmetric polynomial inequalities. The following example constructs the first sparse relaxation of the preceding problem.

```@example relaxation
using SymmetricTermSparsity
constant = MonomialOrbit(Int[])
squares = MonomialOrbit([2])
p = Dict(squares => -1.0)
constraints = [Dict(constant => 1.0, squares => -1.0)]
graphs = term_sparsity_graphs(p, 4, constraints, 1)
families = map(graphs) do graph
    _, order = make_chordal!(graph; strategy="symmetry")
    determine_maximal_cliques(graph, order)
end
length(families)
```

The two entries in `families` describe the objective and localizing blocks. For a higher sparse order, call `support_extension!(graphs, constraints)`, compute a chordal extension of each graph again, and extract the new clique families.

The strategy `"maximum"` completes each connected component. The strategies `"symmetry"` and `"sparsity"` select elimination orbits heuristically. They break ties in the iteration order of hashed collections, which Julia does not keep fixed across versions. Block sizes and bounds of these two strategies can therefore change with the Julia version. Every result remains a valid lower bound.

With the strategy `"symmetry"`, `solve_relaxation` and `term_sparsity_cliques` call `make_complete!` on every vertex of a graph before `make_chordal!`, which gives every clique the full symmetry. The example above omits this step.

## Solving the relaxation

`solve_sdp` solves the sparse relaxation of given clique families, and `solve_sdp_dense` solves the dense relaxation. Both need FlagSOS to be loaded, and both take the solver in the keyword `optimizer`, which has no default. With CSDP installed, the preceding example has lower bound −1.

```julia
using FlagSOS, CSDP
bound, blocks, seconds, flagmodel, jump = solve_sdp(
    p, constraints, families; N=4, optimizer=CSDP.Optimizer,
)
dense = solve_sdp_dense(p, constraints, 1; N=4, optimizer=CSDP.Optimizer)
```

The keyword `N` is the number of variables. Its default `:limit` lets the number of variables tend to infinity. This limit is supported only for unconstrained problems whose cliques keep the full symmetry, so pass `N` in every other case.

`blocks` gives the PSD block sizes. The time in `seconds` measures the optimizer call. The JuMP model in `jump.model` exposes the termination and solution statuses. A run without a primal solution returns `NaN` for the bound. The relaxations become badly scaled as `N` grows, and a solver can then return an inaccurate bound. Check the termination status and compare with a smaller `N` when in doubt.

## API reference

```@autodocs
Modules = [SymmetricTermSparsity]
```
