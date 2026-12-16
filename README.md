# SymmetricTermSparsity.jl

[![CI](https://github.com/DanielBrosch/SymmetricTermSparsity.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/DanielBrosch/SymmetricTermSparsity.jl/actions/workflows/CI.yml)
[Manual and API reference](https://www.danielbrosch.com/SymmetricTermSparsity.jl/)

SymmetricTermSparsity constructs term-sparsity graphs for polynomial optimization problems invariant under permutations of the variables. It represents monomials and edges by their orbits, computes symmetry-preserving chordal extensions, and extracts representatives of the maximal cliques. The optional FlagSOS integration builds and solves the corresponding semidefinite relaxations.

The package accompanies the preprint [*Symmetric Term Sparsity*](https://arxiv.org/abs/2612.15291) by Daniel Brosch and Johannes Schmucker.

## Installation

The package needs Julia 1.11 or later. It is not registered, so install it from its repository.

```julia
using Pkg
Pkg.add(url="https://github.com/DanielBrosch/SymmetricTermSparsity.jl")
```

This is enough to construct graphs, compute chordal extensions, and extract cliques. Solving a relaxation also needs FlagSOS and an SDP solver. The default solver is MOSEK, which needs a license and the package MosekTools.

```julia
Pkg.add("FlagSOS")
Pkg.add("MosekTools")
```

Any other SDP solver with a JuMP interface works as well, for example the open-source solver CSDP.

## Example

Consider the polynomial `2 + (x₁² + x₂² + x₃²)/3`. A dictionary key records the nonzero exponents of a monomial orbit. Its coefficient multiplies the mean over that orbit. The empty partition represents the constant.

```julia
using SymmetricTermSparsity, FlagSOS, MosekTools

p = Dict(MonomialOrbit(Int[]) => 2.0, MonomialOrbit([2]) => 1.0)
result = solve_relaxation(p, 3)
@assert isapprox(result.bound, 2.0; atol=1e-6)
```

`solve_relaxation` takes the polynomial and the number of variables. It constructs the term-sparsity graph, its chordal extension, and the maximal cliques, and it solves the resulting semidefinite relaxation. Loading FlagSOS enables this function, and loading MosekTools provides its default solver. The polynomial has minimum 2 at the origin.

Keywords select the relaxation and the solver.

| Keyword | Default | Meaning |
| --- | --- | --- |
| `constraints` | `[]` | symmetric polynomials `g` with `g ≥ 0` |
| `level` | smallest admissible order | relaxation order of the Lasserre hierarchy |
| `sparse_level` | `1` | sparse order of the term-sparsity hierarchy |
| `strategy` | `"symmetry"` | chordal extension, also `"sparsity"` or `"maximum"` |
| `optimizer` | MOSEK | any SDP solver with a JuMP interface |

The next call minimizes `−(x₁² + ⋯ + x₄²)/4` subject to `1 − (x₁² + ⋯ + x₄²)/4 ≥ 0`. It uses the second relaxation order, the second sparse order, and the solver CSDP. The minimum is −1.

```julia
using CSDP

q = Dict(MonomialOrbit([2]) => -1.0)
ball = Dict(MonomialOrbit(Int[]) => 1.0, MonomialOrbit([2]) => -1.0)
result = solve_relaxation(
    q, 4; constraints=[ball], level=2, sparse_level=2, optimizer=CSDP.Optimizer,
)
@assert isapprox(result.bound, -1.0; atol=1e-6)
```

The result also holds the solver status in `result.status`, the block sizes in `result.blocks`, and the cliques in `result.cliques`. `term_sparsity_cliques` returns these cliques without solving and without FlagSOS. The [manual](https://www.danielbrosch.com/SymmetricTermSparsity.jl/) describes the individual steps and the dense relaxation.

## Tests and benchmarks

Run the test suite from the package root. The tests use FlagSOS 0.2 and CSDP and require no MOSEK license.

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```

To build the manual locally, run the following commands in a clone of the repository and open `docs/build/index.html`.

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl
```

The structured-versus-random benchmark has its own environment and uses a licensed MOSEK installation. [Benchmark instructions and data provenance](experiments/README.md)

## Citation and license

If you use this package, please cite the preprint [arXiv:2612.15291](https://arxiv.org/abs/2612.15291).

```bibtex
@misc{BroschSchmucker2026,
  author        = {Brosch, Daniel and Schmucker, Johannes},
  title         = {Symmetric Term Sparsity},
  year          = {2026},
  eprint        = {2612.15291},
  archivePrefix = {arXiv},
  primaryClass  = {math.OC},
  url           = {https://arxiv.org/abs/2612.15291}
}
```

[CITATION.bib](CITATION.bib) holds this entry and one for the software. The software is distributed under the MIT license. [License](LICENSE)
