# Structured and random bivariate benchmarks

The driver `BivariateInstances2.jl` is the benchmark behind Section 6 of the paper. It minimizes symmetric polynomials over the unit ball and compares three strategies: the dense relaxation with symmetry reduction (`dense`), and the sparse relaxation with the symmetry-promoting (`symmetry`) or the sparsity-promoting (`sparsity`) choice of orbits. It pairs each structured polynomial with a random polynomial of the same degree, support size, and coefficient multiset.

The benchmark uses MOSEK through JuMP and needs a MOSEK license. It runs on Linux only, because it reads the memory use of the solver process from `/proc`.

## Running the benchmark

From the package root, prepare the environment and run a small comparison. The environment installs this checkout and FlagSOS 0.2.

```sh
julia --project=experiments -e 'using Pkg; Pkg.instantiate()'
julia --project=experiments -e 'include("experiments/BivariateInstances2.jl"); run_bivariate_instances(d=4, N=6, nr_instances=1, densities=[0.2], time_limit=60, seed=2026, output="sample.csv")'
```

Every solve runs in a separate worker process. The time limit covers the graph construction, the assembly of the SDP, and the optimization. Starting and warming up the worker does not count. The driver appends one row per solve to the output file and keeps the rows that are already there.

| Column | Content |
|---|---|
| `instance`, `seed` | number of the instance within its density, and its random seed |
| `target_density`, `density` | requested orbit density, and the nearest attainable density, which the instance has |
| `degree`, `variables` | degree `d` and number of variables `N` |
| `kind` | `structured` or `random` |
| `strategy` | `dense`, `symmetry`, or `sparsity` |
| `full_time` | wall-clock time in seconds |
| `status` | see the next table |
| `bound` | objective value that the solver returned, empty if there is none |
| `blocksizes` | PSD blocks as size `x` multiplicity |

| Status | Meaning |
|---|---|
| `OPTIMAL`, `SLOW_PROGRESS`, and other solver statuses | termination status that JuMP reports for MOSEK |
| `TIME_LIMIT` | the worker was stopped at the time limit |
| `MEMORY_LIMIT` | the worker was stopped because it used `memory_limit_gb` GiB of memory, or because the available memory of the machine fell to `memory_reserve_gb` GiB |
| `SKIPPED_TIME_LIMIT` | the SDP was not assembled, because its block sizes predicted more than four times the time limit |
| `ERROR` | the solve failed |

The prediction behind `SKIPPED_TIME_LIMIT` is calibrated on the fastest `OPTIMAL` solves of the same strategy that the output file holds for the same number of variables and for degrees up to `d`. A run can therefore depend on the rows that are already in its output file.

The keyword `kinds=("structured",)` restricts a run to the structured polynomials. With `pl=true` the driver saves the runtime-ratio plots next to the output file, and `logscale=true` gives them a logarithmic axis.

An instance is determined by the degree, the number of variables, the number of orbits in its support, and its seed. Instance `i` of the `j`-th density has the seed `seed + (j - 1) * nr_instances + i`.

The sparse strategies break ties in the iteration order of hashed collections. Their block sizes and running times can therefore change with the Julia version.

## Data behind Section 6

### Runtime figure

[`data/bivariate_instances_comparison.csv`](data/bivariate_instances_comparison.csv) holds the 2400 solves behind the runtime figure: degree 14, 30 variables, four orbit densities with 100 instances each, both kinds, all three strategies, and a time limit of 60 seconds. It corresponds to the call

```julia
run_bivariate_instances(d=14, N=30, nr_instances=100, densities=[0.003, 0.005, 0.01, 0.05],
                        time_limit=60, seed=2026, pl=true, logscale=true)
```

The figure shows, for each sparse strategy, the sorted ratios of `full_time` to the `full_time` of the dense solve of the same polynomial. A ratio is plotted when both solves ended with `OPTIMAL` or `SLOW_PROGRESS`. Of the 2400 solves, 2142 ended with `OPTIMAL`, 146 with `SLOW_PROGRESS`, 106 with `TIME_LIMIT`, and 6 with `SKIPPED_TIME_LIMIT`.

### Table of the degree-20 instances

[`data/bivariate_instances2.csv`](data/bivariate_instances2.csv) is the complete log of the driver, with 3367 solves. Lines 2 to 830 are earlier trial runs, lines 831 to 3230 are the 2400 solves above, and lines 3231 to 3368 are runs of degree 20 with a time limit of 600 seconds, mixed with a few trial runs of degree 10. The table of Section 6 takes its rows from the following lines. All of them have the kind `structured`. The sparse relaxation of the table is the strategy `symmetry`.

| Row of the table | Seed | Line of the dense solve | Line of the sparse solve |
|---|---|---|---|
| 1 | 2027 | 3270 | 3274 |
| 2 | 2041 | 3302 | 3298 |
| 3 | 2043 | 3309 | 3312 |
| 4 | 2056 | 3336 | 3338 |
| 5 | 2061 | 3351 | 3353 |

The largest block and the sum of the cubed block sizes follow from `blocksizes`. Three properties of this file matter when reading it:

- The instance with seed 2027 was solved in four passes. The table takes the dense solve from the third pass and the sparse solve from the fourth.
- The dense solve in line 3302 ended with `SLOW_PROGRESS`.
- In lines 74 to 86 the last three fields are in the order block sizes, status, bound.

The runs of degree 20 have the seeds 2027 to 2030 and 2041 to 2044 (two instances for each of the target densities 0.0007 and 0.0014, both kinds) and 2051 to 2066 (four instances for each of the target densities 0.0007, 0.002, 0.005, and 0.01, structured only). The last of these runs corresponds to the call

```julia
run_bivariate_instances(d=20, N=30, nr_instances=4, densities=[0.0007, 0.002, 0.005, 0.01],
                        time_limit=600, memory_limit_gb=10.0, memory_reserve_gb=4.0,
                        seed=2050, kinds=("structured",))
```

### Differences between the stored runs and this code

**Ball.** The stored runs used the constraint `sum(xᵢ²) ≤ √n` and the coefficients as the generator draws them. The driver now minimizes over the unit ball, as Section 6 states, and `unit_ball_scaling` multiplies the coefficient of every orbit of degree `k` by `n^(k/4)`. This is the substitution `x = n^(1/4) y`. Both forms have the same optimal values, relaxation bounds, and block sizes, but MOSEK does not return the same digits for them.

**FlagSOS.** The stored runs used a development checkout of FlagSOS and not the release 0.2 that this package requires. The recomputations below show that the block sizes and the bounds agree.

**Density.** The driver counts the nonconstant monomial orbits in its density denominator. Section 6 counts all monomial orbits up to the given degree. The difference is below the precision of the reported densities.

### Recomputation

The following solves were recomputed with this package, FlagSOS at commit 8e441e0, which precedes release 0.2, Julia 1.11.5, and MOSEK 11.

- Six instances of the degree-14 run, with 35 solves that had finished in the stored run. The order of the solves and all block sizes agree with the stored rows. In the unit-ball form, 27 of the 35 bounds agree with the stored ones to four decimal places, the largest difference is 0.0026, and one solve ended with `SLOW_PROGRESS` in place of `OPTIMAL`. Twelve of these solves were also recomputed with the constraint `sum(xᵢ²) ≤ √n`. Eleven of their bounds agree with the stored ones to four decimal places, and one differs by 0.0001.
- The five sparse solves of the table. All block sizes agree with the stored rows. The bounds are:

| Row of the table | Stored | Recomputed with `sum(xᵢ²) ≤ √n` | Recomputed in the unit-ball form |
|---|---|---|---|
| 1 | −0.4391 | −0.4390 | −0.4391 |
| 2 | −36.3685 | −36.3684 | −36.3686 |
| 3 | −0.3214 | −0.3214 | −0.3214 |
| 4 | −2.2060 | −2.2060 | −2.2060 |
| 5 | −0.0041 | −0.0041 | −0.0043 |

The five sparse solves of the table were recomputed again in the unit-ball form with FlagSOS 0.2.0, Julia 1.11.6, and MOSEK 11. All block sizes agree with the stored rows, and the bounds agree with the last column to four decimal places.

### Accuracy of the stored bounds

The column `bound` holds the values that MOSEK returned. In exact arithmetic a sparse bound cannot exceed the dense bound of the same polynomial. In the degree-14 run, 1342 pairs of a sparse and a dense solve ended with `OPTIMAL` on both sides. In 162 of them the stored sparse bound exceeds the dense bound by 0.0002 or more, and by at most 0.037. For the strategy `symmetry`, the twelve structured and the twelve random pairs with the largest excess were recomputed in the unit-ball form. In all 24 pairs the recomputed sparse bound is equal to the dense bound or below it.
