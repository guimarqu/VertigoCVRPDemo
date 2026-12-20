# Review of the demo at commit 922e83b

Reviewed before any change, against Vertigo.jl bf376be. Machine: aarch64 (10 Cortex-X925 + 10
Cortex-A725), Julia 1.12.2, GCC 14.4. The machine was shared with other jobs, so the times
below are indicative only. File names are those of commit 922e83b.

## 1. README commands, run again

| Command | README | Measured | Verdict |
|---|---|---|---|
| `deps/build.sh` | builds the shim | builds in 15 s with GCC 14.4; GCC 13 is too old, as documented | ok |
| `cvrp.jl ... --ng 8 --max-paths 30`, 300 s | root 758.0, not solved, gap 3.7% at best | (290 s per strategy) root 757.985, not solved; depth-first no solution and bound 758, best-first 785 and 772 (gap 1.7%), random 795 and 758 (4.7%) | same conclusion; the 3.7% depends on the machine and the strategy |
| same with capacity + k-path cuts | root 781.7, optimal 784, 9 to 21 nodes, 14 to 22 s | root 781.7, optimal 784, 17 / 21 / 11 nodes, 1.7 to 20 s (the first strategy pays the compilation) | ok |
| `--capacity-cuts` alone (the command shown) | no number given | same as the line above: no k-path cut is found | ok |
| `tools/reference.jl ... 12 2` | LP 410.5, IP 416 | LP 410.50000000000733, IP 416.0, 3075 routes | ok |

## 2. Findings

### Bugs

| # | Where | What |
|---|---|---|
| B1 | `cvrp.jl`, `print_report` | No solution is ever checked, or even shown: the program prints an objective value, and nothing recomputes it from the routes. |
| B2 | `parse_cvrp` | The `-kN` of the file name is a hard limit on the fleet. CVRPLIB does not impose it on the X set, where N is only a lower bound: with it, a run can be compared to a BKS of another problem. To settle set by set when the BKS are collected. |
| B3 | `root_lp` in the report | It is not always the LP bound. The costs are integer, so Vertigo stops column generation when the dual bound and the master value round up to the same integer: 12 customers give 410.5833 with `--max-paths 1` and 410.5 with `--max-paths 30`. Both are right as bounds (411), but the decimals cannot be compared to published root bounds. |

### Debt

| # | Where | What |
|---|---|---|
| D1 | `cvrp.jl` | 472 lines mix the instance, the reader, the pricer, the model, node selection, the CLI and the report. |
| D2 | `build_cvrp_model` | The model is hard to read: a duplicate depot `n + 2`, `node(v)` to undo it, offsets `c + 1`, and the pricer is built in the same function. The duplicate is needed by the bucket graph only. |
| D3 | `build_cvrp_model` | Neither the capacity nor the subtours are in the JuMP model. A reader who solves it alone gets a relaxation. The docstring says it for the capacity, not for the subtours. |
| D4 | `cvrp.jl`, `@main` | Every run solves the instance three times, once per node selection strategy. |
| D5 | `cuts.jl` | The two families are mixed in one function. They differ only by `k(S)`. |
| D6 | `cuts.jl` | The order of the cuts depends on the iteration order of a `Set` when violations are equal, so it can change with the Julia version. |
| D7 | `cuts.jl`, `_candidate_sets` | Growing a set tests `v in S` on a vector: cubic in the number of customers. Not visible on 31 customers. |
| D8 | defaults | Without options there are no ng-routes, no cuts, arc branching and one route per pricing call: the weakest configuration. |
| D9 | tests | There are none. |
| D10 | `tools/reference.jl` | It includes `cvrp.jl` in a module to hide its `@main`. |

### Dead code

| # | Where | What |
|---|---|---|
| M1 | `bgspprc_c.jl`, `solve!` | `arc_costs === nothing` (keep the previous costs) is never used. |
| M2 | `bgspprc_c.jl`, `solve!` | `vertices` and `original_cost` of the paths are never read. They belong to a general wrapper and cost nothing: kept, the VRPTW demo may use them. |
| M3 | `parse_args` | The third syntax, `name=value` without dashes, is not used anywhere. |
| M4 | `print_report --csv` | Mirrors the CSV of `bgspprc-solve`. Its columns describe a single pricing call, not a branch-and-price. |

### Cosmetic

| # | Where | What |
|---|---|---|
| C1 | `price_routes` | `flush(stdout)` at each pricing call, to show the log of Vertigo early. |
| C2 | `progress`, `T_START`, `QUIET` | Global state to time the setup, from when the decomposition was slow (#99). |

## 3. Workarounds

| Workaround | Issue | State | Still needed |
|---|---|---|---|
| `merge_edge_variables!` writes into Vertigo's mapping | #105 | open | yes |
| "Decomposing large instances is slow" | #99 | closed, the splatting is gone from `src/DML` | no: the line must go, after a measurement |
| C shim over bucket-graph-spprc | none | no C API at the pinned commit | yes |
| Only robust cuts | none | still so (`docs/src/algorithms/cut_separation.md`, "Limits") | a limit, not a workaround |

## 4. Differences between the README and the code

- The README gives a gap of 3.7% "at best" without cuts. It does not say which strategy reaches it,
  nor that depth-first can end without any solution.
- The README says that three strategies run, but not that there is no way to run only one.
- The results table does not name the branching rule (arcs, since `--edge-branching` is off).
- #99 is listed as a limit, and it is closed.

## 5. What was done since

- B1, B2 and B3 are fixed: every solution is checked, the number of routes follows CVRPLIB set by set,
  and the benchmark measures the root without rounding the bounds.
- The demo is split into the tree of the common brief, with a compact `model.jl`. One run solves the
  instance once, with ng-routes, cuts and edge branching by default.
- Tests cover the example, the reader, the checker, the pricer, the cuts and the time limit.
