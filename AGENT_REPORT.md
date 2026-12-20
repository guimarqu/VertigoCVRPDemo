# Agent report, demo 01 (CVRP)

Branch `bks-bench`, Vertigo.jl bf376be, Julia 1.12.2. Nothing was pushed.

## 1. Status of each step

| Step | Status | Notes |
|---|---|---|
| 0. Review, restructuring, control, example | done | `REVIEW.md`. The restructuring alone is commit ee8f207, for demo 05. Bounds and optima identical to 1e-9, held by a test; the node counts with cuts differ (ties) |
| 1. Instances | done | 195 instances of A, B, E, F, M, P, X with sha256. Not committed: the terms of CVRPLIB leave redistribution unclear |
| 2. BKS | done | see section 3 |
| 3. Bench sets | done | `quick` and `full`, `--x-max-n` |
| 4. Default configuration | done | as asked. Strong branching exists, off by default |
| 5. Root bounds | partial | Fukasawa et al. (2006), Tables 1 and 2: 87 instances. Rank-1 bounds come from Uchoa et al. (2017), Tables 11 to 13: 101 rows. The tables of Pecin et al. (2017) are not freely accessible and were not read |
| 6. Profiling | done | E-n101-k14, in the README |
| Time-limit bug (coordinator request) | done | guard in `tools/complete_runs.jl`, used by `run.jl` and `bench.jl`; tested with 26 limits, with and without strong branching |

All tests pass. `full` was not run, as asked.

Changes of behaviour beyond the prompt: the separation has a tabu local search, and the first pricing call returns
savings routes. Without them, X-n200-k36 ran out of memory at 16 GB.

## 2. Quick set

Run 20261220T160630Z. The times are indicative: the machine was shared. All solutions were checked.

#### Set A

| instance | bks | root_lp_no_cuts | root_lp | published_root | dual_bound | primal_bound | gap_pct | nodes | status | time_s |
|---|---|---|---|---|---|---|---|---|---|---|
| A-n32-k5 | 784.0 | 770.29 | 784.0 |  | 784.0 | 784.0 | 0.0 | 1 | OPTIMAL | 0.88 |
| A-n33-k6 | 742.0 | 732.1 | 740.25 |  | 742.0 | 742.0 | 0.0 | 7 | OPTIMAL | 2.35 |
| A-n39-k5 | 822.0 | 799.84 | 817.52 | 816.6 | 822.0 | 822.0 | 0.0 | 41 | OPTIMAL | 27.12 |

3 of 3 solved to optimality.
Mean root gap over 3 instances: 1.93% without cuts, 0.26% with cuts.
Mean root gap over 1 instances: 0.54% with cuts, 0.66% published.

#### Set P

| instance | bks | root_lp_no_cuts | root_lp | published_root | dual_bound | primal_bound | gap_pct | nodes | status | time_s |
|---|---|---|---|---|---|---|---|---|---|---|
| P-n23-k8 | 529.0 | 529.0 | 529.0 | 529.0 | 529.0 | 529.0 | 0.0 | 1 | OPTIMAL | 0.03 |
| P-n40-k5 | 458.0 | 452.5 | 456.88 | 456.9 | 458.0 | 458.0 | 0.0 | 5 | OPTIMAL | 4.36 |

2 of 2 solved to optimality.
Mean root gap over 2 instances: 0.6% without cuts, 0.12% with cuts.
Mean root gap over 2 instances: 0.12% with cuts, 0.12% published.

## 3. BKS

195 with a source (CVRPLIB), 0 without. 156 are marked optimal, as CVRPLIB says, including all those up to 200
customers. The checker accepts the 195 published solutions, at the published cost.

## 4. Limits of Vertigo met

| Limit | Issue |
|---|---|
| Several subproblem variables for one original variable (edge branching) | #105, open, worked around |
| External solutions fail with `set_pricer!` | #182, open; not tried again here, the savings routes enter as columns |
| Slow decomposition | #99, confirmed fixed: 0.34 s for 39 800 arcs |
| Wrong bound or `OPTIMAL` when the time runs out inside column generation | new, draft 3, found by the coordinator and demo 04 |
| `BPOutput.incumbent` is not readable | new, draft 1 |
| `root_lp_value` is not always the LP bound | new, draft 2 |
| No non-robust cuts, route enumeration or arc fixing by reduced costs | documented limits, no draft |

## 5. Full set

```sh
source ../.toolchain/env.sh
tools/fetch_instances.sh
JULIA_NUM_THREADS=1 taskset -c 5 julia --project=. tools/bench.jl --set full
```

117 instances, 3600 s each plus up to half of it for the two root runs. At most about 180 h. My rough guess is 95 h, not a
measurement. This is over the budget of 48 h: `--time-limit 1200` would take about 40 h by the same guess. Another way
is to split with `--instances A,B,...` over the fast cores (5 to 9 and 15 to 19). Each process may use 32 GB
(`--memory-gb`), so run at most 3 at a time.

## 6. What a human must check first

1. **F-n72-k4 and P-n101-k4 fail**: one pricing call uses more than 16 GB at the root. Expect the same on other instances with
   few long routes. Two attempts (other bucket settings, then savings routes) did not solve it. F-n135-k7,
   M-n200-k16 and M-n200-k17 were not tried.
2. **The guard on the time limit**: a run can end late by one node and its probes, and gives no bound if the root is not finished.
3. **The number of routes**: exactly `k` for A, B, E, F, M, P, as the CVRPLIB page says, and free for X.
4. **The transcribed root bounds** in `instances/published_root_bounds.csv`, against the two papers.
5. **The references of the README** for the algorithms were written from memory, and not checked one by one.
6. **On large instances the primal side is weak**: after 400 s, M-n151-k12 has 1100 (BKS 1015) and X-n200-k36 still has
   its starting solution, 61031 (BKS 58578).
