# Vertigo CVRP demo

Branch-cut-and-price for the capacitated vehicle routing problem (CVRP) with
[Vertigo.jl](https://github.com/guimarqu/Vertigo.jl), measured against the best known
solutions of CVRPLIB.

## The problem

Identical vehicles start from a depot. Each one serves a few customers, then returns to the
depot. Each customer has a demand and must be visited exactly once. The load of a vehicle cannot
exceed its capacity. The goal is to minimize the total distance.

Let vertex 1 be the depot, `C` the customers, `A` the arcs, `c_ij` the distances, `d_i` the
demands, `Q` the capacity and `K` the vehicles. `x_kij` is 1 when vehicle `k` goes from `i` to
`j`, and `y_k` is 1 when vehicle `k` is used:

```math
\begin{aligned}
\min \ & \sum_{k \in K} \sum_{(i,j) \in A} c_{ij} x_{kij} \\
& \sum_{k \in K} \sum_{i : (i,j) \in A} x_{kij} = 1 && j \in C && \text{(cover)} \\
& \sum_{i : (i,j) \in A} x_{kij} = \sum_{i : (j,i) \in A} x_{kji} && k \in K,\ j \in C && \text{(flow)} \\
& \sum_{j : (1,j) \in A} x_{k1j} = y_k && k \in K && \text{(depart)} \\
& \sum_{(i,j) \in A} d_j x_{kij} \le Q\, y_k && k \in K && \text{(capacity)} \\
& \text{each vehicle follows one path from the depot to the depot} \\
& x, y \in \{0, 1\}
\end{aligned}
```

## An example

`instances/example.vrp` has 6 customers and a capacity of 10. Distances are Euclidean, rounded to
the nearest integer. The number of routes is free.

| Vertex | depot | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| (x, y) | (6, 5) | (3, 5) | (0, 0) | (12, 9) | (12, 1) | (8, 0) | (9, 6) |
| demand | | 5 | 2 | 3 | 3 | 4 | 2 |

The customers are numbered from 1 here and in the solutions, as in CVRPLIB. In the code, the
depot is vertex 1 and customer 1 is vertex 2.

![An optimal solution](instances/example.svg)

| Route | Load | Cost |
|---|---|---|
| depot, 1, 6, 3, depot | 5 + 2 + 3 = 10 | 3 + 6 + 4 + 7 = 20 |
| depot, 4, 5, 2, depot | 3 + 4 + 2 = 9 | 7 + 4 + 8 + 8 = 27 |

The optimum is 47. Other routes reach it too, and `run.jl` prints depot, 1, 2, 6 and depot, 3, 4, 5. The column generation bound is 45 without cuts. One rounded capacity cut raises it
to 47, which proves the optimum at the root.

```sh
julia --project=. run.jl instances/example.vrp                                      # 47, 1 node
julia --project=. run.jl instances/example.vrp --no-capacity-cuts --no-kpath-cuts   # root 45, 3 nodes
julia --project=. tools/reference.jl instances/example.vrp 6 6                      # without Vertigo
```

## The model

This is the core of [`model.jl`](model.jl):

```julia
K = identical(:vehicles, inst.max_routes; lm = inst.min_routes)
@variable(model, x[k in K, a in A], Bin)    # vehicle k uses arc a = (i, j)
@variable(model, y[k in K], Bin)            # vehicle k leaves the depot
@objective(model, Min, sum(c[a...] * x[k, a] for k in K, a in A))
@constraint(model, cover[i in C], sum(x[k, a] for k in K, a in into[i]) == 1)
@constraint(model, flow[k in K, i in C],
    sum(x[k, a] for a in into[i]) == sum(x[k, a] for a in out_of[i]))
@constraint(model, depart[k in K], sum(x[k, a] for a in out_of[DEPOT]) == y[k])
@constraint(model, capacity[k in K], sum(d[a[2]] * x[k, a] for a in A) <= Q * y[k])

decomposition, _ = @dantzig_wolfe model begin
    x[k, _] => subproblem(k)
    y[k] => setup(k)             # 1 when the vehicle is used: carries its dual
    flow[k, _] => subproblem(k)
    depart[k] => subproblem(k)
    capacity[k] => subproblem(k)
    cover[_] => master()
end
```

- **A column** is a route of one vehicle. All the vehicles are the same, so `K` holds a single
  representative vehicle. The master uses its routes between `min_routes` and `max_routes` times.
- **The master** picks the routes that cover each customer once.
- **The pricing** looks for the route with the smallest reduced cost. This is a shortest path
  problem with a capacity.
- The last condition of the formulation, no cycle away from the depot, is not in `model.jl`. The
  pricer enforces it, because it only builds paths that start from the depot.

## Pricers and cuts

| File | What | Reference |
|---|---|---|
| [`pricers/bucket_graph.jl`](pricers/bucket_graph.jl) | Bucket graph labeling, with ng-routes. Calls [bucket-graph-spprc](https://github.com/spoorendonk/bucket-graph-spprc) through a small C shim (`capi/`) | Sadykov, Uchoa, Pessoa (2021); Baldacci, Mingozzi, Roberti (2011) |
| [`pricers/initial_routes.jl`](pricers/initial_routes.jl) | The first columns: savings heuristic. They give duals of the right size to the next pricing calls | Clarke, Wright (1964) |
| [`cuts/rounded_capacity.jl`](cuts/rounded_capacity.jl) | `x(δ(S)) >= 2 ⌈d(S)/Q⌉` | Laporte, Nobert (1983) |
| [`cuts/kpath.jl`](cuts/kpath.jl) | `x(δ(S)) >= 2 k(S)`, with `k(S)` the bin-packing number of `S` | Kohl et al. (1999) |
| [`cuts/support_graph.jl`](cuts/support_graph.jl) | The sets `S` that both families test: greedy growth, then a tabu search | Augerat et al. (1998) |

## Run it

You need Julia 1.11 or later, git, a C++23 compiler (GCC 14 or Clang 18 at least), and a checkout of
Vertigo.jl in `../Vertigo`.

```sh
./deps/build.sh                                        # the pricing library and its C shim
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test/runtests.jl
julia --project=. run.jl instances/A-n32-k5.vrp        # --help lists the options
```

| Option | Default | What it does |
|---|---|---|
| `--capacity-cuts`, `--kpath-cuts` | on | Separate the cut family; `--no-capacity-cuts` turns it off |
| `--edge-branching` | on | Branch on the edge flows `x_ij + x_ji`, not on the arcs |
| `--strong-branching` | off | Probe the candidates before branching |
| `--ng N` | 8 | Size of the ng-neighbourhoods |
| `--strategy NAME` | `best-first` | Node selection: `best-first`, `depth-first` or `random` |
| `--all-strategies` | off | Solve once per node selection strategy, and compare them |
| `--time-limit S` | 3600 | Limit of the branch-and-price, in seconds |
| `--customers N`, `--fleet K` | | Keep the first N customers; use at most K vehicles |
| `--timing` | off | Print where the time goes |

`run.jl` checks each solution with `tools/check_solution.jl`, which uses the instance data only.
The checker also runs alone, on a CVRPLIB solution file.

## Instances and BKS

`tools/fetch_instances.sh` downloads the sets from [CVRPLIB](https://galgos.inf.puc-rio.br/cvrplib/)
and checks their sha256 (`instances/SHA256SUMS`). They are not committed: the
[terms of use](https://galgos.inf.puc-rio.br/cvrplib/index.php/en/register/terms) provide the data
for research, and say that redistribution may be subject to other terms.

| Set | Instances | Distances | Number of routes |
|---|---|---|---|
| A, B, P (Augerat et al.) | 27, 23, 24 | `EUC_2D`, nearest integer | exactly the `k` of the name |
| E (Christofides, Eilon) | 13 | same; E-n13-k4 and E-n31-k7 give a matrix | exactly `k` |
| F (Fisher), M (Christofides, Mingozzi, Toth) | 3, 5 | `EUC_2D`, nearest integer | exactly `k` |
| X (Uchoa et al., 2017) | 100 | `EUC_2D`, nearest integer | free: `k` is only a lower bound |

These conventions are those of the CVRPLIB instance page. `instances/bks.csv` gives the best
known solution (BKS) of each of the 195 instances, with its source. `optimal` is true only where CVRPLIB says
so: 156 instances, and all those with at most 200 customers. The checker accepts the 195 published
solutions, at the published cost.

`instances/published_root_bounds.csv` holds root bounds from two papers:

- Fukasawa et al. (2006), *Math. Program.* 106, Tables 1 and 2, column "Root LB", for the sets A, B, E,
  F, M and P. This is a robust branch-cut-and-price, so it is the natural comparison for
  Vertigo. On some instances their code chose pure branch-and-cut at the root; the column `method` says so.
- Uchoa et al. (2017), *EJOR* 257,
  [preprint](https://optimization-online.org/wp-content/uploads/2014/10/4597.pdf), Tables 11 to 13,
  column "RLB", for the set X. These are the root bounds of the branch-cut-and-price of Pecin et al., with
  rank-1 cuts. The tables of Pecin et al. (2017) themselves are not freely available, and were not read.

## Results

Machine: aarch64, 10 Cortex-X925 and 10 Cortex-A725 cores, 119 GiB. Julia 1.12.2, Vertigo.jl bf376be.
One thread. Root bounds are exact LP values, before rounding up.

The 5 instances of the quick set are solved to optimality. With cuts, the mean root gap goes from 1.93% to 0.26%
on the 3 instances of set A, and from 0.60% to 0.12% on the 2 instances of set P. The full sets have not run yet.

```sh
julia --project=. tools/bench.jl --set quick           # 5 instances, under 3 minutes
tools/fetch_instances.sh                               # needs bsdtar
julia --project=. tools/bench.jl --set full            # A, B, E, F, M, P, and X up to 200 customers
```

`bench.jl` writes `results/*.csv` and `*.json`. It stops with an error if the checker refuses a solution, or if a bound
contradicts a proved optimum.

### Set A

| Instance | BKS | Root, no cuts | Root, cuts | Published root | Final bound | Primal | Gap | Nodes | Time |
|---|---|---|---|---|---|---|---|---|---|
| A-n32-k5 | 784 | 770.29 | 784.00 | – | 784 | 784 | 0% | 1 | pending full bench |
| A-n33-k6 | 742 | 732.10 | 740.25 | – | 742 | 742 | 0% | 7 | pending full bench |
| A-n39-k5 | 822 | 799.84 | 817.52 | 816.6 | 822 | 822 | 0% | 41 | pending full bench |
| 24 others | | | | | | | | | pending full bench |

### Set P

| Instance | BKS | Root, no cuts | Root, cuts | Published root | Final bound | Primal | Gap | Nodes | Time |
|---|---|---|---|---|---|---|---|---|---|
| P-n23-k8 | 529 | 529.00 | 529.00 | 529.0 | 529 | 529 | 0% | 1 | pending full bench |
| P-n40-k5 | 458 | 452.50 | 456.88 | 456.9 | 458 | 458 | 0% | 5 | pending full bench |
| 22 others | | | | | | | | | pending full bench |

### Sets B, E, F, M and X

Pending full bench.

### Where the gap comes from

Root bounds on larger instances, from single runs of the root:

| Instance | BKS | No cuts | Cuts | Published | Cuts of the publication |
|---|---|---|---|---|---|
| A-n45-k7 | 1146 | 1124.67 | 1140.53 | 1139.3 | robust |
| A-n63-k10 | 1314 | 1286.58 | 1302.37 | 1299.1 | robust |
| B-n50-k8 | 1312 | 1266.45 | 1306.40 | 1295.0 | robust |
| E-n101-k14 | 1067 | 1047.20 | 1053.20 | 1053.8 | robust |
| M-n101-k10 | 820 | 818.37 | 820.00 | 820.0 | robust, no column generation |
| P-n50-k8 | 631 | 614.64 | 616.20 | 616.3 | robust |
| X-n101-k25 | 27591 | 27232.46 | 27510.53 | 27591 | rank-1 |
| X-n106-k14 | 26362 | 25486.09 | 26287.97 | 26362 | rank-1 |

The demo reaches the level of the published robust bounds. On the two X instances, the publication closes the rest
of the gap with rank-1 cuts.

With 400 s in all, M-n151-k12 ends with bounds [1001, 1100] (BKS 1015) and X-n200-k36 with [58365, 61031] (BKS 58578).
The primal side is then the larger part of the gap.

**What Vertigo lacks:**

- Non-robust cuts, such as the rank-1 cuts: the two X instances above are closed at the root with them.
- Route enumeration, which finishes the search once the gap is small.
- Arc fixing by reduced costs, which makes the pricing easier.

**What the demo lacks:**

- The separation is heuristic, and only has rounded capacity and robust k-path cuts. Fukasawa et al. also use
  framed capacity, strengthened comb, multistar and other cuts.
- There is no primal heuristic beyond the restricted master.
- The pricing is the limit when routes are long, see "Known limits".
- Branching picks the most fractional edge. `--strong-branching` builds smaller trees, but was not faster:
  23 nodes against 75 on A-n45-k7, in about the same time.

### Where the time goes

Root of E-n101-k14 (100 customers) with cuts, one indicative run:

| Part | Seconds |
|---|---|
| Pricing, 90 calls | 9.3 |
| Master LP, column insertion and the rest of the search | 3.5 |
| Cut separation | 0.4 |
| Dantzig-Wolfe decomposition | 0.06 |
| JuMP model | 0.01 |

`run.jl --timing` prints this breakdown. The decomposition takes 0.34 s on X-n200-k36, which has 39 800 arcs.

## Known limits

| What | Why | Tracked in |
|---|---|---|
| Only robust cuts | Vertigo cannot express a cut whose coefficient depends on the whole route, such as the rank-1 cuts | "Limits" in Vertigo's cut separation page |
| `tools/merge_edge_variables.jl` writes into Vertigo's variable mapping | There is no API to map several subproblem variables to one original variable, which edge branching needs | [Vertigo.jl#105](https://github.com/guimarqu/Vertigo.jl/issues/105) |
| The savings routes enter as columns of the first pricing call, not as an initial solution | `initial_solution` fails when a pricer is set by `set_pricer!` | [Vertigo.jl#182](https://github.com/guimarqu/Vertigo.jl/issues/182) |
| The routes are read from Vertigo's internal column pool | `BPOutput` gives the columns of the incumbent by index only | `ISSUES_DRAFT.md` |
| A run ends late by one node after the time limit, and gives no bound if the root is not finished | Vertigo can return a wrong bound or a wrong `OPTIMAL` when the time runs out inside column generation. `tools/complete_runs.jl` avoids it | `ISSUES_DRAFT.md` (3) |
| F-n72-k4 and P-n101-k4 are not solved: one pricing call uses more than 16 GB, at the root | Few long routes: the labeling keeps too many partial routes. Vertigo cannot interrupt a pricing call, so `bench.jl` runs each instance in a process with a memory and a time limit | — |
| `capi/bgspprc_c.cpp` is our own C shim | bucket-graph-spprc has no C API at the pinned commit | — |

## License

MIT, see [LICENSE](LICENSE).

`instances/A-n32-k5.vrp` (Augerat et al.) and the files that `tools/fetch_instances.sh` downloads
are not covered: they keep the terms of their authors. bucket-graph-spprc is a separate project,
with its own licence.
