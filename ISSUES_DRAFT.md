# Issue drafts for Vertigo.jl

Found with Vertigo.jl bf376be, Julia 1.12.2, HiGHS.jl 1.29. Nothing was filed, and no duplicate
was searched beyond the issues listed in `VERTIGO_STATUS.md`.

## 1. Give the incumbent of `BPOutput` in readable form

**What happens.** `BPOutput.incumbent` is a `MasterIpPrimalSol`: pairs of a master variable index
and a multiplicity. The column behind an index is in the column pool of the workspace, which no exported
function returns. With `identical` copies, the projection on the original variables is not enough
either: it sums the copies, and does not say which arc belongs to which route.

**Reproducer.** After any run with `identical`:

```julia
workspace = BranchCutPriceWorkspace(decomposition, BranchCutPriceConfig())
output = run_branch_and_price(workspace)
output.incumbent.non_zero_integral    # [(MOI.VariableIndex(42), 1), ...]
# The only way to the columns, through an internal function and an internal field:
pool = Vertigo.Branching.bp_pool(workspace.ws)
```

**Expected.** A function that returns the solution as a vector of `Dict`s, one per copy used, from
original variables to values. `initial_solution` already accepts this format.

**In the demo.** `incumbent_routes` in `run.jl`.

## 2. Say whether `root_lp_value` is the LP bound

**What happens.** When the costs are integer, column generation stops once the dual bound and the
master value round up to the same integer. `BPOutput.root_lp_value` is then the master value at that
moment, which can be above the LP bound. On the first 12 customers of A-n32-k5 (fleet 2, ng = 8), it
is 410.5833 with one route per pricing call and 410.5 with 30. The LP bound is 410.5.

**Expected.** The docstring of `BPOutput` says so and points to `ColGenConfig(integer_objective = false)`.
Without this, comparing the decimals with published root bounds is misleading.

**In the demo.** `tools/bench.jl` measures the root in separate runs, with `integer_objective = false`.

## 3. A time limit inside column generation can give a wrong bound, or a wrong `OPTIMAL`

Found while preparing the benchmark of several demos, so it may be filed from another one.

**What happens.** `new_output` (`src/ColGen/context.jl`) tests "artificial variables are used and the
phase has converged" before it tests the time limit. When the time runs out at the end of Phase 0, the
run returns `master_infeasible` although Phase 1 never ran. When it runs out at the end of Phase 1,
the run can return `optimal` with the value of Phase 1. `evaluate!` then drops the node, or trusts the
value. After a run stopped by the time limit, the bound is not a proof.

**Reproducer.** The problem is feasible, and its optimum is 1e6.

```julia
using JuMP, HiGHS, Vertigo
# Feasible: one task, machine 1 or 2, cost 1e6 or 2e6. Optimum 1e6.
# Costs exceed the fixed cost of the artificial variables, so Phase 0 converges while still using them; only Phase 1 can settle feasibility.
function build(pause)
    model = Model(HiGHS.Optimizer); set_silent(model)
    @variable(model, x[k in 1:2, t in 1:1], Bin)
    @constraint(model, assign[t in 1:1], sum(x[k, t] for k in 1:2) == 1)
    @constraint(model, cap[k in 1:2], x[k, 1] <= 1)
    @objective(model, Min, 1e6 * x[1, 1] + 2e6 * x[2, 1])
    dec, _ = @dantzig_wolfe model begin
        x[k, _] => subproblem(k)
        cap[k] => subproblem(k)
        assign[_] => master()
    end
    for k in 1:2
        set_pricer!(dec, [x[k, 1]]) do q
            sleep(pause)                       # a slow but exact pricer
            c = q.costs[1]
            OracleAnswer([[c < 0 ? 1.0 : 0.0]], min(c, 0.0))
        end
    end
    return dec
end
cg(; kw...) = ColGenConfig(; silent = true, kw...)
build(0.0); run_branch_and_price(BranchCutPriceWorkspace(build(0.0), BranchCutPriceConfig(colgen = cg())))  # compile first
for (name, pause, limit) in (("no limit", 0.3, Inf), [("limit $l s", 0.3, l) for l in (0.3, 0.8, 1.0, 1.5, 2.0, 4.0)]...)
    o = run_column_generation(ColGenWorkspace(build(pause), cg(time_limit = limit)))
    println(rpad("CG  " * name, 34), o.status, "  lp=", o.master_lp_obj)
    w = BranchCutPriceWorkspace(build(pause), BranchCutPriceConfig(colgen = cg(), time_limit = limit))
    b = run_branch_and_price(w)
    println(rpad("BCP " * name, 34), b.status, "  incumbent=", isnothing(b.incumbent) ? nothing : b.incumbent.obj_value, "  bound=", b.best_dual_bound)
end
```

**Expected.** `time_limit` whenever the time runs out before the last phase ends, and no node dropped.

**In the demo.** `tools/complete_runs.jl`: no deadline inside column generation after the root, and no
bound when the time runs out at the root. A test runs it with 26 limits, with and without strong branching.
