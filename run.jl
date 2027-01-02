# Command line of the demo: assembles the model, the pricer, the cuts and the configuration.
#
#   julia --project=. run.jl instances/A-n32-k5.vrp

using CVRPSEP_jll    # the library behind `CVRPSEPSeparator`
using HiGHS
using Random
import MathOptInterface as MOI

include("model.jl")
include("decomposition.jl")

# Public names of Vertigo that it does not export.
using Vertigo: BranchCutPriceWorkspace, OracleQuery, run_branch_and_price

include("cuts/subset_row.jl")
include("pricers/bucket_graph.jl")
include("pricers/initial_routes.jl")
include("cuts/support_graph.jl")
include("cuts/kpath.jl")
include("tools/read_instance.jl")
include("tools/check_solution.jl")
include("tools/merge_edge_variables.jl")

# ── Node selection ────────────────────────────────────────────────────────────

# A user-defined node selection: best-first on a priority drawn at random when the node is
# inserted. It reads nothing from the node, so it is the baseline the other strategies must beat.
struct RandomStrategy <: Vertigo.TreeSearch.AbstractBestFirstStrategy
    rng::Random.Xoshiro
end
RandomStrategy(seed::Integer) = RandomStrategy(Random.Xoshiro(seed))
Vertigo.TreeSearch.get_priority(s::RandomStrategy, ::Vertigo.TreeSearch.SearchNode) = rand(s.rng)

# The strategies of a benchmark run, in order. Built per run so each gets a fresh generator.
node_strategies(seed::Integer) = [
    "depth-first" => Vertigo.TreeSearch.DepthFirstStrategy(),
    "best-first" => Vertigo.TreeSearch.DualBoundBestFirstStrategy(),
    "random" => RandomStrategy(seed),
]

# ── Solve ─────────────────────────────────────────────────────────────────────

# The cut families asked for. Vertigo separates all of them with the CVRPSEP library, except the
# k-path cuts and the subset-row cuts, whose separators are written here. The subset-row cuts make
# the pricing harder: they wait until no other family finds useful cuts.
function cut_families(
    inst, A, arc_vars; capacity_cuts, kpath_cuts, more_cvrpsep_cuts, subset_row_cuts,
    subset_row_per_round, limited_memory
)
    arc_of = Dict(zip(arc_vars, A))
    cvrpsep(name, inequality) = CutFamily(name, CVRPSEPSeparator(
        inequality, arc_of, inst.demand, inst.capacity; depot = DEPOT, max_routes = inst.max_routes
    ))
    families = CutFamily[]
    if capacity_cuts
        push!(families, cvrpsep(:capacity, Vertigo.ROUNDED_CAPACITY))
    end
    if kpath_cuts
        push!(families, CutFamily(:kpath, kpath_separator(SupportGraph(inst, A, arc_vars))))
    end
    if more_cvrpsep_cuts
        push!(families, cvrpsep(:framed, Vertigo.FRAMED_CAPACITY))
        push!(families, cvrpsep(:comb, Vertigo.STRENGTHENED_COMB))
        push!(families, cvrpsep(:multistar, Vertigo.MULTISTAR))
    end
    if subset_row_cuts
        push!(families, CutFamily(
            :subset_row, subset_row_separator(inst; limited_memory);
            level = 2, max_cuts_per_round = subset_row_per_round, cut_type = SubsetRow,
            reads_columns = true
        ))
    end
    return families
end

const CUT_FAMILIES = (:capacity, :kpath, :framed, :comb, :multistar, :subset_row)

# Cuts added by each family, and what the separation cost.
function cut_totals(cut_statistics)
    totals = Dict{Symbol,Float64}()
    for (family, statistics) in cut_statistics
        totals[family] = statistics.cuts
        totals[:separation_calls] = get(totals, :separation_calls, 0.0) + statistics.calls
        totals[:separation_s] = get(totals, :separation_s, 0.0) + statistics.separation_time
    end
    return totals
end

"""
    solve_cvrp(inst; options...) -> (output, routes, totals)

Solve `inst` by branch-cut-and-price.

Returns:
- the `BPOutput` of Vertigo;
- the routes of its incumbent, which `check_solution` has accepted, or `nothing`;
- the statistics of the pricing, the numbers of cuts and the times, summed over the whole search.

The options that are not listed here are those of `RoutePricer`. `integer_objective = false`
makes column generation converge without rounding its bound: `output.root_lp_value` is then the
LP bound of the root, and not any value with the same rounding up.
"""
function solve_cvrp(
    inst::CVRPInstance; strategy = Vertigo.TreeSearch.DualBoundBestFirstStrategy(),
    edge_branching = true, capacity_cuts = true, kpath_cuts = true, more_cvrpsep_cuts = false,
    subset_row_cuts = false, subset_row_per_round = 30, limited_memory = true, cut_rounds = 20,
    min_gap_improvement = 1e-4,
    node_limit = typemax(Int), time_limit = Inf, integer_objective = nothing,
    rmp_heuristic = true, strong_branching = false, log_level = 0, cg_log_level = 0, pricer_options...
)
    seconds = Dict{Symbol,Float64}()    # time spent in each part
    seconds[:model] = @elapsed begin
        model = build_representative_model(inst)
        set_optimizer(model, optimizer_with_attributes(HiGHS.Optimizer, "threads" => 1))
    end
    seconds[:decomposition] = @elapsed decomposition = decompose(model)

    A = arcs(inst)
    K = only(axes(model[:y], 1))
    arc_vars = [model[:x][K, a] for a in A]
    if edge_branching
        merge_edge_variables!(decomposition, A, arc_vars)
    end
    pricer = RoutePricer(inst, A; first_routes = initial_routes(inst), subset_row_cuts, pricer_options...)
    set_pricer!(
        timed(query -> price_routes(pricer, query), seconds, :pricing),
        decomposition, [arc_vars; model[:y][K]]
    )

    branching_strategy = strong_branching ? Vertigo.Branching.MultiPhaseStrongBranching() :
        Vertigo.Branching.MostFractionalBranching()
    config = BranchCutPriceConfig(;
        colgen = ColGenConfig(; silent = log_level == 0 && cg_log_level == 0, integer_objective),
        strategy, node_limit, time_limit, log_level, cg_log_level, rmp_heuristic,
        rmp_time_limit = 10.0, max_cut_rounds = cut_rounds, min_gap_improvement,
        cut_families = cut_families(
            inst, A, arc_vars; capacity_cuts, kpath_cuts, more_cvrpsep_cuts, subset_row_cuts,
            subset_row_per_round, limited_memory
        ),
        branching_strategy
    )
    workspace = BranchCutPriceWorkspace(decomposition, config)
    seconds[:search] = @elapsed output = run_branch_and_price(workspace)
    routes = incumbent_routes(workspace, output.incumbent, decomposition, A, arc_vars)
    if routes !== nothing
        cost = check_solution(inst, routes)
        if !isapprox(cost, output.incumbent.obj_value; atol = 1e-6)
            error("the routes cost $cost, Vertigo announces $(output.incumbent.obj_value)")
        end
    end
    totals = merge(pricer.totals, cut_totals(output.cut_statistics),
        Dict(Symbol(part, :_s) => t for (part, t) in seconds))
    return output, routes, totals
end

# The value of the root LP, or `nothing` if the time limit cut the root: Vertigo then gives the
# value over the columns found so far.
function root_lp_of(output)
    is_cut = output.status == Vertigo.TIME_LIMIT && output.nodes_explored <= 1
    return is_cut ? nothing : output.root_lp_value
end

# `f`, with the time of its calls added to `seconds[part]`.
function timed(f, seconds, part)
    seconds[part] = 0.0
    return function (argument)
        start = time_ns()
        result = f(argument)
        seconds[part] += (time_ns() - start) / 1e9
        return result
    end
end

incumbent_routes(workspace, ::Nothing, decomposition, arcs, arc_vars) = nothing

# The routes of the incumbent, read from its columns: BPOutput gives the columns by index only.
function incumbent_routes(workspace, incumbent, decomposition, arcs, arc_vars)
    arc_of = Dict(
        Vertigo.Reformulation.mapped_subproblem_var(decomposition, var) => a
        for (a, var) in zip(arcs, arc_vars)
    )
    records = Dict(columns(Vertigo.Branching.bp_pool(workspace.ws)))
    routes = Vector{Int}[]
    for (column, count) in incumbent.non_zero_integral
        record = records[column]
        next = Dict{Int,Int}()
        for (var, value) in column_nonzero_entries(record)
            a = get(arc_of, (column_sp_id(record), var), nothing)
            if a !== nothing && value > 0.5
                next[a[1]] = a[2]
            end
        end
        route = [next[DEPOT]]
        while next[last(route)] != DEPOT
            push!(route, next[last(route)])
        end
        append!(routes, fill(route, count))
    end
    return routes
end

# ── Command line ──────────────────────────────────────────────────────────────

# name => (default, description). The type of the default is the one of the option; a `Bool` is a
# flag, `--name` or `--no-name`. The pricing options keep the names of `bgspprc-solve`.
const CLI_OPTIONS = [
    :customers => (0, "keep the first N customers; 0 = all"),
    :fleet => (0, "max routes; 0 = the convention of CVRPLIB for the set"),
    :capacity_cuts => (true, "separate rounded capacity cuts"),
    :kpath_cuts => (true, "separate k-path cuts, k(S) = bin-packing number of S (robust form)"),
    :more_cvrpsep_cuts => (false, "separate framed capacity, strengthened comb and multistar cuts"),
    :subset_row_cuts => (false, "separate subset-row cuts on three customers, which the pricer charges"),
    :subset_row_per_round => (30, "subset-row cuts added per round, the most violated first"),
    :limited_memory => (true, "give the subset-row cuts a small memory, which makes the pricing easier"),
    :cut_rounds => (20, "cut rounds per node"),
    :edge_branching => (true, "branch on edge flows x_ij + x_ji instead of directed arcs"),
    :strong_branching => (false, "probe the candidates before branching, not the most fractional one"),
    :strategy => ("best-first", "node selection: depth-first|best-first|random"),
    :all_strategies => (false, "solve once per node selection strategy, and compare them"),
    :seed => (1, "seed of the random node selection"),
    :node_limit => (typemax(Int), "branch-and-price nodes to explore; 1 = root only"),
    :time_limit => (3600.0, "wall-clock limit of each branch-and-price, in seconds"),
    :log_level => (1, "branch-and-price log: 0 = off, 1 = one line per node, 2 = verbose"),
    :cg_log_level => (0, "column generation log: 0 = off, 1 = one line per iteration"),
    :ng => (8, "ng-neighbourhood size, at most 31; 0 disables"),
    :max_paths => (100, "routes returned per pricing call; 0 = all"),
    :theta => (-1.0e-6, "routes with a reduced cost below this threshold are kept"),
    :stage => ("exact", "stage to start pricing in: heuristic1|heuristic2|exact"),
    :steps => ("10,1", "bucket step sizes S1,S2"),
    :xi => (0.0, "derive the steps from xi = X buckets per vertex (BG2021 6.3); 0 = use --steps"),
    :auto_steps => (false, "per-vertex automatic bucket steps"),
    :mono => (false, "forward labeling only"),
    :parallel => (false, "label with several threads"),
    :stats => (false, "print pricing statistics, summed over all calls"),
    :timing => (false, "print where the time goes"),
    :csv => (false, "print nothing but a CSV table"),
    :version => (false, "print the bgspprc version and exit"),
]

function usage()
    function line((name, (default, description)))
        flag = "--" * replace(String(name), '_' => '-')
        if default isa Bool
            return "  " * rpad(flag, 28) * "$description (default: $(default ? "on" : "off"))"
        end
        shown = default == typemax(Int) ? "no limit" : default
        return "  " * rpad("$flag <$(typeof(default))>", 28) * "$description (default: $shown)"
    end
    return """
        usage: julia --project=. run.jl <instance.vrp> [options]

        options (--name value or --name=value; --no-name turns a flag off):
        $(join(map(line, CLI_OPTIONS), "\n"))"""
end

"""
    parse_args(args) -> (path, options)

Read the command line: the instance file, `nothing` if there is none, and a dictionary with a
value for every option.
"""
function parse_args(args)
    options = Dict{Symbol,Any}(name => default for (name, (default, _)) in CLI_OPTIONS)
    path = nothing
    remaining = copy(args)
    while !isempty(remaining)
        arg = popfirst!(remaining)
        if !startswith(arg, "--")
            path === nothing || error("unexpected argument '$arg'\n\n$(usage())")
            path = arg
        else
            flag, value... = split(arg[3:end], '='; limit = 2)
            name = Symbol(replace(flag, '-' => '_'))
            negated = Symbol(replace(chopprefix(flag, "no-"), '-' => '_'))
            if startswith(flag, "no-") && get(options, negated, nothing) isa Bool
                options[negated] = false
                continue
            end
            haskey(options, name) || error("unknown option '$arg'\n\n$(usage())")
            if options[name] isa Bool
                isempty(value) || error("option '--$flag' takes no value")
                options[name] = true
            else
                if isempty(value)
                    isempty(remaining) && error("option '--$flag' needs a value")
                    push!(value, popfirst!(remaining))
                end
                options[name] = _parse_value(typeof(options[name]), only(value), flag)
            end
        end
    end
    return path, options
end

_parse_value(::Type{String}, text, _) = String(text)

function _parse_value(type, text, flag)
    value = tryparse(type, text)
    value === nothing && error("option '--$flag' expects a value of type $type, got '$text'")
    return value
end

# The keyword arguments of `RoutePricer` from the command line.
function pricer_options(opts)
    stage = Symbol(opts[:stage])
    stage in BGSPPRCC.STAGES || error("--stage must be one of $(join(BGSPPRCC.STAGES, "|"))")
    steps = tryparse.(Float64, split(opts[:steps], ','))
    length(steps) == 2 && all(!isnothing, steps) || error("--steps expects S1,S2")
    from_xi = opts[:xi] > 0    # steps <= 0 are derived from xi
    from_xi && opts[:auto_steps] && error("--xi derives the steps: drop --auto-steps")
    return (;
        ng = opts[:ng], max_paths = opts[:max_paths], theta = opts[:theta], stage,
        bucket_steps = from_xi ? (0.0, 0.0) : (steps[1], steps[2]), xi = opts[:xi],
        auto_steps = opts[:auto_steps], bidirectional = !opts[:mono],
        parallel = opts[:parallel], parallel_bidir = opts[:parallel],
    )
end

const CSV_HEADER = "name,type,n_verts,n_arcs,theta,cost,n_paths,ms,n_buckets,n_labels_created," *
    "n_dominance_checks,n_non_dominated,n_fixed_buckets,n_eliminated_arcs,label_state_bytes," *
    "n_dominance_checks_fw,n_dominance_checks_bw,n_non_dominated_fw,n_non_dominated_bw,strategy"

function print_report(opts, inst, out, totals, theta, elapsed, strategy; header=true)
    t(k) = get(totals, k, 0.0)
    i(k) = round(Int, t(k))
    root = root_lp_of(out)
    if opts[:csv]
        header && println(CSV_HEADER)
        println(join([
            inst.name, "cvrp", i(:n_verts), i(:n_arcs), theta, root, i(:paths), round(1000elapsed; digits=1),
            i(:n_buckets), i(:labels_created), i(:dominance_checks), i(:non_dominated_labels),
            i(:n_fixed_buckets), i(:eliminated_bucket_arcs), i(:label_state_bytes),
            i(:dominance_checks_fw), i(:dominance_checks_bw), i(:non_dominated_fw), i(:non_dominated_bw),
            strategy,
        ], ","))
        return
    end
    println("$(inst.name) [$strategy]: status=$(out.status) nodes=$(out.nodes_explored) root_lp=$root " *
        "primal=$(out.incumbent === nothing ? "-" : out.incumbent.obj_value) time=$(round(elapsed; digits = 2))s")
    if haskey(totals, :separation_calls)
        families = filter(family -> haskey(totals, family), CUT_FAMILIES)
        println("  cuts: ", join(("$family=$(i(family))" for family in families), "  "),
            "  separation calls=$(i(:separation_calls))")
    end
    if opts[:stats]
        println("  pricing calls=$(i(:calls))  paths=$(i(:paths))")
        println("  n_buckets=$(i(:n_buckets))  n_labels_created=$(i(:labels_created))  " *
            "n_dominance_checks=$(i(:dominance_checks))  n_non_dominated=$(i(:non_dominated_labels))")
        println("  n_dominance_checks_fw=$(i(:dominance_checks_fw))  n_dominance_checks_bw=$(i(:dominance_checks_bw))  " *
            "n_non_dominated_fw=$(i(:non_dominated_fw))  n_non_dominated_bw=$(i(:non_dominated_bw))")
        println("  n_fixed_buckets=$(i(:n_fixed_buckets))  n_eliminated_arcs=$(i(:eliminated_bucket_arcs))  " *
            "label_state_bytes=$(i(:label_state_bytes))")
    end
    if opts[:timing]
        seconds(k) = "$(round(t(k); digits = 2)) s"
        println("  model=$(seconds(:model_s))  decomposition=$(seconds(:decomposition_s))  search=$(seconds(:search_s)), of which")
        println("  pricing=$(seconds(:pricing_s))  separation=$(seconds(:separation_s))  " *
            "master and the rest=$(round(t(:search_s) - t(:pricing_s) - t(:separation_s); digits = 2)) s")
        parts = (:forward_labeling_ms, :backward_labeling_ms, :completion_bounds_ms, :concatenation_ms, :path_extraction_ms)
        println("  pricing phases: ", join(("$(chopsuffix(String(k), "_ms"))=$(round(t(k) / 1000; digits = 2)) s" for k in parts), "  "))
    end
end

# In the format of the CVRPLIB solution files, which number the customers from 1.
function print_routes(inst, routes)
    for (r, route) in enumerate(routes)
        println("Route #$r: ", join(route .- 1, " "))
    end
    println("Cost ", round(Int, check_solution(inst, routes)), " (checked)")
end

function print_comparison(results)
    println("\n", rpad("strategy", 13), rpad("status", 22), rpad("nodes", 8), rpad("primal", 12), "time")
    for (strategy, out, elapsed) in results
        primal = out.incumbent === nothing ? "-" : round(out.incumbent.obj_value; digits = 2)
        println(rpad(strategy, 13), rpad(out.status, 22), rpad(out.nodes_explored, 8),
            rpad(primal, 12), round(elapsed; digits = 1), "s")
    end
end

function main(args)
    if "--help" in args || "-h" in args
        println(usage())
        return
    end
    path, opts = parse_args(args)
    if opts[:version]
        println("bgspprc ", BGSPPRCC.version())
        return
    end
    path === nothing && error("missing instance file\n\n$(usage())")
    limit_or_nothing(n) = n == 0 ? nothing : n
    inst = read_cvrp(
        path; customers = limit_or_nothing(opts[:customers]), fleet = limit_or_nothing(opts[:fleet])
    )
    strategies = node_strategies(opts[:seed])
    selected = opts[:all_strategies] ? strategies : filter(s -> s[1] == opts[:strategy], strategies)
    isempty(selected) && error("--strategy must be one of $(join(first.(strategies), "|"))")

    results = []
    for (k, (name, strategy)) in enumerate(selected)
        elapsed = @elapsed (out, routes, totals) = solve_cvrp(
            inst; strategy, node_limit = opts[:node_limit], time_limit = opts[:time_limit],
            log_level = opts[:csv] ? 0 : opts[:log_level],
            cg_log_level = opts[:csv] ? 0 : opts[:cg_log_level],
            capacity_cuts = opts[:capacity_cuts], kpath_cuts = opts[:kpath_cuts],
            subset_row_cuts = opts[:subset_row_cuts],
            subset_row_per_round = opts[:subset_row_per_round],
            limited_memory = opts[:limited_memory],
            more_cvrpsep_cuts = opts[:more_cvrpsep_cuts],
            cut_rounds = opts[:cut_rounds], edge_branching = opts[:edge_branching],
            strong_branching = opts[:strong_branching],
            pricer_options(opts)...
        )
        if out.best_dual_bound == -Inf && !opts[:csv]
            println("The time ran out at the root: no bound is proved.")
        end
        print_report(opts, inst, out, totals, opts[:theta], elapsed, name; header = k == 1)
        if routes !== nothing && !opts[:csv]
            print_routes(inst, routes)
        end
        push!(results, (name, out, elapsed))
    end
    if length(results) > 1 && !opts[:csv]
        print_comparison(results)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
