# Command line of the demo: assembles the model, the pricer, the cuts and the configuration.
#
#   julia --project=. run.jl instances/A-n32-k5.vrp --ng 8 --max-paths 30 --capacity-cuts

using HiGHS
using Random
import MathOptInterface as MOI

include("model.jl")
include("pricers/bucket_graph.jl")
include("cuts/support_graph.jl")
include("cuts/rounded_capacity.jl")
include("cuts/kpath.jl")
include("tools/read_instance.jl")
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

# The separator of the families asked for, or `nothing`.
function cut_separator(graph, counts; capacity_cuts, kpath_cuts)
    families = AbstractCutSeparator[]
    if capacity_cuts
        push!(families, rounded_capacity_separator(graph, counts))
    end
    if kpath_cuts
        push!(families, kpath_separator(graph, counts))
    end
    if isempty(families)
        return nothing
    end
    return CustomCutSeparator() do x
        counts[:cut_rounds] = get(counts, :cut_rounds, 0) + 1
        return reduce(vcat, separate(family, x) for family in families)
    end
end

"""
    solve_cvrp(inst; options...) -> (output, totals)

Solve `inst` by branch-cut-and-price. Returns the `BPOutput` of Vertigo, and the statistics of
the pricing and the numbers of cuts, summed over the whole search.

The options that are not listed here are those of `RoutePricer`.
"""
function solve_cvrp(
    inst::CVRPInstance; strategy = Vertigo.TreeSearch.DualBoundBestFirstStrategy(),
    edge_branching = false, capacity_cuts = false, kpath_cuts = false, cut_rounds = 20,
    node_limit = typemax(Int), time_limit = 180.0, log_level = 0, cg_log_level = 0,
    pricer_options...
)
    model = build_model(inst)
    set_optimizer(model, HiGHS.Optimizer)
    decomposition = decompose(model)

    A = arcs(inst)
    K = only(axes(model[:y], 1))
    arc_vars = [model[:x][K, a] for a in A]
    if edge_branching
        merge_edge_variables!(decomposition, A, arc_vars)
    end
    pricer = RoutePricer(inst, A; pricer_options...)
    set_pricer!(query -> price_routes(pricer, query), decomposition, [arc_vars; model[:y][K]])

    counts = Dict{Symbol,Int}()
    separator = cut_separator(SupportGraph(inst, A, arc_vars), counts; capacity_cuts, kpath_cuts)
    config = BranchCutPriceConfig(;
        colgen = ColGenConfig(silent = log_level == 0 && cg_log_level == 0),
        strategy, node_limit, time_limit, log_level, cg_log_level, rmp_time_limit = 10.0,
        separator, max_cut_rounds = separator === nothing ? 0 : cut_rounds,
        min_gap_improvement = 1e-4
    )
    output = run_branch_and_price(BranchCutPriceWorkspace(decomposition, config))
    return output, merge(pricer.totals, counts)
end

# ── Command line ──────────────────────────────────────────────────────────────

# name => (default, description). The type of the default is the one of the option; an option
# that is `false` by default is a flag. The pricing options keep the names and the defaults
# of `bgspprc-solve`.
const CLI_OPTIONS = [
    :customers => (0, "keep the first N customers; 0 = all"),
    :fleet => (0, "max routes; 0 = the -kN of the file name, else unlimited"),
    :capacity_cuts => (false, "separate rounded capacity cuts"),
    :kpath_cuts => (false, "separate k-path cuts, k(S) = bin-packing number of S (robust form)"),
    :cut_rounds => (20, "cut rounds per node"),
    :edge_branching => (false, "branch on edge flows x_ij + x_ji instead of directed arcs"),
    :strategy => ("best-first", "node selection: depth-first|best-first|random"),
    :all_strategies => (false, "solve once per node selection strategy, and compare them"),
    :seed => (1, "seed of the random node selection"),
    :node_limit => (typemax(Int), "branch-and-price nodes to explore; 1 = root only"),
    :time_limit => (180.0, "wall-clock limit of each branch-and-price, in seconds"),
    :log_level => (1, "branch-and-price log: 0 = off, 1 = one line per node, 2 = verbose"),
    :cg_log_level => (0, "column generation log: 0 = off, 1 = one line per iteration"),
    :ng => (0, "ng-neighbourhood size, at most 31; 0 disables"),
    :max_paths => (1, "routes returned per pricing call; 0 = all"),
    :theta => (-1.0e-6, "routes with a reduced cost below this threshold are kept"),
    :stage => ("exact", "stage to start pricing in: heuristic1|heuristic2|exact"),
    :steps => ("10,1", "bucket step sizes S1,S2"),
    :xi => (0.0, "derive the steps from xi = X buckets per vertex (BG2021 6.3); 0 = use --steps"),
    :auto_steps => (false, "per-vertex automatic bucket steps"),
    :mono => (false, "forward labeling only"),
    :no_parallel => (false, "sequential executor"),
    :no_parallel_bidir => (false, "sequential forward/backward labeling"),
    :stats => (false, "print pricing statistics, summed over all calls"),
    :timing => (false, "print the pricing phase timings, summed over all calls"),
    :csv => (false, "print nothing but a CSV table"),
    :version => (false, "print the bgspprc version and exit"),
]

function usage()
    function line((name, (default, description)))
        flag = "--" * replace(String(name), '_' => '-')
        if default === false
            return "  " * rpad(flag, 28) * description
        end
        shown = default == typemax(Int) ? "no limit" : default
        return "  " * rpad("$flag <$(typeof(default))>", 28) * "$description (default: $shown)"
    end
    return """
        usage: julia --project=. run.jl <instance.vrp> [options]

        options (--name value or --name=value):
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
        parallel = !opts[:no_parallel],
        parallel_bidir = !opts[:no_parallel] && !opts[:no_parallel_bidir],
    )
end

const CSV_HEADER = "name,type,n_verts,n_arcs,theta,cost,n_paths,ms,n_buckets,n_labels_created," *
    "n_dominance_checks,n_non_dominated,n_fixed_buckets,n_eliminated_arcs,label_state_bytes," *
    "n_dominance_checks_fw,n_dominance_checks_bw,n_non_dominated_fw,n_non_dominated_bw,strategy"

function print_report(opts, inst, out, totals, theta, elapsed, strategy; header=true)
    t(k) = get(totals, k, 0.0)
    i(k) = round(Int, t(k))
    root = out.root_lp_value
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
    if haskey(totals, :cut_rounds)
        println("  cuts: capacity=$(i(:capacity))  kpath=$(i(:kpath))  separation calls=$(i(:cut_rounds))")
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
        fw, bw, cb, cc, pe = t(:forward_labeling_ms), t(:backward_labeling_ms), t(:completion_bounds_ms),
        t(:concatenation_ms), t(:path_extraction_ms)
        println("  timing:  fw=$(round(fw; digits = 3))ms  bw=$(round(bw; digits = 3))ms  " *
            "completion=$(round(cb; digits = 3))ms  concat=$(round(cc; digits = 3))ms  " *
            "paths=$(round(pe; digits = 3))ms  sum=$(round(fw + bw + cb + cc + pe; digits = 3))ms")
    end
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
        elapsed = @elapsed (out, totals) = solve_cvrp(
            inst; strategy, node_limit = opts[:node_limit], time_limit = opts[:time_limit],
            log_level = opts[:csv] ? 0 : opts[:log_level],
            cg_log_level = opts[:csv] ? 0 : opts[:cg_log_level],
            capacity_cuts = opts[:capacity_cuts], kpath_cuts = opts[:kpath_cuts],
            cut_rounds = opts[:cut_rounds], edge_branching = opts[:edge_branching],
            pricer_options(opts)...
        )
        print_report(opts, inst, out, totals, opts[:theta], elapsed, name; header = k == 1)
        push!(results, (name, out, elapsed))
    end
    if length(results) > 1 && !opts[:csv]
        print_comparison(results)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
