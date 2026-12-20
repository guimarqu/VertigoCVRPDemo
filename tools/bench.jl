# Benchmark against the best known solutions of CVRPLIB.
#
#   tools/fetch_instances.sh
#   julia --project=. tools/bench.jl --set quick|full [options]
#
# Options:
#   --time-limit S     seconds per solve (default: 100 for quick, 3600 for full)
#   --threads N        1 = sequential pricing (default); more = threaded pricing
#   --x-max-n N        largest number of customers of the X instances of `full` (default: 200)
#   --instances A,B    these instances only, instead of a set
#
# Each instance is solved three times: the root without cuts, the root with cuts, both without
# rounding the bounds, then the whole tree. The results go to results/, one row per instance.
# The run fails if a solution is refused by tools/check_solution.jl, or if a bound or a solution
# contradicts an optimum of CVRPLIB.

using Dates

include("../run.jl")

const ROOT = joinpath(@__DIR__, "..")
const QUICK = ["A-n32-k5", "A-n33-k6", "A-n39-k5", "P-n23-k8", "P-n40-k5"]
const COLUMNS = [
    :instance, :n, :m, :status, :time_s, :root_lp, :root_time_s, :dual_bound, :primal_bound,
    :bks, :bks_optimal, :gap_pct, :gap_to_bks_pct, :nodes, :vertigo_commit, :julia_version, :cpu,
    :root_lp_no_cuts, :root_gap_no_cuts_pct, :root_gap_pct, :published_root, :published_root_gap_pct,
]

# The rows of a CSV file as dictionaries. Only the last column may be quoted.
function read_csv(path)
    header, lines... = split.(readlines(path), ',')
    return [Dict(Symbol(k) => String(v) for (k, v) in zip(header, line)) for line in lines]
end

# The instances of a set, from bks.csv.
function bench_instances(bks, set, x_max_n)
    if set == "quick"
        return QUICK
    elseif set == "full"
        size(name) = parse(Int, match(r"-n(\d+)-", name)[1]) - 1
        return [r[:instance] for r in bks if r[:set] != "X" || size(r[:instance]) <= x_max_n]
    end
    error("--set must be quick or full, got '$set'")
end

percent(value, reference) = 100 * (value - reference) / reference

# The LP value of the root; `nothing` if the time limit stopped it.
function root_bound(inst; options...)
    elapsed = @elapsed (output, _, _) = solve_cvrp(
        inst; node_limit = 1, integer_objective = false, rmp_heuristic = false, options...
    )
    return output.status == Vertigo.TIME_LIMIT ? nothing : output.root_lp_value, elapsed
end

function bench_row(bks_row, published; time_limit, parallel)
    name, bks = bks_row[:instance], parse(Float64, bks_row[:bks])
    optimal = bks_row[:optimal] == "true"
    inst = read_cvrp(joinpath(ROOT, "instances", bks_row[:set], "$name.vrp"))
    options = (; time_limit, parallel, parallel_bidir = parallel)

    no_cuts, _ = root_bound(inst; capacity_cuts = false, kpath_cuts = false, options...)
    with_cuts, root_time = root_bound(inst; options...)
    # `solve_cvrp` checks the routes.
    elapsed = @elapsed (output, routes, _) = solve_cvrp(inst; options...)

    dual = output.best_dual_bound
    primal = routes === nothing ? nothing : check_solution(inst, routes)
    if optimal && (dual > bks + 1e-6 || something(primal, Inf) < bks - 1e-6)
        error("$name: bounds [$dual, $primal] contradict the optimum $bks")
    end
    root_gap(bound) = bound === nothing ? nothing : -percent(bound, bks)
    return (;
        instance = name, n = n_customers(inst),
        m = inst.min_routes == inst.max_routes ? inst.max_routes : nothing,
        status = output.status, time_s = elapsed, root_lp = with_cuts, root_time_s = root_time,
        dual_bound = dual, primal_bound = primal, bks, bks_optimal = optimal,
        gap_pct = primal === nothing ? nothing : percent(primal, dual),
        gap_to_bks_pct = primal === nothing ? nothing : percent(primal, bks),
        nodes = output.nodes_explored,
        vertigo_commit = readchomp(`git -C $ROOT/../Vertigo rev-parse --short HEAD`),
        julia_version = VERSION, cpu = first(Sys.cpu_info()).model,
        root_lp_no_cuts = no_cuts, root_gap_no_cuts_pct = root_gap(no_cuts),
        root_gap_pct = root_gap(with_cuts), published_root = published,
        published_root_gap_pct = root_gap(published),
    )
end

cell(::Nothing) = ""
cell(value) = string(value)
cell(value::Float64) = string(round(value; digits = 4))

json(value) = "\"$(cell(value))\""
json(::Nothing) = "null"
json(value::Union{Bool,Int}) = string(value)
json(value::Float64) = isfinite(value) ? cell(value) : "null"

function write_json(path, rows)
    object(row) = "  {" * join(("\"$c\": $(json(row[c]))" for c in COLUMNS), ", ") * "}"
    write(path, "[\n", join(object.(rows), ",\n"), "\n]\n")
end

# The table of the README.
function print_table(rows)
    shown = [:instance, :bks, :root_lp_no_cuts, :root_lp, :published_root, :dual_bound,
        :primal_bound, :gap_pct, :nodes, :status, :time_s]
    short(v) = v isa Float64 ? cell(round(v; digits = 2)) : cell(v)
    println("\n| ", join(shown, " | "), " |\n|", repeat("---|", length(shown)))
    for row in rows
        println("| ", join((short(row[c]) for c in shown), " | "), " |")
    end
    gaps(c) = [row[c] for row in rows if row[c] !== nothing]
    mean(c) = isempty(gaps(c)) ? "-" : string(round(sum(gaps(c)) / length(gaps(c)); digits = 2))
    solved = count(row -> row.status == Vertigo.OPTIMAL, rows)
    println("\n$solved of $(length(rows)) solved to optimality. Mean root gap to the BKS: ",
        "$(mean(:root_gap_no_cuts_pct))% without cuts, $(mean(:root_gap_pct))% with cuts, ",
        "$(mean(:published_root_gap_pct))% in the publications (where known).")
end

function bench_options(args)
    options = Dict("set" => "quick", "threads" => "1", "x-max-n" => "200")
    for (flag, value) in Iterators.partition(args, 2)
        name = chopprefix(flag, "--")
        name in ("set", "threads", "x-max-n", "time-limit", "instances") || error("unknown option $flag")
        options[name] = value
    end
    return options
end

function bench(args)
    options = bench_options(args)
    bks = read_csv(joinpath(ROOT, "instances", "bks.csv"))
    published = Dict(
        row[:instance] => parse(Float64, row[:root_bound])
        for row in read_csv(joinpath(ROOT, "instances", "published_root_bounds.csv"))
    )
    set = haskey(options, "instances") ? "selection" : options["set"]
    names = set == "selection" ? split(options["instances"], ',') :
        bench_instances(bks, set, parse(Int, options["x-max-n"]))
    time_limit = parse(Float64, get(options, "time-limit", set == "full" ? "3600" : "100"))
    parallel = parse(Int, options["threads"]) > 1

    # Compile on the example, outside the measures.
    example = read_cvrp(joinpath(ROOT, "instances", "example.vrp"))
    root_bound(example)
    solve_cvrp(example)

    mkpath(joinpath(ROOT, "results"))
    stamp = Dates.format(now(UTC), "yyyymmddTHHMMSSZ")
    path = joinpath(ROOT, "results", "$stamp-$set")
    rows = NamedTuple[]
    open("$path.csv", "w") do io
        println(io, join(COLUMNS, ","))
        for name in names
            bks_row = only(filter(row -> row[:instance] == name, bks))
            row = bench_row(bks_row, get(published, name, nothing); time_limit, parallel)
            push!(rows, row)
            println(io, join((cell(row[c]) for c in COLUMNS), ","))
            flush(io)
            println("$name: $(row.status), [$(row.dual_bound), $(row.primal_bound)], BKS $(row.bks), ",
                "$(row.nodes) nodes, $(round(row.time_s; digits = 1)) s")
            flush(stdout)
        end
    end
    write_json("$path.json", rows)
    print_table(rows)
    println("\nWritten to results/$stamp-$set.{csv,json}")
end

if abspath(PROGRAM_FILE) == @__FILE__
    bench(ARGS)
end
