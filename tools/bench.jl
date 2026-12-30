# Benchmark against the best known solutions of CVRPLIB.
#
#   tools/fetch_instances.sh
#   julia --project=. tools/bench.jl --set quick|full [options]
#
# Options:
#   --time-limit S     seconds per solve (default: 100 for quick, 3600 for full)
#   --threads N        1 = sequential pricing (default); more = threaded pricing
#   --memory-gb N      memory of each process (default: 32)
#   --x-max-n N        largest number of customers of the X instances of `full` (default: 200)
#   --instances A,B    these instances only, instead of a set
#
# Each instance is solved three times: the root without cuts and the root with cuts, both without
# rounding the bounds and with a quarter of the time limit, then the whole tree.
#
# An instance runs in a process of its own. A single pricing call can take more than the time
# limit, which Vertigo checks between the calls, or more than the memory. The process is then
# stopped, or fails, and the row keeps what was measured before. Its status is then KILLED (too
# long), OUT_OF_MEMORY, or CRASHED (by a signal: the usual end of a process short of memory).
#
# The results go to results/, one row per instance. The run fails if a solution is refused by
# tools/check_solution.jl, or if a bound or a solution contradicts an optimum of CVRPLIB.

using Dates
using Serialization

include("../run.jl")

const ROOT = joinpath(@__DIR__, "..")
const QUICK = ["A-n32-k5", "A-n33-k6", "A-n39-k5", "P-n23-k8", "P-n40-k5"]
const COLUMNS = [
    :instance, :n, :m, :status, :time_s, :root_lp, :root_time_s, :dual_bound, :primal_bound,
    :bks, :bks_optimal, :gap_pct, :gap_to_bks_pct, :nodes, :vertigo_version, :julia_version, :cpu,
    :root_lp_no_cuts, :root_gap_no_cuts_pct, :root_gap_pct, :published_root, :published_root_gap_pct,
]

# The rows of a CSV file as dictionaries. Only the last column may be quoted.
function read_csv(path)
    header, lines... = split.(readlines(path), ',')
    return [Dict(Symbol(k) => String(v) for (k, v) in zip(header, line)) for line in lines]
end

# The instances of a set, from benchmark/bks.csv.
function bench_instances(bks, set, x_max_n)
    if set == "quick"
        return QUICK
    elseif set == "full"
        size(name) = parse(Int, match(r"-n(\d+)-", name)[1]) - 1
        names = [r[:instance] for r in values(bks) if r[:set] != "X" || size(r[:instance]) <= x_max_n]
        return sort!(names; by = name -> (first(name), size(name), name))
    end
    error("--set must be quick or full, got '$set'")
end

percent(value, reference) = 100 * (value - reference) / reference

# The LP value of the root; `nothing` if the time limit stopped it.
function root_bound(inst; options...)
    elapsed = @elapsed (output, _, _) = solve_cvrp(
        inst; node_limit = 1, integer_objective = false, rmp_heuristic = false, options...
    )
    return root_lp_of(output), elapsed
end

# Share of the time limit given to each of the two root runs.
const ROOT_SHARE = 0.25

# The version of Vertigo that runs, with its commit when it is a local checkout.
function vertigo_version()
    version, folder = string(pkgversion(Vertigo)), pkgdir(Vertigo)
    if ispath(joinpath(folder, ".git"))
        commit = readchomp(`git -C $folder describe --always --dirty --exclude "*"`)
        return "$version+$commit"
    end
    return version
end

# Measure one instance, in its own process. `save` is called with the row after each step.
function measure(save, bks_row, published; time_limit, parallel)
    name, bks = bks_row[:instance], parse(Float64, bks_row[:value])
    inst = read_cvrp(joinpath(ROOT, "instances", bks_row[:set], "$name.vrp"))
    root_gap(bound) = bound === nothing ? nothing : -percent(bound, bks)
    row = Dict{Symbol,Any}(column => nothing for column in COLUMNS)
    merge!(row, Dict(
        :instance => name, :n => n_customers(inst),
        :m => inst.min_routes == inst.max_routes ? inst.max_routes : nothing,
        :status => "KILLED", :bks => bks, :bks_optimal => bks_row[:proved] == "true",
        :published_root => published, :published_root_gap_pct => root_gap(published),
        :vertigo_version => vertigo_version(),
        :julia_version => string(VERSION), :cpu => first(Sys.cpu_info()).model,
    ))
    save(row)
    # Compile on the example, outside the measures.
    example = read_cvrp(joinpath(ROOT, "instances", "example.vrp"))
    root_bound(example)
    solve_cvrp(example)

    threads = (; parallel, parallel_bidir = parallel)
    root_options = (; time_limit = ROOT_SHARE * time_limit, threads...)
    try
        row[:root_lp_no_cuts], _ =
            root_bound(inst; capacity_cuts = false, kpath_cuts = false, root_options...)
        row[:root_gap_no_cuts_pct] = root_gap(row[:root_lp_no_cuts])
        save(row)
        row[:root_lp], row[:root_time_s] = root_bound(inst; root_options...)
        row[:root_gap_pct] = root_gap(row[:root_lp])
        save(row)
        # `solve_cvrp` checks the routes.
        row[:time_s] = @elapsed (output, routes, _) = solve_cvrp(inst; time_limit, threads...)
        row[:status], row[:nodes] = string(output.status), output.nodes_explored
        # The bound is `-Inf` when none is proved.
        row[:dual_bound] = isfinite(output.best_dual_bound) ? output.best_dual_bound : nothing
        if routes !== nothing
            row[:primal_bound] = check_solution(inst, routes)
            if row[:dual_bound] !== nothing
                row[:gap_pct] = percent(row[:primal_bound], row[:dual_bound])
            end
            row[:gap_to_bks_pct] = percent(row[:primal_bound], bks)
        end
    catch exception
        if !occursin("bad_alloc", sprint(showerror, exception)) && !(exception isa OutOfMemoryError)
            rethrow()
        end
        row[:status] = "OUT_OF_MEMORY"
    end
    save(row)
    return row
end

# Run `measure` in a process with a limit on its memory and its duration.
function measure_in_process(name, options, time_limit)
    row_file = tempname()
    memory_kb = round(Int, parse(Float64, options["memory-gb"]) * 2^20)
    worker = `$(Base.julia_cmd()) --project=$ROOT $(@__FILE__) --worker $name --row-file $row_file
        --time-limit $time_limit --threads $(options["threads"])`
    process = run(
        pipeline(`bash -c 'ulimit -v "$0"; exec "$@"' $memory_kb $worker`; stdout, stderr); wait = false
    )
    # One minute to load the code, one to compile, and some room for the last pricing call.
    wall_limit = (1 + 2 * ROOT_SHARE) * time_limit + 180
    killed = Ref(false)
    timer = Timer(wall_limit) do _
        killed[] = true
        kill(process, Base.SIGKILL)
    end
    wait(process)
    close(timer)
    if process.exitcode != 0 && process.termsignal == 0
        # An exception: a refused solution, for instance. A lack of memory is not one.
        error("$name: the benchmark process failed")
    end
    row = deserialize(row_file)
    rm(row_file)
    if process.termsignal != 0 && !killed[]
        row[:status] = "CRASHED"
    end
    return row
end

function check_against_bks(row)
    dual, primal = something(row[:dual_bound], -Inf), something(row[:primal_bound], Inf)
    if row[:bks_optimal] && (dual > row[:bks] + 1e-6 || primal < row[:bks] - 1e-6)
        error("$(row[:instance]): the bounds [$dual, $primal] contradict the optimum $(row[:bks])")
    end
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

# The result table for one set.
function print_table(rows)
    shown = [:instance, :bks, :root_lp_no_cuts, :root_lp, :published_root, :dual_bound,
        :primal_bound, :gap_pct, :nodes, :status, :time_s]
    short(v) = v isa Float64 ? cell(round(v; digits = 2)) : cell(v)
    println("\n| ", join(shown, " | "), " |\n|", repeat("---|", length(shown)))
    for row in rows
        println("| ", join((short(row[c]) for c in shown), " | "), " |")
    end
    solved = count(row -> row[:status] == "OPTIMAL", rows)
    println("\n$solved of $(length(rows)) solved to optimality.")
    # Two means are only comparable over the same instances.
    print_mean_gaps(rows, "without cuts" => :root_gap_no_cuts_pct, "with cuts" => :root_gap_pct)
    print_mean_gaps(rows, "with cuts" => :root_gap_pct, "published" => :published_root_gap_pct)
end

# Mean root gaps to the BKS over the instances where all the bounds are known.
function print_mean_gaps(rows, bounds...)
    complete = filter(row -> all(row[c] !== nothing for (_, c) in bounds), rows)
    if !isempty(complete)
        means = ("$(abs(round(sum(row[c] for row in complete) / length(complete); digits = 2)))% $label"
                 for (label, c) in bounds)
        println("Mean root gap over $(length(complete)) instances: ", join(means, ", "), ".")
    end
end

function bench_options(args)
    options = Dict("set" => "quick", "threads" => "1", "x-max-n" => "200", "memory-gb" => "32")
    for (flag, value) in Iterators.partition(args, 2)
        name = chopprefix(flag, "--")
        known = [collect(keys(options)); "time-limit"; "instances"; "worker"; "row-file"]
        name in known || error("unknown option $flag")
        options[name] = value
    end
    return options
end

function bench(args)
    options = bench_options(args)
    bks = Dict(row[:instance] => row for row in read_csv(joinpath(ROOT, "benchmark", "bks.csv")))
    time_limit = parse(Float64, get(options, "time-limit", options["set"] == "full" ? "3600" : "100"))
    if haskey(options, "worker")
        published = Dict(
            row[:instance] => parse(Float64, row[:root_bound])
            for row in read_csv(joinpath(ROOT, "instances", "published_root_bounds.csv"))
        )
        name = options["worker"]
        parallel = parse(Int, options["threads"]) > 1
        measure(bks[name], get(published, name, nothing); time_limit, parallel) do row
            serialize(options["row-file"], row)
        end
        return
    end

    set = haskey(options, "instances") ? "selection" : options["set"]
    names = set == "selection" ? split(options["instances"], ',') :
        bench_instances(bks, set, parse(Int, options["x-max-n"]))
    mkpath(joinpath(ROOT, "results"))
    stamp = Dates.format(now(UTC), "yyyymmddTHHMMSSZ")
    if set == "selection"
        set = "selection-$(getpid())"    # several selections can run at the same time
    end
    path = joinpath(ROOT, "results", "$stamp-$set")
    rows = Dict{Symbol,Any}[]
    open("$path.csv", "w") do io
        println(io, join(COLUMNS, ","))
        for name in names
            row = measure_in_process(name, options, time_limit)
            check_against_bks(row)
            push!(rows, row)
            println(io, join((cell(row[c]) for c in COLUMNS), ","))
            flush(io)
            println("$name: $(row[:status]), [$(cell(row[:dual_bound])), $(cell(row[:primal_bound]))], ",
                "BKS $(row[:bks]), $(cell(row[:nodes])) nodes, $(cell(row[:time_s])) s")
            flush(stdout)
        end
    end
    write_json("$path.json", rows)
    for set in unique(first(row[:instance]) for row in rows)
        println("\n### Set $set")
        print_table(filter(row -> first(row[:instance]) == set, rows))
    end
    println("\nWritten to results/$stamp-$set.{csv,json}")
end

if abspath(PROGRAM_FILE) == @__FILE__
    bench(ARGS)
end
