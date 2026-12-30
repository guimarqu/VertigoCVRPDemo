# Do the model and the published values speak of the same problem? In each set, a published
# solution must be feasible for the model, at its published cost. HiGHS also solves a small
# instance, and must find its published optimum again.
#
#   tools/fetch_instances.sh
#   julia --project=benchmark/reference benchmark/check_base.jl

using HiGHS

include("reference/load_instance.jl")
include("convert_instance.jl")
include("route_variables.jl")

const PUBLISHED_SOLUTIONS = ["A/A-n32-k5", "B/B-n31-k5", "E/E-n13-k4", "E/E-n22-k4",
    "F/F-n45-k4", "M/M-n101-k10", "P/P-n16-k8", "X/X-n101-k25"]
# The vehicles are interchangeable, which makes the complete model slow to solve.
const SOLVED = ["E/E-n13-k4"]

original(name, extension) = joinpath(@__DIR__, "..", "instances", "$name.$extension")

function published_value(name)
    for line in eachline(joinpath(@__DIR__, "bks.csv"))
        instance, _, value = split(line, ",")
        if instance == basename(name)
            return parse(Float64, value)
        end
    end
    error("$name is not in bks.csv")
end

# The instance as a solver gets it, through its JSON file.
function through_json(name)
    return mktempdir() do dir
        path = joinpath(dir, "instance.json")
        write_json(path, read_cvrp(original(name, "vrp")))
        return load_instance(path)
    end
end

"The constraints that `values` violates, and its cost."
function evaluate(model, values)
    point = Dict(variable => values[name(variable)] for variable in all_variables(model))
    violated = primal_feasibility_report(model, point; atol = 1e-6)
    return violated, value(variable -> point[variable], objective_function(model))
end

function check_solution_in_model(name)
    inst = through_json(name)
    routes, _ = read_solution(original(name, "sol"))
    # Vehicles that stay at the depot change nothing: leave them out, set X would have 100.
    K = 1:max(length(routes), inst.min_routes)
    violated, cost = evaluate(build_model(inst; K), route_variables(inst, routes; K))
    if !isempty(violated) || length(routes) > inst.max_routes || cost != published_value(name)
        error("$name: cost $cost, published $(published_value(name)), " *
              "$(length(violated)) violated constraints")
    end
    println(name, ": the published solution is feasible and costs ", cost)
    return nothing
end

function check_optimum(name)
    model = build_model(through_json(name))
    set_optimizer(model, HiGHS.Optimizer)
    set_silent(model)
    # The default gap could stop above the optimum.
    set_attribute(model, "mip_rel_gap", 0.0)
    optimize!(model)
    assert_is_solved_and_feasible(model)
    if abs(objective_value(model) - published_value(name)) > 1e-6
        error("$name: the model gives $(objective_value(model)), published $(published_value(name))")
    end
    println(name, ": HiGHS finds the published optimum ", published_value(name))
    return nothing
end

# Customers 2, 3 and 4 form a cycle, away from the depot: every constraint of a single vehicle
# accepts it, `link_vehicles!` must not.
function check_cycle_is_refused()
    dist = Float64[i == j ? 0 : 1 for i in 1:5, j in 1:5]
    inst = CVRPInstance("cycle", 1, 1, 10.0, [0.0, 1, 1, 1, 1], dist)
    used = [(1, 5), (5, 1), (2, 3), (3, 4), (4, 2)]
    values = Dict("x[1,$a]" => Float64(a in used) for a in arcs(inst))
    values["y[1]"] = 1
    violated, _ = evaluate(build_vehicle_model(inst, 1:1), values)
    @assert isempty(violated)

    model = build_model(inst)
    fix.(model[:x], [values["x[1,$a]"] for k in 1:1, a in arcs(inst)]; force = true)
    set_optimizer(model, HiGHS.Optimizer)
    set_silent(model)
    optimize!(model)
    if termination_status(model) != INFEASIBLE
        error("the model accepts a cycle away from the depot")
    end
    println("a cycle away from the depot is refused, whatever the loads")
    return nothing
end

function check_base()
    check_cycle_is_refused()
    foreach(check_solution_in_model, PUBLISHED_SOLUTIONS)
    foreach(check_optimum, SOLVED)
    return nothing
end

check_base()
