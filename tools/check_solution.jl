# Checker of CVRP solutions. It uses the instance data only, nothing from Vertigo.
#
#   julia --project=. tools/check_solution.jl <instance.vrp> <solution.sol>

if !@isdefined(CVRPInstance)
    include("../model.jl")
    include("read_instance.jl")
end

"""
    check_solution(inst, routes) -> Float64

Return the cost of `routes`, vectors of vertices without the depot. Throws an error if a
customer is not visited exactly once, a vehicle is overloaded, or the number of routes is not
allowed.
"""
function check_solution(inst::CVRPInstance, routes)
    if !(inst.min_routes <= length(routes) <= inst.max_routes)
        error("$(length(routes)) routes, expected $(inst.min_routes) to $(inst.max_routes)")
    end
    visits = sort(reduce(vcat, routes))
    if visits != collect(customers(inst))
        error("the customers are not visited exactly once: $visits")
    end
    for route in routes
        load = sum(inst.demand[i] for i in route)
        if isempty(route) || load > inst.capacity
            error("route $route carries $load, the capacity is $(inst.capacity)")
        end
    end
    return sum(route_cost(inst, route) for route in routes)
end

function route_cost(inst::CVRPInstance, route)
    tour = [DEPOT; route; DEPOT]
    return sum(inst.dist[tour[i], tour[i+1]] for i in 1:length(tour)-1)
end

if abspath(PROGRAM_FILE) == @__FILE__
    routes, announced = read_solution(ARGS[2])
    cost = check_solution(read_cvrp(ARGS[1]), routes)
    println("feasible, $(length(routes)) routes, cost $cost, announced $announced")
    cost == announced || exit(1)
end
