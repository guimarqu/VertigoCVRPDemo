# The point of the complete model that a set of routes stands for.

"""
    route_variables(inst, routes) -> Dict{String,Float64}

The value of every variable of `build_model(inst)`, by name. The first vehicles take the
`routes`, vectors of vertices without the depot, and the others stay at the depot.
"""
function route_variables(inst::CVRPInstance, routes; K = 1:inst.max_routes)
    values = Dict{String,Float64}()
    for k in K
        tour = k <= length(routes) ? [DEPOT; routes[k]; DEPOT] : Int[]
        used = Set(zip(tour[1:end-1], tour[2:end]))
        values["y[$k]"] = isempty(used) ? 0 : 1
        for a in arcs(inst)
            values["x[$k,$a]"] = a in used ? 1 : 0
        end
    end
    for route in routes
        for (i, load) in zip(route, cumsum(inst.demand[route]))
            values["load[$i]"] = load
        end
    end
    return values
end
