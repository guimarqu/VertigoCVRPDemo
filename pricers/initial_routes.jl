# First columns of the master: heuristic routes, returned by the first pricing call.
#
# Why: a master without columns covers the customers with expensive artificial variables. The duals
# are then so large that every partial route has a negative reduced cost, and the labeling of
# bucket_graph.jl runs out of time or memory on large instances. A feasible set of routes gives
# duals of the right size from the second call on.
#
# Algorithm: the savings heuristic of Clarke and Wright (1964), "Scheduling of vehicles from a
# central depot to a number of delivery points", Operations Research 12(4), for several values
# of the route shape parameter λ. O(n² log n) for each value.

"""
    savings_routes(inst, λ) -> Vector{Vector{Int}}

Return routes that cover every customer once and respect the capacity; their number may not respect
`min_routes` and `max_routes`. Two routes are merged at their ends in decreasing order of
`c[i, 1] + c[1, j] - λ c[i, j]`, as long as it is positive.
"""
function savings_routes(inst::CVRPInstance, λ)
    c, d = inst.dist, inst.demand
    saving(i, j) = c[i, DEPOT] + c[DEPOT, j] - λ * c[i, j]
    pairs = [(saving(i, j), i, j) for i in customers(inst) for j in customers(inst) if i < j]
    sort!(filter!(p -> p[1] > 0, pairs); rev = true)

    route_of = Dict(i => [i] for i in customers(inst))    # the routes are shared by their customers
    for (_, i, j) in pairs
        a, b = route_of[i], route_of[j]
        at_the_ends = i in (first(a), last(a)) && j in (first(b), last(b))
        if a !== b && at_the_ends && sum(d[a]) + sum(d[b]) <= inst.capacity
            merged = [last(a) == i ? a : reverse(a); first(b) == j ? b : reverse(b)]
            for v in merged
                route_of[v] = merged
            end
        end
    end
    return unique(values(route_of))
end

# The routes of several savings solutions, and the route of each customer alone.
function initial_routes(inst::CVRPInstance)
    routes = [[i] for i in customers(inst)]
    for λ in 0.4:0.2:2.0
        append!(routes, savings_routes(inst, λ))
    end
    return unique(routes)
end
