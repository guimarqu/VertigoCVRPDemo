# Reference values without Vertigo, for small instances: enumerate every elementary route that
# respects the capacity (shortest tour of each customer subset, Held-Karp), then solve the
# set-partitioning LP and IP with HiGHS. Time and memory grow with 2^customers.
#
#   julia --project=. tools/reference.jl instances/A-n32-k5.vrp <customers> <fleet>

using HiGHS
if !@isdefined(CVRPInstance)
    include("../model.jl")
    include("read_instance.jl")
end

# The cheapest route of each customer subset that fits in a vehicle: (customers, cost).
function enumerate_routes(inst::CVRPInstance)
    n, d, q = n_customers(inst), inst.dist, inst.demand
    # best[S + 1, i]: cheapest path from the depot that visits the subset S (as bits) and ends
    # at customer i; customer i is vertex i + 1.
    subsets = 1:(1 << n)-1
    best = fill(Inf, 1 << n, n)
    for i in 1:n
        best[(1<<(i-1))+1, i] = d[DEPOT, i+1]
    end
    for S in subsets, i in 1:n
        if isfinite(best[S+1, i])
            for j in 1:n
                if (S >> (j - 1)) & 1 == 0
                    T = S | (1 << (j - 1))
                    best[T+1, j] = min(best[T+1, j], best[S+1, i] + d[i+1, j+1])
                end
            end
        end
    end
    routes = Tuple{Vector{Int},Float64}[]
    for S in subsets
        members = [i + 1 for i in 1:n if (S >> (i - 1)) & 1 == 1]
        if sum(q[members]) <= inst.capacity
            push!(routes, (members, minimum(best[S+1, i-1] + d[i, DEPOT] for i in members)))
        end
    end
    return routes
end

# Value of the set-partitioning problem over `routes`; `nothing` if it is infeasible.
function partition_value(inst::CVRPInstance, routes; integer)
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    @variable(model, λ[eachindex(routes)] >= 0, integer = integer)
    @constraint(model, [i in customers(inst)],
        sum(λ[r] for r in eachindex(routes) if i in first(routes[r])) == 1)
    @constraint(model, inst.min_routes <= sum(λ) <= inst.max_routes)
    @objective(model, Min, sum(last(routes[r]) * λ[r] for r in eachindex(routes)))
    optimize!(model)
    return termination_status(model) == OPTIMAL ? objective_value(model) : nothing
end

"The LP bound over elementary routes, and the optimum, of a small instance."
function reference_values(inst::CVRPInstance)
    routes = enumerate_routes(inst)
    return (;
        routes = length(routes),
        lp = partition_value(inst, routes; integer = false),
        ip = partition_value(inst, routes; integer = true),
    )
end

if abspath(PROGRAM_FILE) == @__FILE__
    path, n, fleet = ARGS[1], parse.(Int, ARGS[2:3])...
    println(reference_values(read_cvrp(path; customers = n, fleet)))
end
