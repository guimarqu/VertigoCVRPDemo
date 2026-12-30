# The capacitated vehicle routing problem (CVRP): instance, JuMP model, decomposition.

using JuMP
using Vertigo

# Vertex 1 is the depot, vertices 2, 3, ... are the customers (CVRPLIB order).
struct CVRPInstance
    name::String
    min_routes::Int          # a solution uses at least this number of identical vehicles
    max_routes::Int          # and at most this one; both are K when K routes are imposed
    capacity::Float64        # Q, load that a vehicle can carry
    demand::Vector{Float64}  # d[i], load to deliver at vertex i (0 at the depot)
    dist::Matrix{Float64}    # c[i, j], cost of going from i to j, symmetric
end

const DEPOT = 1
customers(inst::CVRPInstance) = 2:length(inst.demand)
n_customers(inst::CVRPInstance) = length(inst.demand) - 1

# Arcs (i, j) that a vehicle can use: two customers are linked if both fit in one vehicle.
function arcs(inst::CVRPInstance)
    d, Q = inst.demand, inst.capacity
    A = Tuple{Int,Int}[]
    for j in customers(inst)
        push!(A, (DEPOT, j), (j, DEPOT))
        append!(A, ((i, j) for i in customers(inst) if i != j && d[i] + d[j] <= Q))
    end
    return A
end

function build_model(inst::CVRPInstance)
    C, A = customers(inst), arcs(inst)
    c, d, Q = inst.dist, inst.demand, inst.capacity
    into = Dict(i => [a for a in A if a[2] == i] for i in 1:length(inst.demand))
    out_of = Dict(i => [a for a in A if a[1] == i] for i in 1:length(inst.demand))

    # The vehicles are identical: K holds one representative vehicle k, which stands for
    # the `min_routes` to `max_routes` vehicles used. x[k, a] is written for one of them.
    K = identical(:vehicles, inst.max_routes; lm = inst.min_routes)

    model = Model()
    @variable(model, x[k in K, a in A], Bin)    # vehicle k uses arc a = (i, j)
    @variable(model, y[k in K], Bin)            # vehicle k leaves the depot

    # Minimize the total distance.
    @objective(model, Min, sum(c[a...] * x[k, a] for k in K, a in A))
    # Each customer is visited exactly once.
    @constraint(model, cover[i in C], sum(x[k, a] for k in K, a in into[i]) == 1)
    # A vehicle that enters a customer leaves it.
    @constraint(model, flow[k in K, i in C],
        sum(x[k, a] for a in into[i]) == sum(x[k, a] for a in out_of[i]))
    # A vehicle that is used leaves the depot once.
    @constraint(model, depart[k in K], sum(x[k, a] for a in out_of[DEPOT]) == y[k])
    # A vehicle carries at most Q.
    @constraint(model, capacity[k in K], sum(d[a[2]] * x[k, a] for a in A) <= Q * y[k])
    # Cycles that do not go through the depot are not excluded here: the pricer
    # (pricers/bucket_graph.jl) builds paths from the depot, and never produces one.
    return model
end

# One subproblem per vehicle: its solutions, the columns, are the routes. The master
# chooses the routes that cover the customers.
function decompose(model)
    decomposition, _ = @dantzig_wolfe model begin
        x[k, _] => subproblem(k)
        y[k] => setup(k)             # 1 when the vehicle is used: carries its dual
        flow[k, _] => subproblem(k)
        depart[k] => subproblem(k)
        capacity[k] => subproblem(k)
        cover[_] => master()
    end
    return decomposition
end
