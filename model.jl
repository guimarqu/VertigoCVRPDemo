# The capacitated vehicle routing problem (CVRP): the instance and the JuMP model.

using JuMP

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

"""
    build_model(inst; K = 1:inst.max_routes) -> Model

The complete model, without a solver. `K` is the set of vehicles.
"""
function build_model(inst::CVRPInstance; K = 1:inst.max_routes)
    model = build_vehicle_model(inst, K)
    link_vehicles!(model, inst)
    return model
end

"""
    build_vehicle_model(inst, K) -> Model

Each vehicle of `K` leaves the depot, visits customers and comes back, with at most `Q` on board.
Together, they visit every customer.
"""
function build_vehicle_model(inst::CVRPInstance, K)
    C, A = customers(inst), arcs(inst)
    c, d, Q = inst.dist, inst.demand, inst.capacity
    into = Dict(i => [a for a in A if a[2] == i] for i in 1:length(inst.demand))
    out_of = Dict(i => [a for a in A if a[1] == i] for i in 1:length(inst.demand))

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
    return model
end

"""
    link_vehicles!(model, inst)

Add what the vehicles alone do not say: no cycle away from the depot, and enough routes.
"""
function link_vehicles!(model, inst::CVRPInstance)
    C, A = customers(inst), arcs(inst)
    d, Q = inst.demand, inst.capacity
    x, y = model[:x], model[:y]
    K = only(axes(y))

    # Load of the vehicle that visits i, when it leaves i, if it picks up the demands.
    @variable(model, d[i] <= load[i in C] <= Q)
    # The load grows along a route. Demands are positive, so it cannot grow around a cycle.
    @constraint(model, growth[(i, j) in A; i != DEPOT && j != DEPOT],
        load[j] >= load[i] + d[j] - Q * (1 - sum(x[k, (i, j)] for k in K)))
    # Some sets of CVRPLIB impose the number of routes.
    @constraint(model, fleet, sum(y[k] for k in K) >= inst.min_routes)
    return nothing
end
