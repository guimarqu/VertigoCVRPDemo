# What the two cut families share: the support graph of a master solution, the customer
# sets to test, and the cut x(δ(S)) >= 2 k(S).
#
# A set S of customers that needs at least k(S) vehicles is entered and left k(S) times:
#     x(δ(S)) >= 2 k(S),   δ(S) = edges with exactly one end in S.
# It is robust: it is linear in the arc variables, so the pricing problem keeps its form.

# Edge {u, v} (u < v) of every arc variable, and the arc variables of every edge.
struct SupportGraph
    demand::Vector{Float64}
    capacity::Float64
    customers::UnitRange{Int}
    edge_of::Dict{VariableRef,Tuple{Int,Int}}
    vars_of_edge::Dict{Tuple{Int,Int},Vector{VariableRef}}
end

# `arc_vars[a]` is the variable of `arcs[a]`.
function SupportGraph(inst::CVRPInstance, arcs, arc_vars)
    edge_of = Dict(var => minmax(a...) for (a, var) in zip(arcs, arc_vars))
    vars_of_edge = Dict{Tuple{Int,Int},Vector{VariableRef}}()
    for (a, var) in zip(arcs, arc_vars)
        push!(get!(vars_of_edge, minmax(a...), VariableRef[]), var)
    end
    return SupportGraph(inst.demand, inst.capacity, customers(inst), edge_of, vars_of_edge)
end

# Flow of each edge in the master solution `x`, a dictionary from arc variables to values.
function edge_flows(g::SupportGraph, x)
    flows = Dict{Tuple{Int,Int},Float64}()
    for (var, val) in x
        e = get(g.edge_of, var, nothing)
        if e !== nothing
            flows[e] = get(flows, e, 0.0) + val
        end
    end
    return flows
end

# Customer sets to test: the connected components of the support graph without the depot, the
# sets grown greedily from each customer along the heaviest edge, and the best of these sets
# after a local search.
function candidate_sets(g::SupportGraph, flows)
    w = Dict(i => Dict{Int,Float64}() for i in g.customers)
    for ((u, v), val) in flows
        if u != DEPOT && val > 1e-6
            w[u][v] = val
            w[v][u] = val
        end
    end
    sets = Set{Vector{Int}}()
    seen = Set{Int}()
    for i in g.customers
        if !(i in seen)
            component = _component(w, i)
            union!(seen, component)
            push!(sets, sort(component))
        end
        _grow_from!(sets, w, i)
    end
    slack(S) = cut_flow(flows, S) - 2 * capacity_bound(g, S)
    most_promising = sort!([(slack(S), S) for S in sets])
    for (_, S) in first(most_promising, MAX_IMPROVED_SETS)
        _improve_set!(sets, g, w, S)
    end
    return sets
end

const MAX_IMPROVED_SETS = 100
const MAX_MOVES = 10

# Tabu search in the spirit of Augerat et al. (1998): add, remove or exchange a customer, always
# taking the move with the smallest slack x(δ(S)) - 2⌈d(S)/Q⌉, even if it is worse than the
# current one, and never moving the same customer twice. Every set met goes to `sets`.
function _improve_set!(sets, g, w, start)
    S = Set(start)
    moved = Set{Int}()
    flow(u, v) = get(w[u], v, 0.0)
    connection = Dict(u => sum((c for (v, c) in w[u] if v in S); init = 0.0) for u in g.customers)
    crossing = sum(2 - connection[u] for u in S)    # x(δ(S)): each customer has degree 2
    load = total_demand(g, S)
    for _ in 1:MAX_MOVES
        # 0 stands for "no customer": an addition has nothing to remove, and conversely.
        outside = [0; [v for v in g.customers if !(v in S) && !(v in moved) && connection[v] > 0]]
        inside = [0; [u for u in S if !(u in moved)]]
        best = (Inf, 0, 0)
        for v in outside, u in inside
            if (v, u) != (0, 0) && !(v == 0 && length(S) == 1)
                new_crossing, new_load = crossing, load
                if v != 0
                    new_crossing += 2 - 2 * connection[v]
                    new_load += g.demand[v]
                end
                if u != 0
                    new_crossing += 2 * connection[u] - 2
                    new_load -= g.demand[u]
                end
                if u != 0 && v != 0
                    new_crossing += 2 * flow(u, v)
                end
                slack = new_crossing - 2 * ceil(new_load / g.capacity - 1e-9)
                best = min(best, (slack, v, u))
            end
        end
        _, v, u = best
        if (v, u) == (0, 0)
            return sets
        end
        for (customer, sign) in ((v, 1), (u, -1))
            if customer != 0
                sign == 1 ? push!(S, customer) : delete!(S, customer)
                push!(moved, customer)
                load += sign * g.demand[customer]
                crossing += sign * (2 - 2 * connection[customer])
                for (neighbour, c) in w[customer]
                    connection[neighbour] += sign * c
                end
            end
        end
        push!(sets, sort!(collect(S)))
    end
    return sets
end

function _component(w, start)
    component, stack = Set([start]), [start]
    while !isempty(stack)
        for v in keys(w[pop!(stack)])
            if !(v in component)
                push!(component, v)
                push!(stack, v)
            end
        end
    end
    return collect(component)
end

# Add to `sets` every set met when growing from `start` by its best connected neighbour.
function _grow_from!(sets, w, start)
    S = [start]
    connection = copy(w[start])    # flow between S and each customer outside S
    while !isempty(connection)
        # The smallest index among the best connected, so that the result is deterministic.
        j = first(argmax(((v, c),) -> (c, -v), collect(connection)))
        delete!(connection, j)
        push!(S, j)
        for (v, c) in w[j]
            if !(v in S)
                connection[v] = get(connection, v, 0.0) + c
            end
        end
        push!(sets, sort(S))
    end
    return sets
end

# x(δ(S)): every customer has degree 2, so it is 2|S| minus twice the flow inside S.
function cut_flow(flows, S)
    inside = 0.0
    for a in eachindex(S), b in (a+1):length(S)
        inside += get(flows, minmax(S[a], S[b]), 0.0)
    end
    return 2 * length(S) - 2 * inside
end

total_demand(g::SupportGraph, S) = sum(g.demand[i] for i in S)

# Number of vehicles needed by the total demand of S.
capacity_bound(g::SupportGraph, S) = ceil(Int, total_demand(g, S) / g.capacity - 1e-9)

# The cut x(δ(S)) >= 2k.
function set_cut(g::SupportGraph, S, k)
    inside = Set(S)
    coefficients = Dict(
        var => 1.0 for ((u, v), vars) in g.vars_of_edge if (u in inside) != (v in inside)
        for var in vars
    )
    return SeparatedCut{VariableRef}(coefficients, MOI.GreaterThan(2.0 * k))
end

"""
    set_separator(vehicles_needed, g, counts, family; max_cuts = 50) -> CustomCutSeparator

Separate `x(δ(S)) >= 2k` over the candidate sets, the most violated first.

Inputs:
- `vehicles_needed`: takes `S` and returns `k`, or `nothing` if the family has no cut for `S`
- `counts`, `family`: the number of cuts found is added to `counts[family]`
- `max_cuts`: number of cuts returned per call
"""
function set_separator(vehicles_needed, g::SupportGraph, counts, family; max_cuts = 50)
    added = Set{Vector{Int}}()
    counts[family] = 0
    return CustomCutSeparator() do x
        flows = edge_flows(g, x)
        violated = Tuple{Float64,Vector{Int},Int}[]
        for S in candidate_sets(g, flows)
            if !(S in added)
                k = vehicles_needed(S)
                if k !== nothing && 2k - cut_flow(flows, S) > 1e-4
                    push!(violated, (2k - cut_flow(flows, S), S, k))
                end
            end
        end
        # Ties are broken by the set, so that the result is deterministic.
        sort!(violated; by = ((violation, S, _),) -> (-violation, S))
        selected = first(violated, max_cuts)
        union!(added, (S for (_, S, _) in selected))
        counts[family] += length(selected)
        return [set_cut(g, S, k) for (_, S, k) in selected]
    end
end
