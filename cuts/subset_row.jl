# Subset-row cuts on three customers S, with a limited memory M that contains S:
#     sum over the routes r of a_r λ_r <= 1,
# where a_r counts every second visit of r to S, and starts to count again when r visits a customer
# out of M. With every customer in M, a_r = ⌊(number of visits of r to S) / 2⌋.
#
# Valid: each customer is visited once, so at most one route visits two customers of S or more.
# A smaller memory only lowers the coefficients.
# It is not robust: the coefficient depends on the whole route, and not on its arcs one by one.
# The pricer charges the dual in its labels, see bucket_graph.jl. A label only needs the state of
# a cut at the customers of M: the smaller M, the easier the pricing.
# References: Jepsen, Petersen, Spoorendonk, Pisinger (2008), "Subset-row inequalities applied to
# the vehicle-routing problem with time windows", Operations Research 56(2); Pecin, Pessoa,
# Poggi, Uchoa (2017), "Improved branch-cut-and-price for capacitated vehicle routing",
# Mathematical Programming Computation 9(1), for the limited memory.

struct SubsetRow
    customers::NTuple{3,Int}        # the set S
    memory::BitVector               # whether each vertex is in M
end

# `route` lists the customers in the order of the visits.
function Vertigo.non_robust_cut_coefficient(cut::SubsetRow, route)
    coefficient = 0
    is_odd = false
    for i in route
        if !cut.memory[i]
            is_odd = false
        elseif i in cut.customers
            coefficient += is_odd
            is_odd = !is_odd
        end
    end
    return coefficient
end

# Routes that visit a customer twice can use the same arcs in another order, which changes the
# coefficient.
Vertigo.is_same_column(::Type{SubsetRow}, route, other) = route == other

"""
    subset_row_separator(inst; limited_memory) -> separator

Return a separator that tries every set of three customers on the columns of the master solution.
With `limited_memory`, the memory of a cut is small, but large enough for the cut to be as violated as
with every customer in it.
"""
function subset_row_separator(inst::CVRPInstance; limited_memory)
    C = customers(inst)
    triples = [(i, j, k) for i in C for j in C for k in C if i < j < k]
    return function (columns, _node)
        visits = zeros(Int, length(columns), length(inst.demand))
        for (r, (route, _)) in enumerate(columns), i in route
            visits[r, i] += 1
        end
        λ = last.(columns)
        cuts = NonRobustCut{SubsetRow}[]
        for S in triples
            if _activity(visits, λ, S) > 1 + 1e-6
                memory = limited_memory ? _small_memory(S, first.(columns), length(inst.demand)) :
                    trues(length(inst.demand))
                push!(cuts, NonRobustCut(SubsetRow(S, memory), MOI.LessThan(1.0)))
            end
        end
        return cuts
    end
end

# The left-hand side of the cut on S, with every customer in its memory.
function _activity(visits, λ, (i, j, k))
    activity = 0.0
    for r in eachindex(λ)
        activity += λ[r] * ((visits[r, i] + visits[r, j] + visits[r, k]) ÷ 2)
    end
    return activity
end

# S, and for each route the customers between its first and second visits to S, its third and
# fourth ones, and so on.
function _small_memory(S, routes, nb_vertices)
    memory = falses(nb_vertices)
    memory[collect(S)] .= true
    for route in routes
        positions = findall(in(S), route)
        if length(positions) >= 2
            memory[_between_pairs(route, positions, memory)] .= true
        end
    end
    return memory
end

# The customers between the visits paired. With an odd number of visits, one is left out: the one
# that adds the fewest customers to `memory`.
function _between_pairs(route, positions, memory)
    between(paired) = [i for p in 1:2:length(paired) for i in route[paired[p]:paired[p + 1]]]
    if iseven(length(positions))
        return between(positions)
    end
    choices = [between(deleteat!(copy(positions), p)) for p in 1:2:length(positions)]
    return argmin(choice -> count(i -> !memory[i], unique(choice)), choices)
end
