# Subset-row cuts on three customers S, with full memory:
#     sum over the routes r of ⌊(number of visits of r to S) / 2⌋ λ_r <= 1.
#
# Valid: each customer is visited once, so at most one route visits two customers of S or more.
# It is not robust: the coefficient depends on the whole route, and not on its arcs one by one.
# The pricer charges the dual in its labels, see bucket_graph.jl.
# Reference: Jepsen, Petersen, Spoorendonk, Pisinger (2008), "Subset-row inequalities applied to
# the vehicle-routing problem with time windows", Operations Research 56(2).

struct SubsetRow
    customers::NTuple{3,Int}        # the set S
end

# `visits[i]` is the number of visits to vertex i, up to the last one that the route visits.
function Vertigo.non_robust_cut_coefficient(cut::SubsetRow, visits)
    return sum(get(visits, i, 0) for i in cut.customers) ÷ 2
end

# Two routes with the same arcs visit the same customers.
Vertigo.is_same_column(::Type{SubsetRow}, _visits, _other) = true

# Every set of three customers: Vertigo keeps the cuts that the master solution violates.
function subset_row_separator(inst::CVRPInstance)
    C = customers(inst)
    cuts = [
        NonRobustCut(SubsetRow((i, j, k)), MOI.LessThan(1.0))
        for i in C for j in C for k in C if i < j < k
    ]
    return (_columns, _node) -> cuts
end
