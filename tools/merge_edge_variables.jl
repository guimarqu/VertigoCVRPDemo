# Workaround for Vertigo.jl#105, the only place of the demo that touches Vertigo's internals.

"""
    merge_edge_variables!(decomposition, arcs, arc_vars)

Make Vertigo branch on the edges {i, j} instead of the arcs (i, j).

The distances are symmetric, so a route and its reverse are the same: branching on an arc
leaves the other direction free and hardly moves the bound (Costa, Contardo, Desaulniers,
2019, section 3.3.1). Vertigo branches on original variables, and sums the subproblem
variables that map to the same one. Mapping both arcs of an edge to the variable of the arc
(min, max) makes that variable stand for the flow x_ij + x_ji in the branching constraints,
in the reduced costs and in the solution that the cut separators receive.

Vertigo has no API to do this: the function writes into the mapping.
"""
function merge_edge_variables!(decomposition, arcs, arc_vars)
    var_of = Dict(zip(arcs, arc_vars))
    for ((i, j), var) in zip(arcs, arc_vars)
        if i > j
            location = Vertigo.Reformulation.mapped_subproblem_var(decomposition, var)
            decomposition.mapping.inverse[location] = var_of[(j, i)]
        end
    end
    return decomposition
end
