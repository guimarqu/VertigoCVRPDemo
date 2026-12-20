# Rounded capacity cuts: x(δ(S)) >= 2 ⌈d(S) / Q⌉ for a set S of customers.
#
# Valid: the routes that visit S carry at most Q each, so at least ⌈d(S) / Q⌉ of them do,
# and each one crosses δ(S) at least twice.
# Reference: Laporte, Nobert (1983), "A branch and bound algorithm for the capacitated
# vehicle routing problem", OR Spektrum 5. Separation is heuristic, on the sets of
# `candidate_sets`: not finding a cut does not prove that there is none.

rounded_capacity_separator(g::SupportGraph, counts) =
    set_separator(S -> capacity_bound(g, S), g, counts, :capacity)
