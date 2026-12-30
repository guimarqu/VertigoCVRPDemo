# k-path cuts, in their robust form: x(δ(S)) >= 2 k(S), where k(S) is the minimum number of
# vehicles that can serve S. Here k(S) is the bin-packing number of the demands of S.
#
# Valid: the customers of S visited by one route fit in one vehicle, so the routes that visit
# S give a packing of S, and there are at least k(S) of them. A lower bound on k(S) is valid too.
# The family only returns a cut where k(S) > ⌈d(S) / Q⌉: otherwise it is the rounded capacity cut.
# Reference: Kohl, Desrosiers, Madsen, Solomon, Soumis (1999), "2-path cuts for the vehicle
# routing problem with time windows", Transportation Science 33(1).

function kpath_separator(g::SupportGraph, counts)
    return set_separator(g, counts, :kpath) do S
        k_capacity = capacity_bound(g, S)
        k = bin_packing_bound(g.demand[S], g.capacity, k_capacity)
        return k > k_capacity ? k : nothing
    end
end

"""
    bin_packing_bound(sizes, capacity, k0) -> Int

Return the smallest `k >= k0` such that `sizes` is not proved to need more than `k` bins: the
bin-packing number when the search ends within its budget, a valid lower bound otherwise.
"""
function bin_packing_bound(sizes, capacity, k0)
    sorted = sort(sizes; rev = true)
    k = k0
    while _fits_in_bins(sorted, capacity, k) === false
        k += 1
    end
    return k
end

# Whether `sizes` (sorted decreasingly) fit in `k` bins, by depth-first search; `nothing`
# when `node_limit` nodes did not settle it.
function _fits_in_bins(sizes, capacity, k; node_limit = 100_000)
    loads = zeros(k)
    nodes = 0
    function place(i)
        if i > length(sizes)
            return true
        end
        nodes += 1
        if nodes > node_limit
            return nothing
        end
        tried = Float64[]
        for b in 1:k
            # Bins with the same load are interchangeable: try one of them.
            if loads[b] + sizes[i] <= capacity + 1e-9 && !(loads[b] in tried)
                push!(tried, loads[b])
                loads[b] += sizes[i]
                fits = place(i + 1)
                loads[b] -= sizes[i]
                if fits !== false
                    return fits
                end
            end
        end
        return false
    end
    return place(1)
end
