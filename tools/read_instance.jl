# Reader of the CVRPLIB instances (TSPLIB format) and of their solution files.

"""
    read_cvrp(path; customers = nothing, fleet = nothing) -> CVRPInstance

Read a CVRPLIB `.vrp` file, with the depot first.

Inputs:
- `customers`: keep only the first customers, all by default
- `fleet`: use at most this number of vehicles

Distances follow CVRPLIB: `EUC_2D` is rounded to the nearest integer, and the two `EXPLICIT`
instances of set E give a `LOWER_ROW` matrix.

The number of routes follows CVRPLIB too, unless `fleet` or `customers` changes the problem:
exactly the N of `-kN` in the name for the sets A, B, E, F, M and P; free for the set X, where N
is only a lower bound, and for a name without `-kN`.
"""
function read_cvrp(path; customers = nothing, fleet = nothing)
    lines = strip.(readlines(path))
    header(name) = strip(last(split(lines[findfirst(startswith(name), lines)], ':'; limit = 2)))
    n = parse(Int, header("DIMENSION"))
    # The numbers of the lines that follow the title of a section.
    function rows(section)
        start = findfirst(startswith(section), lines) + 1
        stop = findnext(line -> isempty(line) || isletter(first(line)), lines, start)
        return [parse.(Float64, split(line)) for line in lines[start:(stop-1)]]
    end

    dist = if header("EDGE_WEIGHT_TYPE") == "EUC_2D"
        _euclidean_distances([row[2:3] for row in rows("NODE_COORD_SECTION")])
    elseif header("EDGE_WEIGHT_FORMAT") == "LOWER_ROW"
        _lower_row_distances(reduce(vcat, rows("EDGE_WEIGHT_SECTION")), n)
    else
        error("$path: only EUC_2D and LOWER_ROW distances are supported")
    end
    kept = 1:(customers === nothing ? n : customers + 1)
    demand = [row[2] for row in rows("DEMAND_SECTION")[kept]]

    name = first(splitext(basename(path)))
    k = match(r"-k(\d+)$", name)
    min_routes, max_routes = 0, length(kept) - 1
    if k !== nothing && !startswith(name, "X-")
        max_routes = parse(Int, k[1])
        min_routes = customers === nothing ? max_routes : 0
    end
    if fleet !== nothing
        min_routes, max_routes = 0, fleet
    end
    capacity = parse(Float64, header("CAPACITY"))
    return CVRPInstance(name, min_routes, max_routes, capacity, demand, dist[kept, kept])
end

# Nearest integer of TSPLIB, (int)(x + 0.5): halves go up, where `round` goes to even.
_nint(x) = floor(x + 0.5)

_euclidean_distances(points) = [_nint(hypot((p - q)...)) for p in points, q in points]

# The lower triangle row by row: (2, 1), (3, 1), (3, 2), ... The line breaks mean nothing.
function _lower_row_distances(weights, n)
    dist = zeros(n, n)
    pairs = ((i, j) for i in 2:n for j in 1:(i-1))
    for ((i, j), w) in zip(pairs, weights)
        dist[i, j] = dist[j, i] = w
    end
    return dist
end

"""
    read_solution(path) -> (routes, cost)

Read a CVRPLIB `.sol` file: the routes as vectors of vertices, depot excluded, and the cost
written in the file. The file numbers the customers from 1, and the instance from 2.
"""
function read_solution(path)
    lines = strip.(readlines(path))
    routes = [
        parse.(Int, split(last(split(line, ':')))) .+ 1
        for line in lines if startswith(line, "Route")
    ]
    cost = parse(Float64, last(split(only(filter(startswith("Cost"), lines)))))
    return routes, cost
end
