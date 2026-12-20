# Reader of the CVRPLIB instances, in TSPLIB format.

"""
    read_cvrp(path; customers = nothing, fleet = nothing) -> CVRPInstance

Read a CVRPLIB `.vrp` file with `EUC_2D` distances and the depot first.

Inputs:
- `customers`: keep only the first customers, all by default
- `fleet`: number of vehicles, by default the `-kN` of the file name, else one per customer

Distances are rounded to the nearest integer, the convention of CVRPLIB.
"""
function read_cvrp(path; customers = nothing, fleet = nothing)
    lines = strip.(readlines(path))
    header(name) = strip(last(split(lines[findfirst(startswith(name), lines)], ':'; limit = 2)))
    n = parse(Int, header("DIMENSION"))
    function rows(section)
        start = findfirst(startswith(section), lines)
        return [parse.(Float64, split(line)) for line in lines[(start+1):(start+n)]]
    end
    kept = 1:(customers === nothing ? n : customers + 1)
    points = [row[2:3] for row in rows("NODE_COORD_SECTION")[kept]]
    demand = [row[2] for row in rows("DEMAND_SECTION")[kept]]
    dist = [_nint(hypot((p - q)...)) for p in points, q in points]

    name = first(splitext(basename(path)))
    k = match(r"-k(\d+)", name)
    default_fleet = k === nothing ? length(kept) - 1 : parse(Int, k[1])
    return CVRPInstance(
        name, something(fleet, default_fleet), parse(Float64, header("CAPACITY")), demand, dist
    )
end

# Nearest integer of TSPLIB, (int)(x + 0.5): halves go up, where `round` goes to even.
_nint(x) = floor(x + 0.5)
