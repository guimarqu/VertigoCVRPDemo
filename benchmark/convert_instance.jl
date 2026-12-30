# Convert CVRPLIB files to the JSON of the benchmark.
#
#   julia --project=benchmark/reference benchmark/convert_instance.jl OUTPUT_DIR FILE.vrp...
#
# The JSON holds the distances and the number of routes, so that a solver does not have to know
# the conventions of CVRPLIB: see `read_cvrp`.

import JSON

if !@isdefined(CVRPInstance)
    include("../model.jl")
end
include("../tools/read_instance.jl")

function write_json(path, inst::CVRPInstance)
    vertices = axes(inst.dist, 1)
    data = (;
        inst.name, inst.min_routes, inst.max_routes, capacity = Int(inst.capacity),
        demand = Int.(inst.demand), distance = [Int.(inst.dist[i, :]) for i in vertices]
    )
    write(path, JSON.json(data), "\n")
    return nothing
end

function main(args)
    output_dir, paths... = args
    for path in paths
        inst = read_cvrp(path)
        write_json(joinpath(output_dir, "$(inst.name).json"), inst)
    end
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
