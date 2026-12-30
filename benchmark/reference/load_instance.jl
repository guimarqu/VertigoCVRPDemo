# The only link between the benchmark and the model: a JSON file in, the unsolved model out.

import JSON

include("model.jl")

function load_instance(path)
    data = JSON.parsefile(path)
    distances = data["distance"]    # one array per vertex, the depot first
    vertices = eachindex(distances)
    return CVRPInstance(
        data["name"], data["min_routes"], data["max_routes"], data["capacity"],
        Float64.(data["demand"]), [Float64(distances[i][j]) for i in vertices, j in vertices]
    )
end

build_model(instance_path::String) = build_model(load_instance(instance_path))
