# A tiny instance, solved by branch-and-price: 6 customers around a depot.
#
#   julia --project=. example.jl        after deps/build.sh, which builds the pricer

include("run.jl")

function example()
    # The depot first, then the customers.
    points = [(6, 5), (3, 5), (0, 0), (12, 9), (12, 1), (8, 0), (9, 6)]
    demand = [0, 5, 2, 3, 3, 4, 2]
    capacity = 10
    distance = [round(hypot((p .- q)...)) for p in points, q in points]

    # From 0 to 6 vehicles.
    inst = CVRPInstance("example", 0, 6, capacity, demand, distance)
    output, routes, _ = solve_cvrp(inst)

    println("Total distance: ", round(Int, output.incumbent.obj_value), ", ", output.status)
    for route in routes
        # Vertex 1 is the depot, so customer 1 is vertex 2.
        println("A vehicle visits customers ", join(route .- 1, ", "),
            " and carries ", sum(demand[route]))
    end
    return nothing
end

example()
