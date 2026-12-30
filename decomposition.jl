# How the model of `model.jl` splits, for the branch-and-price of Vertigo.

using Vertigo

"""
    build_representative_model(inst) -> Model

The model to decompose. The vehicles are identical: their set holds one representative vehicle
k, which stands for the `min_routes` to `max_routes` vehicles used. JuMP only sees that one, so
`optimize!(model)` does not solve the problem without the decomposition.

`link_vehicles!` is left out. The multiplicity of k counts the routes, and the pricer
(pricers/bucket_graph.jl) builds paths from the depot: it never produces a cycle away from it.
"""
function build_representative_model(inst::CVRPInstance)
    return build_vehicle_model(inst, identical(:vehicles, inst.max_routes; lm = inst.min_routes))
end

# One subproblem per vehicle: its solutions, the columns, are the routes. The master
# chooses the routes that cover the customers.
function decompose(model)
    decomposition, _ = @dantzig_wolfe model begin
        x[k, _] => subproblem(k)
        y[k] => setup(k)             # 1 when the vehicle is used: carries its dual
        flow[k, _] => subproblem(k)
        depart[k] => subproblem(k)
        capacity[k] => subproblem(k)
        cover[_] => master()
    end
    return decomposition
end
