# Tests of the demo. The pricer library must be built first (deps/build.sh).
#
#   julia --project=. test/runtests.jl

using Test

include("../run.jl")
include("../tools/reference.jl")

const A_N32_K5 = joinpath(@__DIR__, "..", "instances", "A-n32-k5.vrp")

const EXAMPLE = joinpath(@__DIR__, "..", "instances", "example.vrp")

# Proved optimal by CVRPLIB, cost 784.
const A_N32_K5_OPTIMUM = [
    [22, 32, 20, 18, 14, 8, 27], [13, 2, 17, 31], [28, 25],
    [30, 19, 9, 10, 23, 16, 11, 26, 6, 21], [15, 29, 12, 5, 24, 3, 4, 7],
]

# Values measured with the code of commit 922e83b, before the demo was split into files. Commit
# ee8f207 reproduces them all to 1e-9. The root without cuts was then 757.98541...: column
# generation stopped once its bound rounded up to 758. The test asks for the LP value itself.
@testset "same values as before the restructuring" begin
    options = (; ng = 8, max_paths = 30, capacity_cuts = false, kpath_cuts = false)
    small = read_cvrp(A_N32_K5; customers = 12, fleet = 2)
    full = read_cvrp(A_N32_K5; fleet = 5)

    @testset "12 customers, edge branching = $edge_branching" for edge_branching in (false, true)
        output, _, _ = solve_cvrp(small; edge_branching, options...)
        @test output.status == Vertigo.OPTIMAL
        @test output.root_lp_value ≈ 410.5 atol = 1e-9
        @test output.incumbent.obj_value ≈ 416 atol = 1e-9
    end
    @testset "root of A-n32-k5, without cuts" begin
        output, _, _ = solve_cvrp(full; node_limit = 1, integer_objective = false, options...)
        @test output.root_lp_value ≈ 757.98333333333 atol = 1e-9
    end
    @testset "A-n32-k5, with cuts" begin
        output, _, totals = solve_cvrp(
            full; options..., capacity_cuts = true, kpath_cuts = true, edge_branching = false
        )
        @test output.status == Vertigo.OPTIMAL
        # 781.7 at the time: the local search of `candidate_sets` finds more cuts.
        @test 781.7 - 1e-9 <= output.root_lp_value <= 784 + 1e-9
        @test output.incumbent.obj_value ≈ 784 atol = 1e-9
        @test totals[:kpath] == 0
    end
    @testset "reference on 12 customers" begin
        values = reference_values(small)
        @test values.routes == 3075
        @test values.lp ≈ 410.5 atol = 1e-9
        @test values.ip ≈ 416 atol = 1e-9
    end
end

@testset "example" begin
    inst = read_cvrp(EXAMPLE)
    reference = reference_values(inst)
    @test reference.lp ≈ 45 atol = 1e-9
    @test reference.ip ≈ 47 atol = 1e-9
    root, _, _ = solve_cvrp(
        inst; node_limit = 1, integer_objective = false, capacity_cuts = false, kpath_cuts = false
    )
    @test root.root_lp_value ≈ 45 atol = 1e-9
    output, routes, _ = solve_cvrp(inst)
    @test output.status == Vertigo.OPTIMAL
    @test output.root_lp_value ≈ 47 atol = 1e-9
    @test check_solution(inst, routes) == 47
end

@testset "reader" begin
    inst = read_cvrp(A_N32_K5)
    @test (inst.min_routes, inst.max_routes) == (5, 5)
    @test n_customers(inst) == 31
    @test inst.dist[1, 2] == 35              # (82, 76) to (96, 44): 34.93
    @test _nint(2.5) == 3                    # `round` would give 2
    @test _lower_row_distances([1.0, 2, 3], 3) == [0 1 2; 1 0 3; 2 3 0]
    @test read_cvrp(EXAMPLE).min_routes == 0 # no -kN in the name: free number of routes
end

@testset "checker" begin
    inst = read_cvrp(A_N32_K5)
    @test check_solution(inst, A_N32_K5_OPTIMUM) == 784
    missing_customer = [A_N32_K5_OPTIMUM[1][2:end], A_N32_K5_OPTIMUM[2:end]...]
    @test_throws "exactly once" check_solution(inst, missing_customer)
    @test_throws "4 routes" check_solution(inst, A_N32_K5_OPTIMUM[1:4])
    # The demands add up to 410, so five routes cannot all carry at most 80.
    tight = CVRPInstance(inst.name, 5, 5, 80.0, inst.demand, inst.dist)
    @test_throws "carries" check_solution(tight, A_N32_K5_OPTIMUM)
end

# Cheapest elementary route for the given costs, as a MIP: the subproblem of model.jl, plus the
# loads that exclude the cycles out of the depot.
function cheapest_route_mip(inst, A, arc_cost, route_cost)
    d, Q = inst.demand, inst.capacity
    mip = Model(HiGHS.Optimizer)
    set_silent(mip)
    @variable(mip, x[A], Bin)
    @variable(mip, d[i] <= load[i in customers(inst)] <= Q)
    @constraint(mip, sum(x[a] for a in A if a[1] == DEPOT) == 1)
    for i in customers(inst)
        @constraint(mip, sum(x[a] for a in A if a[2] == i) == sum(x[a] for a in A if a[1] == i))
        @constraint(mip, sum(x[a] for a in A if a[2] == i) <= 1)
    end
    for (i, j) in A
        if i != DEPOT && j != DEPOT
            @constraint(mip, load[j] >= load[i] + d[j] - Q * (1 - x[(i, j)]))
        end
    end
    @objective(mip, Min, route_cost + sum(c * x[a] for (a, c) in zip(A, arc_cost)))
    optimize!(mip)
    @test termination_status(mip) == OPTIMAL
    return objective_value(mip)
end

@testset "pricer against a MIP, random costs" begin
    inst = read_cvrp(A_N32_K5; customers = 8)
    A = arcs(inst)
    rng = Random.Xoshiro(1)
    for _ in 1:10
        # The route is always worth it: the pricer only returns negative reduced costs.
        duals = 60 .* rand(rng, length(inst.demand))
        arc_cost = [inst.dist[a...] - duals[a[2]] for a in A]
        query = OracleQuery([arc_cost; -100.0], MOI.MIN_SENSE)
        optimum = cheapest_route_mip(inst, A, arc_cost, -100.0)

        # With every customer in every neighbourhood, the ng-routes are elementary.
        answer = price_routes(RoutePricer(inst, A; ng = 8), query)
        @test answer.bound ≈ optimum atol = 1e-6
        @test minimum(sum(query.costs .* s) for s in answer.solutions) ≈ optimum atol = 1e-6
        # Fewer neighbours give a relaxation.
        @test price_routes(RoutePricer(inst, A; ng = 2), query).bound <= optimum + 1e-6
    end
    @test isempty(price_routes(RoutePricer(inst, A), OracleQuery(ones(length(A) + 1), MOI.MIN_SENSE)).solutions)
end

# A run cut by the time limit must not claim anything false, wherever the cut falls.
@testset "time limit, strong branching = $strong_branching" for strong_branching in (false, true)
    inst = read_cvrp(joinpath(@__DIR__, "..", "instances", "A-n32-k5.vrp"); customers = 16, fleet = 3)
    optimum = solve_cvrp(inst; strong_branching)[1].incumbent.obj_value
    # Without cuts the tree has many nodes, so the limits fall at the root and after it.
    for time_limit in [0.0; 10 .^ range(-3, 0; length = 25)]
        output, routes, _ = solve_cvrp(
            inst; time_limit, strong_branching, capacity_cuts = false, kpath_cuts = false
        )
        @test output.best_dual_bound <= optimum + 1e-6
        @test output.status in (Vertigo.OPTIMAL, Vertigo.TIME_LIMIT)
        if output.status == Vertigo.OPTIMAL
            @test check_solution(inst, routes) == optimum
        end
        if time_limit == 0
            @test output.best_dual_bound == -Inf
        end
    end
end

@testset "initial routes" begin
    inst = read_cvrp(A_N32_K5)
    for λ in (0.4, 1.0, 2.0)
        free = CVRPInstance(inst.name, 1, 31, inst.capacity, inst.demand, inst.dist)
        # The checker accepts them: every customer once, capacity respected.
        @test 784 <= check_solution(free, savings_routes(inst, λ)) < 1200
    end
    A = arcs(inst)
    pricer = RoutePricer(inst, A; first_routes = [[2, 3], [4]])
    query = OracleQuery(zeros(length(A) + 1), MOI.MIN_SENSE)
    answer = price_routes(pricer, query)
    @test answer.bound == -Inf
    @test [sum(inst.dist[a...] * v for (a, v) in zip(A, s)) for s in answer.solutions] ==
        [route_cost(inst, [2, 3]), route_cost(inst, [4])]
    @test isempty(price_routes(pricer, query).solutions)    # then it solves the problem
end

@testset "cuts are satisfied by an optimal solution" begin
    inst = read_cvrp(A_N32_K5)
    A = arcs(inst)
    arc_vars = @variable(Model(), [A]).data
    graph = SupportGraph(inst, A, arc_vars)
    flows = Dict{Tuple{Int,Int},Float64}()
    for route in A_N32_K5_OPTIMUM
        tour = [DEPOT; route; DEPOT]
        for e in zip(tour[1:end-1], tour[2:end])
            flows[minmax(e...)] = get(flows, minmax(e...), 0.0) + 1
        end
    end
    x = Dict(first(vars) => flows[e] for (e, vars) in graph.vars_of_edge if haskey(flows, e))
    root = Vertigo.NodeInfo{VariableRef}(0, 1, [])
    families = cut_families(
        inst, A, arc_vars;
        capacity_cuts = true, kpath_cuts = true, more_cvrpsep_cuts = true
    )
    @testset "$(family.name)" for family in families
        @test isempty(family.separator(x, root))
    end

    rng = Random.Xoshiro(1)
    for size in 2:31, _ in 1:20
        S = sort(shuffle(rng, collect(customers(inst)))[1:size])
        k = bin_packing_bound(inst.demand[S], inst.capacity, capacity_bound(graph, S))
        @test k >= capacity_bound(graph, S)
        @test cut_flow(flows, S) >= 2k
        # The cut given to Vertigo has the value of x(δ(S)).
        cut = set_cut(graph, S, k)
        @test sum(get(x, var, 0.0) for var in keys(cut.coefficients)) ≈ cut_flow(flows, S)
        @test cut.set == MOI.GreaterThan(2.0 * k)
    end
    # ⌈18 / 10⌉ = 2, but no two of these items fit together.
    @test bin_packing_bound([6.0, 6.0, 6.0], 10.0, 2) == 3
end
