# Route pricing with the bucket graph labeling algorithm.
#
# Problem: the cheapest path from the depot to the depot whose load is at most Q, with
# reduced costs on the arcs. A customer may be visited twice, unless it is still in the
# ng-memory of the path (ng-routes, Baldacci, Mingozzi, Roberti, 2011).
# Complexity: pseudo-polynomial in Q for a fixed size of the ng-neighbourhoods, and
# exponential in that size.
# Algorithm: Sadykov, Uchoa, Pessoa (2021), "A bucket graph based labeling algorithm with
# application to vehicle routing", Transportation Science 55(1), called BG2021 below.
#
# The file has two parts: BGSPPRCC, a ccall wrapper that knows nothing of the CVRP, and
# `price_routes`, the function given to `set_pricer!`.
#
# BGSPPRCC calls libbgspprc_c, the C shim of capi/bgspprc_c.cpp over the header-only
# library bucket-graph-spprc. Build it first with deps/build.sh, or point BGSPPRC_C_LIB
# at another build.

module BGSPPRCC

const LIB = get(
    ENV, "BGSPPRC_C_LIB",
    joinpath(@__DIR__, "..", "deps", "build", "libbgspprc_c." * Base.Libc.Libdl.dlext)
)

# Mirrors `bgs_options`.
struct Options
    bucket_step_1::Cdouble
    bucket_step_2::Cdouble
    xi::Cdouble
    max_paths::Int32
    bidirectional::Int32
    stage::Int32
    auto_steps::Int32
    parallel::Int32
    parallel_bidir::Int32
    subset_row::Int32
end

# Stage names of `bgs_stage`, in order.
const STAGES = (:heuristic1, :heuristic2, :exact)

version() = unsafe_string(@ccall LIB.bgs_version()::Cstring)

lasterror() = unsafe_string(@ccall LIB.bgs_last_error()::Cstring)

check(status::Cint, what) = status == 0 || error("$what: $(lasterror())")

mutable struct Solver
    ptr::Ptr{Cvoid}
end

"""
    Solver(; n_vertices, source, sink, arc_from, arc_to, arc_cost, arc_resource,
             vertex_lb, vertex_ub, n_main = 1, ng = nothing, bucket_steps = (10.0, 1.0),
             xi = 25.0, max_paths = 1, bidirectional = true, stage = :exact, auto_steps = false,
             parallel = false, parallel_bidir = false, subset_row = false)

Build a bucket-graph solver. Vertices are 1-based; `arc_resource[r][a]` and
`vertex_lb[r][v]`, `vertex_ub[r][v]` give resource `r`, the first `n_main` of which
span the bucket grid. `ng[v]` lists the ng-neighbours of `v` (at most 31). Without `ng`,
elementarity is not enforced. A bucket step `<= 0` is derived from `xi`, the maximum number of buckets
per vertex (BG2021 §6.3): `range / xi`, rounded to 0.1. The keyword defaults are those of `bgspprc-solve`, but for the threads; `stage` is the
stage the solver starts in (`:heuristic1`, `:heuristic2` or `:exact`), after which it progresses by itself.
With `subset_row`, which needs `ng`, `set_subset_row_cuts!` gives the cuts to charge.
"""
function Solver(;
        n_vertices, source, sink, arc_from, arc_to, arc_cost, arc_resource, vertex_lb, vertex_ub,
        n_main = 1, ng = nothing, bucket_steps = (10.0, 1.0), xi = 25.0, max_paths = 1, bidirectional = true,
        stage = :exact, auto_steps = false, parallel = false, parallel_bidir = false,
        subset_row = false
    )
    n_arcs, n_res = length(arc_from), length(arc_resource)
    from = Int32.(arc_from .- 1)
    to = Int32.(arc_to .- 1)
    cost = Float64.(arc_cost)
    ares = Float64.(reduce(vcat, arc_resource))
    lb = Float64.(reduce(vcat, vertex_lb))
    ub = Float64.(reduce(vcat, vertex_ub))
    ng_off, ng_nbr = if ng === nothing
        nothing, nothing
    else
        Int32.(vcat(0, cumsum(length.(ng)))), Int32.(reduce(vcat, ng) .- 1)
    end
    stage_id = findfirst(==(Symbol(stage)), STAGES)
    stage_id === nothing && error("stage must be one of $STAGES, got $stage")
    opts = Options(
        bucket_steps[1], bucket_steps[2], xi, max_paths, bidirectional, stage_id - 1, auto_steps, parallel, parallel_bidir,
        subset_row
    )
    ptr = GC.@preserve from to cost ares lb ub ng_off ng_nbr begin
        @ccall LIB.bgs_create(
            n_vertices::Int32, (source - 1)::Int32, (sink - 1)::Int32, n_arcs::Int32,
            from::Ptr{Int32}, to::Ptr{Int32}, cost::Ptr{Cdouble},
            n_res::Int32, n_main::Int32, ares::Ptr{Cdouble}, lb::Ptr{Cdouble}, ub::Ptr{Cdouble},
            (ng_off === nothing ? C_NULL : pointer(ng_off))::Ptr{Int32},
            (ng_nbr === nothing ? C_NULL : pointer(ng_nbr))::Ptr{Int32},
            Ref(opts)::Ref{Options}
        )::Ptr{Cvoid}
    end
    ptr == C_NULL && error("bgs_create: $(lasterror())")
    return finalizer(destroy!, Solver(ptr))
end

function destroy!(s::Solver)
    if s.ptr != C_NULL
        @ccall LIB.bgs_destroy(s.ptr::Ptr{Cvoid})::Cvoid
        s.ptr = C_NULL
    end
    return nothing
end

"""
    set_subset_row_cuts!(s, triples, memories, duals)

Replace the subset-row cuts that the next calls to `solve!` charge: a path pays `-duals[c]` each
second time it visits one of the three vertices of `triples[c]`, and starts to count again when it
visits a vertex out of `memories[c]`. The duals are at most 0, and at most 256 cuts can have
the same vertex in their memories.
"""
function set_subset_row_cuts!(s::Solver, triples, memories, duals)
    vertices = Int32[v - 1 for triple in triples for v in triple]
    offsets = Int32[0; cumsum(length.(memories))]
    memory = Int32[v - 1 for vertices in memories for v in vertices]
    status = @ccall LIB.bgs_set_subset_row_cuts(
        s.ptr::Ptr{Cvoid}, length(triples)::Int32, vertices::Ptr{Int32}, offsets::Ptr{Int32},
        memory::Ptr{Int32}, duals::Ptr{Cdouble}
    )::Cint
    return check(status, "bgs_set_subset_row_cuts")
end

"""
    solve!(s, arc_costs, θ) -> (paths, exact)

Paths with reduced cost below `θ`, each a NamedTuple with 1-based `vertices` and `arcs`
and its `reduced_cost` and `original_cost`. `arc_costs` replaces the costs used from now on
(`nothing` keeps the previous ones). `exact` tells whether the exact stage produced the result:
only then does an empty result prove that no path is below `θ`, and does the best path
equal the optimum.
"""
function solve!(s::Solver, arc_costs::Union{Nothing,Vector{Float64}}, θ)
    n, exact = Ref{Int32}(0), Ref{Int32}(0)
    GC.@preserve arc_costs check(
        @ccall(
            LIB.bgs_solve(
                s.ptr::Ptr{Cvoid}, (arc_costs === nothing ? C_NULL : pointer(arc_costs))::Ptr{Cdouble},
                θ::Cdouble, n::Ref{Int32}, exact::Ref{Int32}
            )::Cint
        ), "bgs_solve"
    )
    paths = map(0:(n[] - 1)) do i
        rc, oc, nv, na = Ref(0.0), Ref(0.0), Ref{Int32}(0), Ref{Int32}(0)
        check(
            @ccall(LIB.bgs_path_info(s.ptr::Ptr{Cvoid}, i::Int32, rc::Ref{Cdouble}, oc::Ref{Cdouble}, nv::Ref{Int32}, na::Ref{Int32})::Cint),
            "bgs_path_info"
        )
        vertices, arcs = Vector{Int32}(undef, nv[]), Vector{Int32}(undef, na[])
        check(
            @ccall(LIB.bgs_path_copy(s.ptr::Ptr{Cvoid}, i::Int32, vertices::Ptr{Int32}, arcs::Ptr{Int32})::Cint),
            "bgs_path_copy"
        )
        (; vertices = Int.(vertices) .+ 1, arcs = Int.(arcs) .+ 1, reduced_cost = rc[], original_cost = oc[])
    end
    return paths, exact[] != 0
end

# Mirrors `bgs_stats`.
struct Stats
    labels_created::Int64
    dominance_checks::Int64
    dominance_checks_fw::Int64
    dominance_checks_bw::Int64
    non_dominated_labels::Int64
    non_dominated_fw::Int64
    non_dominated_bw::Int64
    eliminated_bucket_arcs::Int64
    label_state_bytes::Int64
    n_buckets::Int32
    n_fixed_buckets::Int32
    forward_labeling_ms::Cdouble
    backward_labeling_ms::Cdouble
    completion_bounds_ms::Cdouble
    concatenation_ms::Cdouble
    path_extraction_ms::Cdouble
end

"Statistics of the last `solve!`, summed over the stage retries it made."
function stats(s::Solver)
    st = Ref{Stats}()
    check(@ccall(LIB.bgs_get_stats(s.ptr::Ptr{Cvoid}, st::Ref{Stats})::Cint), "bgs_get_stats")
    return st[]
end

end # module

# ── Routes ────────────────────────────────────────────────────────────────────

# What the pricer returns to Vertigo.
struct Route
    customers::Vector{Int}                  # in the order of the visits
    variables::Vector{Int}                  # positions in the costs: the arcs, then `y`
    reduced_cost::Union{Nothing,Float64}    # `nothing`: Vertigo computes it
end

Vertigo.pricer_reduced_cost(route::Route) = route.reduced_cost

# An ng-route can use an arc twice.
function Vertigo.sparse_solution(route::Route)
    values = Dict{Int,Float64}()
    for i in route.variables
        values[i] = get(values, i, 0.0) + 1
    end
    return collect(values)
end

Vertigo.column_repr_for_non_robust_cut(::Type{SubsetRow}, route::Route) = route.customers

# ── Pricing function ──────────────────────────────────────────────────────────

# What pricing needs: the bucket graph, and the statistics it collects.
struct RoutePricer
    solver::BGSPPRCC.Solver
    depot_arcs::Vector{Int}         # positions of the arcs that leave the depot: a route uses one
    threshold::Float64              # only routes with a reduced cost below it are returned
    totals::Dict{Symbol,Float64}    # solver statistics summed over all pricing calls
    first_answer::Vector{Route}     # routes of the first call, see initial_routes.jl
    subset_row_cuts::Bool           # whether the duals of these cuts are charged
end

# The `ng` closest customers of v (itself included), by distance.
function ng_neighbors(inst::CVRPInstance, v, ng)
    others = sort(setdiff(customers(inst), v); by = u -> (inst.dist[v, u], u))
    return vcat(v, first(others, ng - 1))
end

"""
    RoutePricer(inst, arcs; ng = 8, max_paths = 100, theta = -1e-6, options...) -> RoutePricer

Build the bucket graph of the routes of `inst`.

Inputs:
- `arcs`: the arcs `(i, j)`, in the order of the costs that `price_routes` receives
- `ng`: size of the ng-neighbourhoods, at most 31; 0 allows every cycle
- `max_paths`: number of routes returned per call, 0 for all
- `theta`: only routes with a reduced cost below it are returned
- `first_routes`: routes that the first call returns, instead of solving the problem
- `subset_row_cuts`: whether the queries have cuts of type `SubsetRow`
- `options`: those of `BGSPPRCC.Solver`
"""
function RoutePricer(inst::CVRPInstance, arcs; ng = 8, max_paths = 100, theta = -1.0e-6,
        first_routes = Vector{Int}[], subset_row_cuts = false, options...)
    # The bucket graph wants paths: the arcs back to the depot go to a copy of it, the sink.
    sink = length(inst.demand) + 1
    neighbourhoods = [v in customers(inst) ? ng_neighbors(inst, v, ng) : [v] for v in 1:sink]
    solver = BGSPPRCC.Solver(;
        n_vertices = sink, source = DEPOT, sink,
        arc_from = first.(arcs),
        arc_to = [j == DEPOT ? sink : j for (_, j) in arcs],
        arc_cost = [inst.dist[a...] for a in arcs],
        # The load is the only resource: it grows by the demand of the vertex entered.
        arc_resource = [[inst.demand[j] for (_, j) in arcs]],
        vertex_lb = [zeros(sink)], vertex_ub = [fill(inst.capacity, sink)],
        ng = ng > 0 ? neighbourhoods : nothing, max_paths, subset_row = subset_row_cuts, options...
    )
    totals = Dict{Symbol,Float64}(:n_verts => sink, :n_arcs => length(arcs))
    return RoutePricer(
        solver, findall(a -> a[1] == DEPOT, arcs), theta, totals,
        _first_answer(arcs, first_routes), subset_row_cuts
    )
end

function _first_answer(arcs, routes)
    position = Dict(a => k for (k, a) in enumerate(arcs))
    return map(routes) do route
        tour = zip([DEPOT; route], [route; DEPOT])
        return Route(route, [[position[a] for a in tour]; length(arcs) + 1], nothing)
    end
end

# Counters add up over the calls; sizes are those of the last call.
const LAST_STATS = (:n_buckets, :n_fixed_buckets, :label_state_bytes, :eliminated_bucket_arcs)

function accumulate!(totals, st::BGSPPRCC.Stats, n_paths)
    for f in fieldnames(BGSPPRCC.Stats)
        v = Float64(getfield(st, f))
        totals[f] = f in LAST_STATS ? v : get(totals, f, 0.0) + v
    end
    totals[:calls] = get(totals, :calls, 0.0) + 1
    totals[:paths] = get(totals, :paths, 0.0) + n_paths
    return totals
end

function solve_counted!(pricer::RoutePricer, arc_cost)
    paths, exact = BGSPPRCC.solve!(pricer.solver, arc_cost, pricer.threshold)
    accumulate!(pricer.totals, BGSPPRCC.stats(pricer.solver), length(paths))
    return paths, exact
end

"""
    price_routes(pricer, query) -> OracleAnswer

Find routes of negative reduced cost. `query.costs` holds the reduced costs of the arcs,
followed by the one of `y`.
"""
function price_routes(pricer::RoutePricer, query::OracleQuery)
    if !isempty(pricer.first_answer)
        routes = copy(pricer.first_answer)
        empty!(pricer.first_answer)
        return OracleAnswer(routes, -Inf)    # heuristic: no bound
    end
    if pricer.subset_row_cuts
        cuts = Vertigo.active_cuts(query, SubsetRow)
        BGSPPRCC.set_subset_row_cuts!(
            pricer.solver, [cut.customers for (cut, _) in cuts],
            [findall(cut.memory) for (cut, _) in cuts], Float64[σ for (_, σ) in cuts]
        )
    end

    # The cost of `y` is paid once per route, on its departure from the depot. It holds the
    # convexity duals, so the cost of a path is the reduced cost of its column.
    arc_cost = query.costs[1:end-1]
    arc_cost[pricer.depot_arcs] .+= query.costs[end]
    paths, exact = solve_counted!(pricer, arc_cost)
    # A heuristic stage that finds no route proves nothing, but moves the solver to its next
    # stage: there are two before the exact one.
    for _ in 1:2
        if isempty(paths) && !exact
            paths, exact = solve_counted!(pricer, arc_cost)
        end
    end

    routes = [
        Route(path.vertices[2:end-1], [path.arcs; length(query.costs)], path.reduced_cost)
        for path in paths
    ]
    # Only the exact stage proves optimality: with no route below θ, θ is a valid lower bound
    # and otherwise the best route is the optimum. A heuristic stage gives columns, no bound.
    best = minimum((path.reduced_cost for path in paths); init = pricer.threshold)
    return OracleAnswer(routes, exact ? best : -Inf)
end
