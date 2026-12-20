# Tests of the demo. The pricer library must be built first (deps/build.sh).
#
#   julia --project=. test/runtests.jl

using Test

include("../run.jl")
include("../tools/reference.jl")

const A_N32_K5 = joinpath(@__DIR__, "..", "instances", "A-n32-k5.vrp")

# Values measured with the code of commit 922e83b, before the demo was split into files.
@testset "same values as before the restructuring" begin
    options = (; ng = 8, max_paths = 30)
    small = read_cvrp(A_N32_K5; customers = 12, fleet = 2)
    full = read_cvrp(A_N32_K5)

    @testset "12 customers, edge branching = $edge_branching" for edge_branching in (false, true)
        output, _ = solve_cvrp(small; edge_branching, options...)
        @test output.status == Vertigo.OPTIMAL
        @test output.root_lp_value ≈ 410.5 atol = 1e-9
        @test output.incumbent.obj_value ≈ 416 atol = 1e-9
    end
    @testset "root of A-n32-k5, without cuts" begin
        output, _ = solve_cvrp(full; node_limit = 1, options...)
        @test output.root_lp_value ≈ 757.9854166666664 atol = 1e-9
    end
    @testset "A-n32-k5, with cuts" begin
        output, totals = solve_cvrp(full; capacity_cuts = true, kpath_cuts = true, options...)
        @test output.status == Vertigo.OPTIMAL
        @test output.root_lp_value ≈ 781.7 atol = 1e-9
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
