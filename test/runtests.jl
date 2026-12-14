using Test, CGESolverKit, JuMP

# 1. Any square JuMP model: a small CGE written directly in JuMP (examples/general_cge.jl).
include(joinpath(@__DIR__, "..", "examples", "general_cge.jl"))
@testset "general JuMP CGE: zero Hessian = exact Hessian" begin
    sol = Dict{Bool,Vector{Float64}}()
    for zh in (false, true)
        m = build_cge(40)
        fix(m[:kbar], 1.1 * fix_value(m[:kbar]); force=true)   # 10% more capital
        zero_hessian!(m; on=zh)
        optimize!(m)
        @test is_solved_and_feasible(m)
        sol[zh] = value.(m[:q])
    end
    @test maximum(abs.(sol[true] ./ sol[false] .- 1)) < 1e-8
    m = build_cge(10); @test check_square(m) == 6 * 10 + 2
    @variable(m, z >= 0); zero_hessian!(m)                     # one extra free variable: not square
    @test_throws ErrorException optimize!(m)
end

# 2. The Julia GTAP v7 model, with the helpers from the package extension.
include("gtap_tests.jl")
