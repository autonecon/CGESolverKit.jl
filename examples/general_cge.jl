# A small general-equilibrium model written directly in JuMP (not GTAP), used to show and test that
# CGESolverKit's zero Hessian works on any square JuMP CGE model:
# N sectors, CES value added (labour, capital), Leontief intermediate inputs (5 suppliers per sector),
# Cobb-Douglas household demand, labour as numeraire, capital supply `kbar` fixed (shock it to run a scenario).
#   include("general_cge.jl"); m = build_cge(100); fix(m[:kbar], 1.1 * fix_value(m[:kbar]); force=true)
#   zero_hessian!(m); optimize!(m)
using JuMP, Ipopt, Random, LinearAlgebra
function build_cge(N; optimizer=Ipopt.Optimizer, seed=1)
    Random.seed!(seed)
    io = zeros(N, N)                              # intermediate input coefficients: 5 suppliers per sector, column sums ~0.2
    for i in 1:N, j in randperm(N)[1:min(5, N)]; io[j, i] = 0.08 * rand(); end
    a  = 0.3 .+ 0.4 .* rand(N)                   # labour share in value added
    σ  = 0.5 .+ rand(N)                          # CES elasticities 0.5-1.5
    β  = rand(N); β ./= sum(β)                   # household budget shares
    ρ  = (σ .- 1) ./ σ
    # benchmark with all prices 1: final demand c0 = β*Y0, gross output q0 = (I - io)^-1 c0
    Y0 = 100.0; c0 = β .* Y0; q0 = (I - io) \ c0
    va0 = q0 .- vec(sum(io .* q0', dims=1))      # value added per sector
    L0 = a .* va0; K0 = (1 .- a) .* va0
    Lbar = sum(L0); Kbar = sum(K0)
    # CES share parameters calibrated so that w = r = 1 at the benchmark
    δ = L0 .^ (1 ./ σ) ./ (L0 .^ (1 ./ σ) .+ K0 .^ (1 ./ σ))
    A = va0 ./ (δ .* L0 .^ ρ .+ (1 .- δ) .* K0 .^ ρ) .^ (1 ./ ρ)
    m = Model(optimizer); set_silent(m)
    @variable(m, p[i=1:N] >= 1e-8, start = 1.0)
    @variable(m, q[i=1:N] >= 1e-8, start = q0[i])
    @variable(m, L[i=1:N] >= 1e-8, start = L0[i])
    @variable(m, K[i=1:N] >= 1e-8, start = K0[i])
    @variable(m, c[i=1:N] >= 1e-8, start = c0[i])
    @variable(m, pva[i=1:N] >= 1e-8, start = 1.0)
    @variable(m, w >= 1e-8, start = 1.0); @variable(m, r >= 1e-8, start = 1.0); @variable(m, Y >= 1e-8, start = Y0)
    @variable(m, kbar == Kbar)                   # the shock goes here
    fix(w, 1.0; force=true)                      # numeraire
    nz(i) = findall(!iszero, io[:, i]); nzr(i) = findall(!iszero, io[i, :])
    va(i) = q[i] - sum(io[j, i] for j in nz(i)) * q[i]
    @constraint(m, [i=1:N], va(i) == A[i] * (δ[i] * L[i]^ρ[i] + (1 - δ[i]) * K[i]^ρ[i])^(1 / ρ[i]))  # CES value added
    @constraint(m, [i=1:N], w == pva[i] * A[i]^ρ[i] * δ[i] * (va(i) / L[i])^(1 - ρ[i]))            # labour demand
    @constraint(m, [i=1:N], r == pva[i] * A[i]^ρ[i] * (1 - δ[i]) * (va(i) / K[i])^(1 - ρ[i]))      # capital demand
    @constraint(m, [i=1:N], p[i] == pva[i] + sum(io[j, i] * p[j] for j in nz(i)))                    # zero profit
    @constraint(m, [i=1:N], c[i] * p[i] == β[i] * Y)                                               # household demand
    @constraint(m, [i=1:N], q[i] == c[i] + sum(io[i, j] * q[j] for j in nzr(i); init=0.0))                      # goods markets
    @constraint(m, sum(K) == kbar)                                                                 # capital market
    @constraint(m, Y == w * Lbar + r * kbar)                                                       # income (labour market by Walras)
    return m
end

