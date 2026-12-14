# Tests on the sample data shipped with GlobalTradeAnalysisProjectModelV7 (get_sample_data()).
# 1. Calibration and a tariff shock give the same results with the zero Hessian as with the exact one.
# 2. The same shock applied in 4 steps gives the same final results as one solve.
using GlobalTradeAnalysisProjectModelV7

# Calibrate the sample model and return the container, the calibrated data and the standard closure.
function calibrated(; zero_hess)
    (; hData, hParameters, hSets) = get_sample_data()
    mc = generate_initial_model(hSets=hSets, hData=hData, hParameters=hParameters, model=ipopt_model())
    (; fixed_calibration, data_calibration) = generate_calibration_inputs(mc, deepcopy(mc.data))
    fixed_default = deepcopy(mc.fixed)
    mc.data = data_calibration; mc.fixed = fixed_calibration
    @test solve!(mc; zero_hess=zero_hess)
    cal = deepcopy(mc.data)
    rebuild_model!(mc; model=ipopt_model())          # drop calibration equations, keep Ipopt
    mc.fixed = deepcopy(fixed_default)
    return mc, cal
end

# Percent change in exports to the EU after a 20% tariff on crops from MENA to the EU.
shock!(mc) = (mc.data["tms"]["crops", "mena", "eu"] = 1.2)
qxs_change(mc, cal) = ((mc.data["qxs"] ./ cal["qxs"]) .- 1) .* 100

@testset "zero Hessian = exact Hessian" begin
    mc0, cal0 = calibrated(zero_hess=false); shock!(mc0); @test solve!(mc0; zero_hess=false)
    mc1, cal1 = calibrated(zero_hess=true);  shock!(mc1); @test solve!(mc1; zero_hess=true)
    @test maximum(abs.(cal1["qxs"] .- cal0["qxs"]) ./ cal0["qxs"]) < 1e-8
    @test maximum(abs.(qxs_change(mc1, cal1) .- qxs_change(mc0, cal0))) < 1e-6
end

@testset "stepped solve = one solve" begin
    mc1, cal1 = calibrated(zero_hess=true); shock!(mc1); @test solve!(mc1)
    mc2, cal2 = calibrated(zero_hess=true); start = deepcopy(mc2.data); shock!(mc2)
    @test solve_in_steps!(mc2, start; steps=4, power=2.0)
    @test maximum(abs.(qxs_change(mc2, cal2) .- qxs_change(mc1, cal1))) < 1e-6
end

@testset "Ipopt options from a string" begin
    m = ipopt_model()
    set_ipopt_options!(m, "max_resto_iter=150;max_cpu_time=900.0;mu_strategy=adaptive")
    @test get_attribute(m, "max_resto_iter") == 150
    @test get_attribute(m, "max_cpu_time") == 900.0
    @test get_attribute(m, "mu_strategy") == "adaptive"
end

@testset "square-system guard" begin
    mc, cal = calibrated(zero_hess=true); shock!(mc)
    zero_hessian!(mc.model)
    mc.fixed["tms"]["crops", "mena", "eu"] = false            # one more free variable than equations
    @test_throws ErrorException run_model!(mc)
    mc.fixed["tms"]["crops", "mena", "eu"] = true
    v = mc.model[:tms]["crops", "mena", "eu"]
    c = @constraint(mc.model, v <= 2.0)                         # an inequality constraint
    @test_throws ErrorException run_model!(mc)
    delete(mc.model, c)
    @test solve!(mc)                                            # square again: solves
    zero_hessian!(mc.model; on=false)                           # exact Hessian, guard removed
    mc.fixed["tms"]["crops", "mena", "eu"] = false
    run_model!(mc)                                              # no guard error with the switch off
    @test true
end
