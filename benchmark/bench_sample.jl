# Benchmark on the GTAP Julia package's public sample data (7 regions x 6 sectors, free GTAP 9 data):
# calibration + 3 scenarios, solver = exact-Hessian Ipopt | zero-Hessian Ipopt | NewtonJuMP (package default).
#   julia --project=<env with GlobalTradeAnalysisProjectModelV7, CGESolverKit, NewtonJuMP> bench_sample.jl exact|zero|newton
# Each solver does a warm-up pass first (Julia compiles on first use); the second pass is timed.
using GlobalTradeAnalysisProjectModelV7, JuMP, Ipopt, NewtonJuMP, Serialization
using CGESolverKit                         # zero_hessian!
const SOLVER = ARGS[1]                         # exact | zero | newton
newmodel() = SOLVER == "newton" ? JuMP.Model(NewtonJuMP.Optimizer) : JuMP.Model(Ipopt.Optimizer)
prep!(m) = (SOLVER == "zero" && zero_hessian!(m); SOLVER != "newton" && set_silent(m); m)
goods = ["crops", "animals", "extract", "processed food", "manuf"]
srcs = ["oceania", "asis", "americas", "other europe", "mena", "sub-saharan africa"]
SCEN = Dict(
    "s1_tariff" => d -> (d["tms"]["crops", "mena", "eu"] = 1.2),
    "s2_eu_tariffs25" => d -> (for c in goods, s in srcs; d["tms"][c, s, "eu"] += 0.25; end),
    "s3_capital10" => d -> (d["qe"]["capital", "eu"] *= 0.9))
function onepass()
    T = Dict{String,Float64}(); OK = Dict{String,Bool}(); RES = Dict{String,Any}()
    (; hData, hParameters, hSets) = get_sample_data()
    mc = generate_initial_model(hSets=hSets, hData=hData, hParameters=hParameters, model=prep!(newmodel()))
    (; fixed_calibration, data_calibration) = generate_calibration_inputs(mc, deepcopy(mc.data))
    fixed_default = deepcopy(mc.fixed)
    mc.data = data_calibration; mc.fixed = fixed_calibration
    T["calibration"] = @elapsed run_model!(mc); OK["calibration"] = is_solved_and_feasible(mc.model)
    cal = deepcopy(mc.data)
    rebuild_model!(mc; model=prep!(newmodel())); mc.fixed = deepcopy(fixed_default)
    for s in sort(collect(keys(SCEN)))
        mc.data = deepcopy(cal); SCEN[s](mc.data)
        T[s] = @elapsed run_model!(mc); OK[s] = is_solved_and_feasible(mc.model)
        RES[s] = Dict(k => deepcopy(mc.data[k]) for k in ("qxs", "qo", "y", "pfactwld") if haskey(mc.data, k))
    end
    return T, OK, RES, cal
end
onepass()                                   # warm-up (compilation)
T, OK, RES, cal = onepass()
for k in sort(collect(keys(T))); println("TIME $SOLVER $k $(round(T[k], digits=3)) solved=$(OK[k])"); end
serialize(joinpath(get(ENV, "BENCH_OUT", "."), "res_$SOLVER.jls"), (; T, OK, RES, cal))
