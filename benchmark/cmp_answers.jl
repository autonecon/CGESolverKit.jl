# Usage: BENCH_OUT=<folder of res_*.jls> FAST_RUNS=<fast solver runs folder> julia cmp_answers.jl
# Compare % changes in sector output (qo) across solvers and against the fast solver, per scenario.
using Serialization, NamedArrays, GlobalTradeAnalysisProjectModelV7, JuMP
R = Dict("oceania"=>"oceania","asis"=>"asia","americas"=>"americas","eu"=>"eu","other europe"=>"oth_europe","mena"=>"mena","sub-saharan africa"=>"ssa","crops"=>"crops","animals"=>"animals","extract"=>"extract","processed food"=>"proc_food","manuf"=>"manuf","svces"=>"svces")
r = Dict(s => deserialize(joinpath(get(ENV, "BENCH_OUT", "."), "res_$s.jls")) for s in ("exact","zero","newton"))
pc(x, s) = (x.RES[s]["qo"] ./ x.cal["qo"] .- 1) .* 100
for s in ("s1_tariff","s2_eu_tariffs25","s3_capital10")
    a = pc(r["exact"], s); z = pc(r["zero"], s); n = pc(r["newton"], s)
    print("$s  max|zero-exact|=", maximum(abs.(z .- a)), "  max|newton-exact|=", maximum(abs.(n .- a)))
    f = joinpath(get(ENV, "FAST_RUNS", "runs"), s, "results", "julia_integrated_solution.csv")
    if isfile(f)
        d = Dict{Tuple{String,String},Float64}()
        for l in eachline(f)
            p = split(l, ","); p[1] == "qo" && (d[(p[3], p[4])] = parse(Float64, p[9]))
        end
        diffs = [abs(d[(R[i], R[j])] - a[i, j]) for i in names(a, 1), j in names(a, 2)]
        print("  max|fast-exact|=", maximum(diffs), " (pts; largest |change| ", maximum(abs.(a)), ")")
    else
        print("  fast: no result")
    end
    println()
end
