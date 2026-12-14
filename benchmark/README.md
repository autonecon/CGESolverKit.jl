# Benchmark scripts

How the chart in `docs/benchmark_sample.png` was made. Only public data is used: the sample database that ships with GTAP Julia v1.0 (`get_sample_data()`, 7 regions x 6 sectors, from the free GTAP 9 database).

1. `bench_sample.jl exact|zero|newton` calibrates the sample model and runs three shocks with each solver. It does a warm-up pass first and times the second pass. The solvers are:
   - Ipopt with JuMP's exact Hessian;
   - Ipopt with CGESolverKit's zero Hessian;
   - NewtonJuMP, the package's default solver.
2. `write_sample_har.jl <folder>` writes the same sample data as GTAP v7 HAR files for the fast GTAP solver. Element names are shortened to 12 characters, in the same order.
3. `fast_solver_cmf/` holds the fast solver's scope and the same three shocks, written as GEMPACK-style percentage changes. Run it as described in that solver's own README (`prepare.jl standard`, then `run_fast.jl`).
4. `cmp_answers.jl` compares the % change in sector output across all solvers.

| Solve time per shock (s) | EU crops tariff | EU tariffs +25 pts | EU capital -10% | Calibration / preparation |
|---|---|---|---|---|
| Ipopt, exact Hessian | 13.96 | 20.76 | 11.14 | 12.75 |
| Ipopt, zero Hessian (CGESolverKit) | 0.98 | 0.43 | 0.23 | 0.75 |
| NewtonJuMP 0.2 | 0.44 | 0.27 | 0.57 | 0.65 |
| Fast GTAP solver 1.5.0 | 3.7 | 3.2 | failed (GMRES) | 118 (one-time preparation) |

The three JuMP solvers agree to 1e-7 on every result. The fast solver's output changes differ from theirs by up to 0.26 points, on changes of up to 12%. The cause was not investigated. The fast solver's capital shock failed at both its accurate and reference settings, and at -1%.
