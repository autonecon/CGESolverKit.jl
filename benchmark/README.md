# Benchmark scripts

How the chart in `docs/benchmark.png` was made. Section 1 uses the GTAP Julia sample data. Section 2 uses a larger map.

## 1. GTAP Julia sample data
 Only public data is used: the sample database that ships with GTAP Julia v1.0 (`get_sample_data()`, 7 regions x 6 sectors, from the free GTAP 9 database).

1. `bench_sample.jl exact|zero|newton` calibrates the sample model and runs three shocks with each solver. It does a warm-up pass first and times the second pass. The solvers are:
   - Ipopt with JuMP's exact Hessian;
   - Ipopt with CGESolverKit's zero Hessian;
   - NewtonJuMP, the package's default solver.
2. `write_sample_har.jl <folder>` writes the same sample data as GTAP v7 HAR files for gtap-fast-solver. Element names are shortened to 12 characters, in the same order.
3. `fast_solver_cmf/` holds gtap-fast-solver's scope and the same three shocks, written as GEMPACK-style percentage changes. Run it as described in that solver's own README (`prepare.jl standard`, then `run_fast.jl`).
4. `cmp_answers.jl` compares the % change in sector output across all solvers.

| Solve time per shock (s) | EU crops tariff | EU tariffs +25 pts | EU capital -10% | Calibration / preparation |
|---|---|---|---|---|
| Ipopt, exact Hessian | 13.96 | 20.76 | 11.14 | 12.75 |
| Ipopt, zero Hessian (CGESolverKit) | 0.98 | 0.43 | 0.23 | 0.75 |
| NewtonJuMP 0.2 | 0.44 | 0.27 | 0.57 | 0.65 |
| gtap-fast-solver 1.5.0 | 3.7 | 3.2 | failed (GMRES) | 118 (one-time preparation) |

The three JuMP solvers agree to 1e-7 on every result. gtap-fast-solver's output changes differ from theirs by up to 0.26 points, on changes of up to 12%. The cause was not investigated. gtap-fast-solver's capital shock failed at both its accurate and reference settings, and at -1%.

## 2. A larger map: 16 regions x 24 sectors

Data: a 2022 global database built from public sources (OECD inter-country input-output tables and others), aggregated to 16 regions (the 15 largest economies plus the rest of the world) and 24 sectors. The shocks are a +20 point US tariff on Chinese machinery, +25 points on all US import tariffs, and a 10% cut in the US capital stock. All solvers ran on one 4-core, 15 GB machine, one at a time, with the same 500-iteration cap for the three JuMP solvers. Seconds:

| | US machinery tariff | US tariffs +25 pts | US capital -10% | Set-up | Peak memory |
|---|---|---|---|---|---|
| Ipopt, exact Hessian | out of memory after 19 min | not run | not run | calibration not finished (stopped at 22 min, out of memory while another solver ran beside it) | over 15 GB |
| Ipopt, zero Hessian (CGESolverKit) | 35.9 | 11.6 | 8.7 | 51 s calibration | 3.0 GB |
| NewtonJuMP 0.2 | 59.2 | 68.3 | 23.8 | 216 s calibration | 5.0 GB |
| gtap-fast-solver 1.5.0 * | 4.8 | failed (GMRES) | failed (GMRES) | 120 s preparation | not measured |

- The first solve after building a JuMP model also sets up its derivatives, which is why the first column is slower for the JuMP solvers.
- The exact-Hessian scenarios were started, alone on the machine, from the calibration the zero-Hessian run found, since its own calibration did not finish. The first shock ran out of memory (15 GB) after 19 minutes.
- The zero-Hessian and NewtonJuMP answers agree to 3e-10.
- In 7 regions the database sets the capital stock equal to one year's capital income, which stops the GTAP v7 calibration (the ratio of capital in use to the stock is bounded at 1). For this benchmark those stocks were set to capital income / 0.75, the median ratio in the other regions. Every solver used the same data.
- \* gtap-fast-solver's built-in model needs at least one sluggish and one sector-specific factor; this database has only mobile labour and capital, so its preparation stops ("Unresolved AXT layout E_qes2"). It ran on a variant with low-skill labour made sluggish and high-skill labour sector-specific. Its times are comparable; its answers are for a slightly different model.
- Larger maps: on 51 regions x 51 sectors the GTAP package could not set up the model from this data ("Cannot calculate positive benchmark CDE coefficients"), so no solver ran. A 31 x 35 map was not run in time.
