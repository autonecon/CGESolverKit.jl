# CGESolverKit

Faster Ipopt solves for computable general equilibrium (CGE) models written in Julia/JuMP.

A CGE model is a square system of equations: as many equations as unknowns, and no objective. For such a system Ipopt's Newton step does not need the Hessian of the Lagrangian. Building that Hessian by automatic differentiation is often most of the solve time and memory. CGESolverKit gives Ipopt a zero Hessian instead. A guard checks that the system really is square. Answers are unchanged.

It is a plug-in. It changes how a solve is set up, not a model's equations or data. It works on any square JuMP model written with `@constraint`. Extra helpers load automatically for the Julia GTAP v7 model ([GlobalTradeAnalysisProjectModelV7.jl](https://github.com/mivanic/GlobalTradeAnalysisProjectModelV7.jl) v1.0).

![Seconds per scenario solve on the GTAP v7 sample data](docs/benchmark_sample.png)

On the GTAP package's public sample data, a scenario takes 0.2 to 1.0 s with the zero Hessian, against 11 to 21 s with JuMP's exact Hessian. The answers agree to 1e-7. NewtonJuMP, the GTAP package's own default solver, is just as fast on this small database. CGESolverKit is for models you want to keep solving with Ipopt. The scripts and the full table are in [`benchmark/`](benchmark/README.md).

## Install

```julia
using Pkg
Pkg.add(url="https://github.com/autonecon/CGESolverKit.jl")
```

## Any JuMP CGE model

```julia
using JuMP, CGESolverKit
m = ipopt_model()              # JuMP model with Ipopt
# ... @variable / @constraint: a square system, objective left at zero ...
zero_hessian!(m)               # before optimize!; the square-system guard runs inside optimize!
optimize!(m)
is_solved_and_feasible(m)
```

To check it is on, look at Ipopt's header: it prints `Number of nonzeros in Lagrangian Hessian.............: 0`. `examples/general_cge.jl` is a small CGE written directly in JuMP (CES value added, input-output, household demand) that you can run as it is.

## The Julia GTAP v7 model

```julia
using GlobalTradeAnalysisProjectModelV7, CGESolverKit
(; hData, hParameters, hSets) = get_sample_data()
mc = generate_initial_model(hSets=hSets, hData=hData, hParameters=hParameters, model=ipopt_model())

(; fixed_calibration, data_calibration) = generate_calibration_inputs(mc, deepcopy(mc.data))
fixed_default = deepcopy(mc.fixed)
mc.data = data_calibration; mc.fixed = fixed_calibration
solve!(mc) || error("calibration did not solve")

rebuild_model!(mc; model=ipopt_model())   # pass Ipopt again: the package default is NewtonJuMP
mc.fixed = deepcopy(fixed_default)

start = deepcopy(mc.data)
mc.data["tms"]["crops", "mena", "eu"] = 1.2
solve_in_steps!(mc, start; steps=4, power=2.0) || error("scenario did not solve")
```

| Function | What it does |
|---|---|
| `zero_hessian!(model; on=true)` | Zero Hessian for Ipopt, with the square-system guard; `on=false` goes back to the exact Hessian. |
| `check_square(model)` | The guard. It throws an error unless the model has no inequality constraints, as many equality constraints as free variables and no legacy `@NLconstraint`s. Variable bounds are allowed. |
| `ipopt_model()` | A JuMP model with Ipopt. |
| `set_ipopt_options!(model, "k=v;k=v")` | Sets any Ipopt option, from a string or keywords. |
| `solve!(mc)` *(GTAP)* | One solve that returns `true` or `false`. It retries at 4x the iterations, then tries once more with the exact Hessian. |
| `solve_in_steps!(mc, start; steps, power)` *(GTAP)* | Applies a large shock in smaller steps, each starting from the last solution. The last step lands on the full shock. |

## When the zero Hessian applies

The step does not depend on the Hessian only when:
- the system is square (the guard checks this);
- the Jacobian is non-singular;
- Ipopt does not enter its restoration phase. You can see restoration in the log as an "r" after the iteration number.

Outside these conditions the answers stay correct, because Ipopt's convergence test uses the exact constraint values and Jacobian. A solve can be slower or fail, though: retry it with `zero_hessian!(m; on=false)` (GTAP's `solve!` does this itself). How much time it saves depends on how costly the exact Hessian is. The saving is large for models with many cross-price terms, like GTAP, and small for very sparse models.

The code uses the `backend` field of `MOI.Nonlinear.Evaluator`, which is not public API. A future MathOptInterface release could break it, and it would then fail with an error, not silently.

## Tests

Run `julia --project -e 'using Pkg; Pkg.test()'`. It checks:
- on a general JuMP CGE and on the GTAP sample data, that the zero Hessian gives the same answers as the exact one;
- that a stepped solve gives the same answers as one solve;
- that Ipopt options are parsed correctly;
- that the guard throws an error for a non-square model and for an inequality constraint.

## Licence

MIT. See `LICENSE`.
