"""
CGESolverKit: solver settings and helpers for square CGE models written in JuMP
and solved with Ipopt. Plug-in only: it does not change a model's equations or
data, only how each solve is set up and run.

Works on any square JuMP model (as many equations as free variables, no
inequality constraints, constraints written with @constraint). Two more helpers,
`solve!` and `solve_in_steps!`, load automatically for the Julia GTAP v7 model
(package GlobalTradeAnalysisProjectModelV7) when that package is loaded.

What it adds:
  1. `zero_hessian!`  : give Ipopt a zero Hessian (fast, same results; see below), with a square-system guard.
  2. `ipopt_model`    : a JuMP model with Ipopt, to pass to `generate_initial_model` and `rebuild_model!`.
  3. `set_ipopt_options!` : pass any Ipopt option, from keywords or a "k=v;k=v" string.
  4. `solve!`         : one solve that reports success, with an optional retry at more iterations.
  5. `solve_in_steps!`: apply a large shock in several smaller steps (multi-step solution).
"""
module CGESolverKit

using JuMP
using Ipopt

export zero_hessian!, check_square, ipopt_model, set_ipopt_options!, solve!, solve_in_steps!

# Defined in the extension for GlobalTradeAnalysisProjectModelV7 (ext/GTAPExt.jl).
function solve! end
function solve_in_steps! end

# ---------------------------------------------------------------------------
# 1. Zero Hessian (with a square-system guard)
# ---------------------------------------------------------------------------
# A CGE model is a square system F(x) = 0 with a zero objective. With a
# non-singular Jacobian J, Ipopt's Newton step solves J*dx = -F(x) and the Hessian
# block of the KKT matrix (W + Σ, Σ = barrier term for variable bounds) does not
# change dx. Building W by automatic differentiation is most of the solve time and
# memory, so we skip it. Conditions: square system with no inequality constraints
# (checked below), non-singular Jacobian, no restoration phase (restoration is not
# square and is weaker without curvature; retry such a solve with the exact
# Hessian, as the GTAP `solve!` helper does). A zero Hessian can never give a false "solved": convergence is tested
# on the exact constraint values and Jacobian. Needs @constraint syntax (legacy
# @NLconstraint ignores the backend; the guard errors). Uses the non-public
# `backend` field of MOI.Nonlinear.Evaluator: an MOI change would fail loudly.
const _NL = JuMP.MOI.Nonlinear

# A differentiation backend JuMP accepts in place of its default one.
struct ZeroHessAD <: _NL.AbstractAutomaticDifferentiation end

# An evaluator that forwards everything to JuMP's own evaluator except the Hessian.
struct ZeroHessEval <: JuMP.MOI.AbstractNLPEvaluator
    inner::JuMP.MOI.AbstractNLPEvaluator
end
_NL.Evaluator(model::_NL.Model, ::ZeroHessAD, vars::Vector{JuMP.MOI.VariableIndex}) =
    _NL.Evaluator(model, ZeroHessEval(_NL.Evaluator(model, _NL.SparseReverseMode(), vars).backend))

# Ipopt runs in exact-Hessian mode, but the Hessian is never built: empty structure, nothing to fill.
JuMP.MOI.features_available(::ZeroHessEval) = [:Grad, :Jac, :Hess]
JuMP.MOI.initialize(e::ZeroHessEval, f::Vector{Symbol}) = JuMP.MOI.initialize(e.inner, filter(!=(:Hess), f))
JuMP.MOI.hessian_lagrangian_structure(::ZeroHessEval) = Tuple{Int64,Int64}[]
JuMP.MOI.eval_hessian_lagrangian(::ZeroHessEval, H, x, σ, μ) = nothing

# Everything else (objective, gradient, constraints, Jacobian) goes to the inner evaluator unchanged.
for fn in (:eval_objective, :eval_objective_gradient, :eval_constraint, :eval_constraint_jacobian, :jacobian_structure,
           :eval_constraint_jacobian_product, :eval_constraint_jacobian_transpose_product)
    @eval JuMP.MOI.$fn(e::ZeroHessEval, args...) = JuMP.MOI.$fn(e.inner, args...)
end

"""
    check_square(model)

Throw an error unless `model` is a square system: no legacy @NL constraints, no
inequality constraints (variable bounds are allowed), and as many equality
constraints as free (unfixed) variables. Returns the number of equations.
"""
function check_square(model::JuMP.Model)
    num_nonlinear_constraints(model) == 0 ||
        error("zero Hessian: model has legacy @NLconstraint constraints, which ignore this backend")
    neq = 0; nineq = 0
    for (F, S) in list_of_constraint_types(model)
        F == VariableRef && continue                      # bounds and fixings on single variables
        n = num_constraints(model, F, S)
        S <: JuMP.MOI.EqualTo ? (neq += n) : (nineq += n)
    end
    nfree = count(!is_fixed, all_variables(model))
    nineq == 0 || error("zero Hessian: model has $nineq inequality constraints; the zero Hessian needs a square system")
    neq == nfree || error("zero Hessian: $neq equality constraints but $nfree free variables; the zero Hessian needs a square system")
    return neq
end

"""
    zero_hessian!(model; on=true, check=true)

Use the zero Hessian on a JuMP `model` solved by Ipopt (call it before the solve).
With `check=true` the square-system guard runs inside `optimize!`, after the
model's closure has been applied, and throws an error if the system is not square.
`on=false` switches back to JuMP's exact Hessian and removes the guard.
"""
function zero_hessian!(model::JuMP.Model; on::Bool=true, check::Bool=true)
    if on
        set_attribute(model, JuMP.MOI.AutomaticDifferentiationBackend(), ZeroHessAD())
        check && set_optimize_hook(model, (m; kwargs...) -> (check_square(m); optimize!(m; ignore_optimize_hook=true, kwargs...)))
    else
        set_attribute(model, JuMP.MOI.AutomaticDifferentiationBackend(), _NL.SparseReverseMode())
        set_optimize_hook(model, nothing)
    end
    return model
end

# ---------------------------------------------------------------------------
# 2-3. Ipopt model and options
# ---------------------------------------------------------------------------
"""
    ipopt_model()

A new JuMP model with Ipopt. With GTAP Julia v1.0, pass it as `model=` both to
`generate_initial_model` and to every `rebuild_model!` call (that package's default
solver, NewtonJuMP, is used otherwise).
"""
ipopt_model() = JuMP.Model(Ipopt.Optimizer)

"""
    set_ipopt_options!(model, opts::AbstractString)
    set_ipopt_options!(model; kwargs...)

Set Ipopt options from a string such as `"max_resto_iter=150;max_cpu_time=900.0"`
(numbers are parsed as Int, then Float64, else kept as text) or from keywords,
e.g. `set_ipopt_options!(model; mu_strategy="adaptive")`.
"""
function set_ipopt_options!(model::JuMP.Model, opts::AbstractString)
    for kv in split(opts, ";", keepempty=false)
        k, v = strip.(split(kv, "=", limit=2))
        x = tryparse(Int, v)
        x === nothing && (x = tryparse(Float64, v))
        set_attribute(model, String(k), x === nothing ? String(v) : x)
    end
    return model
end
function set_ipopt_options!(model::JuMP.Model; kwargs...)
    for (k, v) in kwargs
        set_attribute(model, String(k), v)
    end
    return model
end

end # module
