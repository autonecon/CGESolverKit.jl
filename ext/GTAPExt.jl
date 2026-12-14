"""
Extension of CGESolverKit for the Julia GTAP v7 model (GlobalTradeAnalysisProjectModelV7):
`solve!` (one solve with retries) and `solve_in_steps!` (multi-step solution) on its model containers.
Loaded automatically when both packages are loaded.
"""
module GTAPExt

using CGESolverKit, JuMP
using GlobalTradeAnalysisProjectModelV7: run_model!
import CGESolverKit: solve!, solve_in_steps!

# ---------------------------------------------------------------------------
# One solve with an optional retry
# ---------------------------------------------------------------------------
"""
    solve!(mc; max_iter=80, retry=true, retry_factor=4, zero_hess=true, exact_fallback=true, ipopt_opts="")

Solve the model container `mc` once with Ipopt. If it does not converge and
`retry` is true, try again once with `retry_factor * max_iter` iterations from
the same start. With `zero_hess` and `exact_fallback` (both default), a last try
uses the exact Hessian, for maps where the zero Hessian's conditions fail (for
example a solve that needs Ipopt's restoration phase). Returns `true` if solved
(results are then in `mc.data`), `false` otherwise (`mc.data` keeps the start).

Note: `run_model!` itself does not raise an error when a solve fails, so check
the returned value.
"""
function solve!(mc; max_iter::Int=80, retry::Bool=true, retry_factor::Int=4, zero_hess::Bool=true,
                exact_fallback::Bool=true, ipopt_opts::AbstractString="")
    tries = Tuple{Int,Bool}[(max_iter, zero_hess)]
    retry && push!(tries, (retry_factor * max_iter, zero_hess))
    zero_hess && exact_fallback && push!(tries, (retry ? retry_factor * max_iter : max_iter, false))
    for (mi, zh) in tries
        zero_hessian!(mc.model; on=zh)
        isempty(ipopt_opts) || set_ipopt_options!(mc.model, ipopt_opts)
        run_model!(mc; max_iter=mi)
        if is_solved_and_feasible(mc.model)
            zh || !zero_hess || println(stderr, "  solved with the exact Hessian (fallback)")
            zero_hess && zero_hessian!(mc.model; on=true)   # back to the zero Hessian for later solves
            return true
        end
        println(stderr, "  solve did not converge in $mi iterations", zh ? "" : " (exact Hessian)")
    end
    zero_hess && zero_hessian!(mc.model; on=true)
    return false
end

# ---------------------------------------------------------------------------
# Multi-step solution
# ---------------------------------------------------------------------------
"""
    solve_in_steps!(mc, start; steps=8, power=1.0, kwargs...)

Apply the shock now in `mc.data` in `steps` smaller steps, starting from the
solved data `start` (for example a deepcopy of `mc.data` taken before the shock
was set). Every numeric data entry that differs between `start` and the
shocked data moves along a straight line; each step's solve starts from the
last step's solution, as in GEMPACK's multi-step solutions (Harrison and
Pearson 1996, Computational Economics 9, 83-127). The last step lands exactly
on the shocked data, so the final solution is the same as a one-shot solve.

`power` p > 1 takes large steps first and small ones near the target:
the share of the shock applied after step j is 1 - (1 - j/steps)^p.
Other keywords go to `solve!`. Returns `true` if every step solved.
"""
function solve_in_steps!(mc, start; steps::Int=8, power::Real=1.0, kwargs...)
    steps >= 1 || error("steps must be at least 1")
    power > 0 || error("power must be positive")
    target = deepcopy(mc.data)
    changed = [k for k in keys(target) if haskey(start, k) && !isequal(target[k], start[k])]
    isempty(changed) && return solve!(mc; kwargs...)
    for j in 1:steps
        w = 1 - (1 - j / steps)^power          # share of the shock applied so far
        for k in changed
            a, b = start[k], target[k]
            if j == steps
                mc.data[k] = deepcopy(b)       # last step: exactly the shocked data
            elseif a isa AbstractArray{<:Real}
                v = copy(b)
                for i in eachindex(v)          # interpolate finite cells, keep the rest as shocked
                    isfinite(a[i]) && isfinite(b[i]) && (v[i] = a[i] + w * (b[i] - a[i]))
                end
                mc.data[k] = v
            elseif a isa Real
                mc.data[k] = a + w * (b - a)
            else
                mc.data[k] = deepcopy(b)
            end
        end
        ok = solve!(mc; kwargs...)
        println(stderr, "  step $j of $steps: ", ok ? "solved" : "failed")
        ok || return false
    end
    return true
end

end # module
