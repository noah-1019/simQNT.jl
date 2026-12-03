# The paper's MLE (`oed_derivation.tex` §"Quantum Parameter Estimation"), in
# θ-coordinates, with the paper's gradient corrected by the factor of 2 noted
# in OUTLINE_v2.md §2.4 item 17 and generalized to both noise families
# through `dshrink`:
#
#   q = shrink.(noise, θ);  Q = exp.(X * log.(q));  p = (1 .+ Q) ./ 2   (per-probe P0)
#   L(θ) = Σ_i k_i log(p_i) + (T_i − k_i) log(1 − p_i)      (binomial constant dropped)
#   ∂_μ L = Σ_i (X_iμ q'_μ / q_μ) Q_i (k_i/(1+Q_i) − (T_i−k_i)/(1−Q_i))
#
# Paper erratum (do not "fix" the paper itself): its formula for ∂_μ p is
# missing a factor of 2 -- see OUTLINE_v2.md §2.4 item 17 for the check.
#
# Evaluated in log-shrinkage coordinates u = X * (-log q), Q = e^-u: the
# one-outcome probability 1 - p = (1 - Q)/2 = -expm1(-u)/2 has no cancellation
# when Q -> 1, where the direct 1 - (1+Q)/2 loses the leading digits.
function loglikelihood(net::Network, θ::AbstractVector{<:Real}, X::AbstractMatrix{<:Real},
                        shots::AbstractVector{<:Real}, zeroshots::AbstractVector{<:Real})
    q = shrink.(Ref(net.noise), θ)
    u = X * (-log.(q))
    Q = exp.(-u)
    p = (1 .+ Q) ./ 2
    p1 = -expm1.(-u) ./ 2
    return sum(@. zeroshots * log(p) + (shots - zeroshots) * log(max(p1, 1e-300)))
end

function loglikelihood_grad!(g::AbstractVector{<:Real}, net::Network, θ::AbstractVector{<:Real},
                              X::AbstractMatrix{<:Real}, shots::AbstractVector{<:Real},
                              zeroshots::AbstractVector{<:Real})
    q = shrink.(Ref(net.noise), θ)
    dq = dshrink.(Ref(net.noise), θ)
    u = X * (-log.(q))
    Q = exp.(-u)
    c = @. Q * (zeroshots / (1 + Q) - (shots - zeroshots) / max(-expm1(-u), 1e-300))
    g .= (X' * c) .* (dq ./ q)
    return nothing
end

# θ̂ (MLE) from a design X and per-row (shots, zeros) counts. Rows with
# shots == 0 are dropped before fitting; X restricted to the remaining rows
# must have rank N (else the design is not identifiable).
#
# `init = :weighted` (default) is the Fisher-weighted warm start below; `init = :unweighted`
# is the pre-v0.4 ordinary least-squares start, kept so the two can be compared
# (experiments/validate_v04.jl). Both only choose where L-BFGS starts.
#
# `multistart = true` (default since v0.5.1) maximizes from BOTH starts and keeps the higher likelihood (the second start's result is
# taken only if it is higher by more than `multistart_tol` = 1e-6 in log-likelihood, so a run on which the first start already finds
# the maximum is unchanged). Why: with long probes (Q(n) ~ 0.45 at n ~ 100 crossings, theta ~ 1e-2 or less) a short row whose outcomes
# are all zeros has Q̂ clamped to 1 - 1e-3 and, through the weight T Q̂²/(1 - Q̂²), outweighs a row with thousands of runs; the weighted
# start then lands several times too low on one channel, the first L-BFGS step overshoots onto the flat region Q ≈ 0 (theta near
# theta_max / 2), and the optimizer stops there with a vanishing gradient and a likelihood far below the truth's (the 26 outliers of
# Exp 5; experiments/diagnose_outliers.jl). The unweighted start does not have this weakness. `multistart = false` is the single
# start of v0.5.0 and earlier, kept to reproduce old results.
"""
    estimate(net, X, shots, zeros; init = :weighted, multistart = true, ...) -> Vector{Float64}
    estimate(net, ex::Experiment, result; kw...) -> Vector{Float64}

Maximum-likelihood estimate `θ̂` of the per-channel noise strengths from per-row shot and zero
counts (for instance the output of [`simulate`](@ref)). Each row is a binomial with
`P₀ = (1 + Q(n))/2`; the likelihood is maximized with box-constrained L-BFGS on
`[0, θmax]`.

Rows with no shots are dropped; the remaining rows of `X` must have rank `N`, or an
`ArgumentError` is thrown. The optimizer starts from a Fisher-weighted (`init = :weighted`) or
ordinary (`:unweighted`) least-squares fit in log space. With `multistart = true` (default since
v0.5.1) it runs from both starts and keeps the one with the higher likelihood.
"""
function estimate(net::Network, X::AbstractMatrix{<:Integer}, shots::AbstractVector{<:Integer},
                   zeroshots::AbstractVector{<:Integer}; ℓmax::Real = 50.0, init::Symbol = :weighted,
                   multistart::Bool = true, multistart_tol::Real = 1e-6)
    init in (:weighted, :unweighted) || throw(ArgumentError("init must be :weighted or :unweighted"))
    N = size(X, 2)
    keep = findall(>(0), shots)
    isempty(keep) && throw(ArgumentError("no shots to estimate from"))
    Xk = X[keep, :]
    rank(Xk; atol = 1e-9) == N || throw(ArgumentError("design is not identifiable"))
    shotsk = Float64.(shots[keep])
    zerosk = Float64.(zeroshots[keep])

    noise = net.noise
    tmax = θmax(noise)

    f(θ) = -loglikelihood(net, θ, Xk, shotsk, zerosk)
    function g!(g, θ)
        loglikelihood_grad!(g, net, θ, Xk, shotsk, zerosk)
        g .*= -1
        return g
    end

    # Warm start: Fisher-weighted least squares in log-shrinkage space. Per row,
    # y = -log Q̂ estimates <x, l> with delta-method variance (1 - Q²)/(T Q²) =
    # 1/(T w(Q)/4), so rows are weighted by T Q²/(1 - Q²). Unweighted least squares
    # (pre-v0.4) lets a long, nearly-depolarized probe -- whose Q̂ is mostly noise --
    # pull the start as hard as a short, informative one.
    Qhat = clamp.(2 .* zerosk ./ shotsk .- 1, 1e-3, 1 - 1e-3)
    y = -log.(Qhat)
    function start(kind)
        wls = kind == :weighted ? sqrt.(shotsk .* Qhat .^ 2 ./ (1 .- Qhat .^ 2)) : ones(length(y))
        ℓ0 = clamp.((wls .* Xk) \ (wls .* y), 1e-6, ℓmax)
        return clamp.(unshrink.(Ref(noise), exp.(-ℓ0)), 1e-6, tmax - 1e-6)
    end
    maximize(kind) = Optim.minimizer(Optim.optimize(f, g!, zeros(N), fill(tmax - 1e-9, N), start(kind), Optim.Fminbox(Optim.LBFGS()),
                                                     Optim.Options(g_tol = 1e-10, iterations = 500)))

    θ = maximize(init)
    if multistart
        other = init == :weighted ? :unweighted : :weighted
        θ2 = maximize(other)
        f(θ2) < f(θ) - multistart_tol && (θ = θ2)               # f = -L: strictly higher likelihood only
    end
    return θ
end

estimate(net::Network, ex::Experiment, result; kw...) = estimate(net, ex.X, result.shots, result.zeros; kw...)
