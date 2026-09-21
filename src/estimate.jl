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
function loglikelihood(net::Network, θ::AbstractVector{<:Real}, X::AbstractMatrix{<:Real},
                        shots::AbstractVector{<:Real}, zeroshots::AbstractVector{<:Real})
    q = shrink.(Ref(net.noise), θ)
    Q = exp.(X * log.(q))
    p = (1 .+ Q) ./ 2
    return sum(@. zeroshots * log(p) + (shots - zeroshots) * log(max(1 - p, 1e-300)))
end

function loglikelihood_grad!(g::AbstractVector{<:Real}, net::Network, θ::AbstractVector{<:Real},
                              X::AbstractMatrix{<:Real}, shots::AbstractVector{<:Real},
                              zeroshots::AbstractVector{<:Real})
    q = shrink.(Ref(net.noise), θ)
    dq = dshrink.(Ref(net.noise), θ)
    Q = exp.(X * log.(q))
    c = @. Q * (zeroshots / (1 + Q) - (shots - zeroshots) / max(1 - Q, 1e-300))
    g .= (X' * c) .* (dq ./ q)
    return nothing
end

# θ̂ (MLE) from a design X and per-row (shots, zeros) counts. Rows with
# shots == 0 are dropped before fitting; X restricted to the remaining rows
# must have rank N (else the design is not identifiable).
function estimate(net::Network, X::AbstractMatrix{<:Integer}, shots::AbstractVector{<:Integer},
                   zeroshots::AbstractVector{<:Integer}; ℓmax::Real = 50.0)
    N = size(X, 2)
    keep = findall(>(0), shots)
    isempty(keep) && throw(ArgumentError("no shots to estimate from"))
    Xk = X[keep, :]
    rank(Xk; atol = 1e-9) == N || throw(ArgumentError("design is not identifiable"))
    shotsk = Float64.(shots[keep])
    zerosk = Float64.(zeroshots[keep])

    noise = net.noise
    tmax = θmax(noise)

    Qhat = clamp.(2 .* zerosk ./ shotsk .- 1, 1e-3, 1 - 1e-3)
    ℓ0 = clamp.(Xk \ (-log.(Qhat)), 1e-6, ℓmax)
    θ0 = clamp.(unshrink.(Ref(noise), exp.(-ℓ0)), 1e-6, tmax - 1e-6)

    f(θ) = -loglikelihood(net, θ, Xk, shotsk, zerosk)
    function g!(g, θ)
        loglikelihood_grad!(g, net, θ, Xk, shotsk, zerosk)
        g .*= -1
        return g
    end

    res = Optim.optimize(f, g!, zeros(N), fill(tmax - 1e-9, N), θ0, Optim.Fminbox(Optim.LBFGS()),
                          Optim.Options(g_tol = 1e-10, iterations = 500))
    return Optim.minimizer(res)
end

estimate(net::Network, ex::Experiment, result) = estimate(net, ex.X, result.shots, result.zeros)
