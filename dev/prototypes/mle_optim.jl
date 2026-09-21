using LinearAlgebra, Optim, Random, Statistics

# MLE exactly as in oed_derivation.tex §"Quantum Parameter Estimation", in θ-coordinates.
#   p_i = (1 + Q_i)/2,  Q_i = ∏_μ q_μ^{A_iμ},  q_μ = shrink(θ_μ)
#   L(θ) = Σ_i k_i log p_i + (T_i − k_i) log(1 − p_i)          (binomial constant dropped)
#   ∂_μ L = Σ_i (A_iμ q'_μ / q_μ) Q_i ( k_i/(1+Q_i) − (T_i−k_i)/(1−Q_i) )        [see NOTE]
# NOTE: the paper writes ∂_μ p = −½ (n_μ/(1−2θ_μ)) Q, but ∂_μ Q = n_μ q'_μ Q / q_μ with q' = dq/dθ = −2
# for bit flip, so ∂_μ p = ½ ∂_μ Q = −(n_μ/q_μ) Q — the paper's expression is missing a factor of 2.
# (Check: single edge, n = 1: p = 1 − θ, dp/dθ = −1, not −½.)  The general form with q' also covers
# depolarizing (q' = −4/3).  A constant factor does not move the argmin but does break line searches
# that trust the gradient, so use the corrected form.
shrink(θ) = 1 - 2θ;  dshrink(θ) = -2.0                       # bit flip; depolarizing: 1 - 4θ/3, -4/3
function negloglik(θ, A, T, k)
    q = shrink.(θ)
    Q = exp.(A * log.(q))
    p = (1 .+ Q) ./ 2
    -sum(@. k * log(p) + (T - k) * log(max(1 - p, 1e-300)))
end
function negloglik_grad!(g, θ, A, T, k)
    q = shrink.(θ); dq = dshrink.(θ)
    Q = exp.(A * log.(q))
    c = @. Q * (k / (1 + Q) - (T - k) / max(1 - Q, 1e-300))     # per-probe factor
    g .= -(A' * c) .* (dq ./ q)                                 # −∂_μ L
    nothing
end
function mle(A, T, k; θmax = 0.5)
    N = size(A, 2)
    Qhat = clamp.(2 .* k ./ T .- 1, 1e-3, 1 - 1e-3)             # per-probe moment estimate of Q
    ℓ0 = clamp.(A \ (-log.(Qhat)), 1e-6, 50.0)                  # least squares in log space
    θ0 = clamp.((1 .- exp.(-ℓ0)) ./ 2, 1e-6, θmax - 1e-6)       # map to θ (unshrink)
    f(θ) = negloglik(θ, A, T, k)
    g!(g, θ) = negloglik_grad!(g, θ, A, T, k)
    res = optimize(f, g!, zeros(N), fill(θmax - 1e-9, N), θ0, Fminbox(LBFGS()),
                   Optim.Options(g_tol = 1e-10, iterations = 500))
    return Optim.minimizer(res), res
end

# finite-difference check of the gradient
let A = [0 0 2; 0 2 0; 8 0 0], T = [5000, 3000, 1000], k = [3200, 2100, 720], θ = [0.05, 0.175, 0.3]
    g = zeros(3); negloglik_grad!(g, θ, A, T, k)
    fd = [(negloglik(θ .+ 1e-6 .* (1:3 .== μ), A, T, k) - negloglik(θ .- 1e-6 .* (1:3 .== μ), A, T, k)) / 2e-6 for μ in 1:3]
    println("gradient vs finite differences: ", round.(g, digits=4), " vs ", round.(fd, digits=4))
end

# Monte-Carlo vs CRB on the constrained star(3) A-design (Python reference, OUTLINE_v2 §5.2)
θ = [0.05, 0.175, 0.3]; q = shrink.(θ)
A = [0 0 2; 0 2 0; 8 0 0]
p = [0.569406, 0.321738, 0.108856]
M = 100_000
T = round.(Int, p .* M)
rng = Xoshiro(1)
Q = vec(exp.(A * log.(q)));  P0 = (1 .+ Q) ./ 2
R = 200
θhats = zeros(R, 3)
for r in 1:R
    k = [count(_ -> rand(rng) < P0[i], 1:T[i]) for i in 1:3]
    θhats[r, :] = mle(A, T, k)[1]
end
bias = vec(mean(θhats, dims = 1)) .- θ
mse = sum(var(θhats, dims = 1)) + sum(bias .^ 2)
w = 4 .* Q .^ 2 ./ (1 .- Q .^ 2); G = A ./ q'
F = G' * ((T .* w) .* G)
println("θ̂ mean = ", round.(vec(mean(θhats, dims=1)), digits=5), "   true θ = ", θ)
println("empirical MSE = ", round(mse, sigdigits=4), "   CRB tr(F⁻¹) = ", round(tr(inv(F)), sigdigits=4), "   ratio = ", round(mse / tr(inv(F)), digits=3))
