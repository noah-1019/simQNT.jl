# Phase 4 (Exps 9, 10): the single-channel constants and the shot-budget formula.
using LinearAlgebra, Statistics

const _USTAR = 1.5936242600400400                       # PLAN_v0.5 R0

# --- R6: the integer single-channel optimum, bit flip ----------------------------------------------------
# theta -> (n*, P0 = (1 + q^n)/2); the values are PLAN_v0.5 §3 R6 (computed independently in Python, 10 digits).
@testset "R6 integer optimum table (bit flip)" begin
    for (θ, n, p0) in ((0.45, 1, 0.55), (0.4, 1, 0.6), (0.3, 1, 0.7), (0.2, 2, 0.68), (0.1, 4, 0.7048),
                       (0.05, 8, 0.715234), (0.01, 39, 0.727398), (0.001, 398, 0.725385))
        q = shrink(BitFlip(), θ)
        @test simQNT.best_length(q) == n
        @test (1 + q^n) / 2 ≈ p0 atol = 1e-6
    end
end

# --- simulating the optimal single-channel probe reproduces (1 + q^n)/2 ------------------------------------
# 2e6 shots of the optimal probe on a one-channel network between two terminals (Pauli-frame backend). The standard
# error of P0-hat is sqrt(P0 (1 - P0) / shots) = 3.2e-4; the repo convention is |z| < 4.5 with a fixed seed.
@testset "2e6 shots of the optimal single-channel probe" begin
    for (noise, θ) in ((BitFlip(), 0.05), (BitFlip(), 0.01), (Depolarizing(), 0.05), (Depolarizing(), 0.01))
        net = Network([(1, 2)], [1, 2], [θ]; noise)
        q = shrink(noise, θ)
        n = simQNT.best_length(q)
        shots = 2_000_000
        res = simulate(net, reshape([n], 1, 1), [shots]; rng = Xoshiro(hash((nameof(typeof(noise)), θ)) % UInt32), backend = PauliFrameBackend())
        p̂ = res.zeros[1] / shots
        p0 = (1 + q^n) / 2
        z = (p̂ - p0) / sqrt(p0 * (1 - p0) / shots)
        @test abs(z) < 4.5
        @test abs(p0 - 0.7254) < 0.011                    # and it is close to the universal 0.7254 (R0) at these thetas
    end
    # the exact predictions of R6 at the two thetas the plan names
    @test (1 + shrink(BitFlip(), 0.05)^8) / 2 ≈ 0.715234 atol = 1e-6
    @test (1 + shrink(BitFlip(), 0.01)^39) / 2 ≈ 0.727398 atol = 1e-6
end

# --- the budget formula (paper eq:mreq) ---------------------------------------------------------------------
# M_req(eps) = N (mean q l)^2 / (c H(u*) eps^2), H(u) = u^2 / expm1(u). For theta ~ U(0.05, 0.3), bit flip, eps = 0.01 the
# paper quotes 1074 N. The expected value is the quadrature of E[q l] over the uniform prior (independent of the package).
@testset "budget formula: 1074 N for bit flip on U(0.05, 0.3)" begin
    H(u) = u^2 / expm1(u)
    # E[q l] with q = 1 - 2 theta, l = -log q, theta ~ U(0.05, 0.3): midpoint rule, 200 000 nodes
    K = 200_000
    θs = 0.05 .+ 0.25 .* ((1:K) .- 0.5) ./ K
    qℓ = (1 .- 2 .* θs) .* (-log.(1 .- 2 .* θs))
    per_N = mean(qℓ)^2 / (1.0 * H(_USTAR) * 0.01^2)
    @test per_N ≈ 1074 atol = 0.5                                      # "about 1074 N" in the paper, to its printed digits

    # against the package: closed-form A optimum on N = 64 seeded draws (c = 1 for bit flip). The formula uses the
    # continuous n*; the package the integer optimum, whose A value is larger by at most max_theta H(u*) / H(2 n l):
    # compute that bound by brute force over the prior and require 1 <= measured/formula <= bound (small slack for draw noise).
    worst = maximum(H(_USTAR) / H(2 * simQNT.best_length(1 - 2θ) * -log(1 - 2θ)) for θ in range(0.05, 0.3, length = 2001))
    @test 1.0 < worst < 1.2
    ratios = Float64[]
    for k in 1:20
        N = 64
        θ = 0.05 .+ 0.25 .* rand(Xoshiro(k), N)
        q = shrink.(Ref(BitFlip()), θ)
        measured = closed_form_design(q).value / (N * 0.01^2) / N                    # M_crb / N
        formula = mean((1 .- 2θ) .* (-log.(1 .- 2θ)))^2 / (H(_USTAR) * 0.01^2)         # same draw, continuous n*
        push!(ratios, measured / formula)
    end
    @test all(ratios .>= 1 - 1e-9)                                                     # integer n* cannot beat the continuous optimum
    @test all(ratios .<= worst * (1 + 1e-9))
    @test mean(ratios) < 1.03
end
