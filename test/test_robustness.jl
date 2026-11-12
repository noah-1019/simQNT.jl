# Proposition 6 (cost of a wrong design point, QNT_paper/version2/adaptive.tex) on the shield, bit flip.
# Port of QNT_paper/verification/adaptive_claims.py part 1. The expected values are the proposition's formulas,
# evaluated by hand from the single-channel information s(n) = 4 n^2 / (expm1(2 n l) q^2); the design under test is
# the package's `closed_form_design` at the wrong theta, scored by the package at the true theta.
using LinearAlgebra, Statistics

_info(n, q) = 4 * n^2 / (expm1(-2 * n * log(q)) * q^2)       # true information of an n-crossing single-channel probe
# brute-force integer optimum of n^2 / expm1(2 n l) (the python script's best_n), independent of simQNT.best_length
function _best_n(q)
    ℓ = -log(q)
    c0 = 1.5936242600400400 / (2ℓ)
    cands = unique([max(1, floor(Int, c0)), max(1, ceil(Int, c0))])
    return cands[argmax([n^2 / expm1(2n * ℓ) for n in cands])]
end

function _prop6(θ, θh)
    q, qh = 1 .- 2 .* θ, 1 .- 2 .* θh
    nt = _best_n.(q); nh = _best_n.(qh)
    s = _info.(nt, q); sh = _info.(nh, qh); st = _info.(nh, q)
    ρ = minimum(st ./ s)
    κ = max(maximum(sh ./ s), maximum(s ./ sh))
    bound = (sqrt(κ) + 1 / sqrt(κ))^2 / (4ρ)
    deff = exp(mean(log.(st ./ s)))
    # the package: design at theta-hat, evaluate at theta
    d_hat = closed_form_design(qh)
    ratio = simQNT.criterion_value(:A, info_matrix(d_hat.p, d_hat.X, q)) / closed_form_design(q).value
    dD = closed_form_design(qh; criterion = :D)
    deff_pkg = exp((closed_form_design(q; criterion = :D).value - simQNT.criterion_value(:D, info_matrix(dD.p, dD.X, q))) / length(θ))
    return (ratio = ratio, ρ = ρ, κ = κ, bound = bound, deff = deff, deff_pkg = deff_pkg, nh = nh, nt = nt)
end

@testset "Proposition 6 reproduces R4 (star(8), bit flip, design at 1.25 theta)" begin
    θ = collect(range(0.05, 0.3, length = 8))
    r = _prop6(θ, 1.25 .* θ)
    @test r.nt == [8, 4, 3, 2, 2, 1, 1, 1]                           # R1a
    @test r.ratio ≈ 1.028665 atol = 1e-6
    @test r.ρ ≈ 0.912520 atol = 1e-6
    @test r.κ ≈ 1.515358 atol = 1e-6
    @test r.bound ≈ 1.143884 atol = 1e-6
    @test r.deff ≈ 0.970096 atol = 1e-6
    @test r.deff_pkg ≈ r.deff rtol = 1e-9                             # the package's D efficiency is the same number
end

@testset "Proposition 6 holds on 500 random cases" begin
    rng = Xoshiro(7)
    viol_A = viol_D = 0
    min_margin = Inf
    for _ in 1:500
        N = rand(rng, 2:64)
        θ = 0.01 .+ 0.39 .* rand(rng, N)
        scale = exp.(randn(rng, N) .* (0.02 + 0.68 * rand(rng)))
        θh = clamp.(θ .* scale, 1e-3, 0.49)
        r = _prop6(θ, θh)
        r.ratio <= r.bound * (1 + 1e-12) || (viol_A += 1)
        r.deff_pkg >= r.ρ * (1 - 1e-12) || (viol_D += 1)
        min_margin = min(min_margin, r.bound / r.ratio)
        @test r.ratio >= 1 - 1e-12                                    # nothing beats the oracle design
    end
    @test viol_A == 0
    @test viol_D == 0
    @test min_margin >= 1.0
end

@testset "design at delta = 0 is the oracle" begin
    θ = collect(range(0.05, 0.3, length = 8))
    q = 1 .- 2 .* θ
    d0 = closed_form_design(q)
    d_hat = closed_form_design(shrink.(Ref(BitFlip()), θ .* (1 + 0.0)))
    @test d_hat.X == d0.X && d_hat.p == d0.p
    @test simQNT.criterion_value(:A, info_matrix(d_hat.p, d_hat.X, q)) / d0.value ≈ 1.0 atol = 1e-12
end
