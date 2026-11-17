using Random, LinearAlgebra

# --- gradient check vs central finite differences, both noise families ---
let (edges3, terminals3) = star(3)
    X = [0 0 2; 0 2 0; 8 0 0]
    shots = [5000, 3000, 1000]
    zeroshots = [3200, 2100, 720]
    θ = [0.05, 0.175, 0.29]
    h = 1e-6
    for noise in (BitFlip(), Depolarizing())
        net = Network(edges3, terminals3, 0.1; noise = noise,
                       routing = noise isa BitFlip ? HadamardShield() : EulerTrail())
        g = zeros(3)
        simQNT.loglikelihood_grad!(g, net, θ, X, shots, zeroshots)
        fd = [(simQNT.loglikelihood(net, θ .+ h .* (1:3 .== i), X, shots, zeroshots) -
               simQNT.loglikelihood(net, θ .- h .* (1:3 .== i), X, shots, zeroshots)) / (2h) for i in 1:3]
        @test g ≈ fd rtol = 1e-5
    end
end

# --- estimator sanity: single-edge closed form ---
let (edges, terminals) = star(3), θtrue = fill(0.05, 3)
    net = Network(edges, terminals, θtrue)
    X = 8 * Matrix{Int}(LinearAlgebra.I, 3, 3)
    M = 100_000
    rng = Xoshiro(11)
    res = simulate(net, X, fill(M, 3); rng)
    θhat = estimate(net, X, res.shots, res.zeros)

    closed = [simQNT.unshrink(BitFlip(), (2 * res.zeros[i] / M - 1)^(1 / 8)) for i in 1:3]
    @test θhat ≈ closed atol = 1e-6

    F = qfim(X, res.shots, shrink.(Ref(BitFlip()), θtrue))
    σ = sqrt.(diag(inv(F)))
    @test all(abs.(θhat .- θtrue) .< 3 .* σ)
end

# --- rows with shots == 0 are dropped; non-identifiable X errors ---
let (edges, terminals) = star(3)
    net = Network(edges, terminals, 0.05)
    X3 = 8 * Matrix{Int}(LinearAlgebra.I, 3, 3)
    # a 4th row with shots == 0 must not error and must not affect the fit
    # (it's dropped before the remaining rows, which still span R^3, are fit).
    Xwithzero = vcat(X3, [1 1 1])
    shots = [1000, 1000, 1000, 0]
    zeroshots = [900, 900, 900, 0]
    θhat = estimate(net, Xwithzero, shots, zeroshots)
    θhat3 = estimate(net, X3, shots[1:3], zeroshots[1:3])
    @test θhat == θhat3

    Xbad = [8 0 0; 0 8 0]     # only spans 2 of 3 directions
    @test_throws ArgumentError estimate(net, Xbad, [1000, 1000], [900, 900])
end

# --- v0.4 warm start: both inits reach the same maximum of the likelihood ---
let (edges, terminals) = full_tree(2, 2), θ = [0.05, 0.1, 0.15, 0.2, 0.25, 0.3]
    net = Network(edges, terminals, θ; routing = EulerTrail())
    ex = design_experiment(net, 20_000)
    res = simulate(net, ex; rng = Xoshiro(21))
    a = estimate(net, ex, res)
    b = estimate(net, ex, res; init = :unweighted)
    @test a ≈ b atol = 1e-6
    @test_throws ArgumentError estimate(net, ex, res; init = :bogus)
end

# --- plateau failures of the weighted start (Phase 3 of the paper-1 v3 diagnosis; fix of v0.5.1) ------------------------
# Four repetitions of long-probe designs (depolarizing, Euler routing, theta of order 1e-2 and 1e-3) on which L-BFGS from the
# weighted least-squares start stops on a flat plateau with one channel at theta_max / 2 = 0.375 and a likelihood far below the
# truth's. The expected likelihoods are those of the restarts of the diagnosis (test/fixtures/estimate_plateau_expected.csv, written
# by experiments/make_estimate_fixture.jl): L_default is what the single-start estimate returned, L_best the best of 26 starts.
@testset "multistart escapes the plateau of the weighted start" begin
    fx = joinpath(@__DIR__, "fixtures")
    rows(f) = [split(l, ",") for l in readlines(joinpath(fx, f))[2:end]]               # header dropped, no quoting in these files
    pr, th, ex = rows("estimate_plateau_probes.csv"), rows("estimate_plateau_theta.csv"), rows("estimate_plateau_expected.csv")
    @test length(ex) == 4
    for (case, Ltrue, Ldefault, Lbest) in ex
        Ltrue, Ldefault, Lbest = parse(Float64, Ltrue), parse(Float64, Ldefault), parse(Float64, Lbest)
        p = filter(r -> r[1] == case, pr); θ = [parse(Float64, r[3]) for r in th if r[1] == case]
        X = reduce(vcat, (permutedims(parse.(Int, split(r[3], ";"))) for r in p))
        shots = [parse(Int, r[4]) for r in p]; zs = [parse(Int, r[5]) for r in p]
        net = Network(star(length(θ))..., θ; noise = Depolarizing(), routing = EulerTrail())
        L(t) = simQNT.loglikelihood(net, t, X, shots, zs)
        @test L(θ) ≈ Ltrue rtol = 1e-9
        old = estimate(net, X, shots, zs; multistart = false)               # the single weighted start: the plateau
        @test L(old) ≈ Ldefault rtol = 1e-9
        @test maximum(old) > 0.37 && L(old) < Ltrue - 10
        new = estimate(net, X, shots, zs)                                   # default: multistart
        @test L(new) >= Lbest - 1e-6
        @test L(new) >= Ltrue - 0.2                                              # not below the truth's likelihood (L_best - L_true >= 0.07 here)
        @test sum(abs2, new .- θ) < 1e-3
        @test estimate(net, X, shots, zs; init = :unweighted, multistart = false) ≈ new atol = 1e-6   # the other start alone also works here
    end
end

@testset "multistart changes nothing when the weighted start already finds the maximum" begin
    (edges, terminals) = full_tree(2, 2); θ = [0.05, 0.1, 0.15, 0.2, 0.25, 0.3]
    net = Network(edges, terminals, θ; routing = EulerTrail())
    ex = design_experiment(net, 20_000)
    res = simulate(net, ex; rng = Xoshiro(21))
    @test estimate(net, ex, res) == estimate(net, ex, res; multistart = false)
end
