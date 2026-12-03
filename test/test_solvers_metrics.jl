# src/solvers/metrics.jl (written in Phase 5, A3): design_value, design_efficiency, regret, always at the TRUE theta.
using LinearAlgebra, Statistics

const _R1_θ = collect(range(0.05, 0.3, length = 8))      # PLAN_v0.5 §3, R1-R5

@testset "design_value reproduces R1 (closed-form weights at R1's theta)" begin
    # R1a: bit flip closed-form A value 6.7156036916 (theta units; fisher_scale(BitFlip) = 1)
    qb = shrink.(Ref(BitFlip()), _R1_θ)
    db = closed_form_design(qb)
    @test design_value(db.X, db.p, qb) ≈ 6.7156036916 rtol = 1e-9
    @test design_value(db.X, 7 .* db.p, qb) ≈ 6.7156036916 rtol = 1e-9        # weights are normalized inside
    # R1c: depolarizing closed-form A value 8.6409507490 in theta units; design_value works in q units, so times 4/9
    qd = shrink.(Ref(Depolarizing()), _R1_θ)
    dd = closed_form_design(qd)
    @test fisher_scale(Depolarizing()) ≈ 4 / 9
    @test design_value(dd.X, dd.p, qd) ≈ 8.6409507490 * 4 / 9 rtol = 1e-9
    # R1b: bit flip D value det(M^-1)^(1/N) = 0.7087570861 (theta units): design_value(:D) is -logdet M
    dD = closed_form_design(qb; criterion = :D)
    @test exp(design_value(dD.X, dD.p, qb; criterion = :D) / 8) ≈ 0.7087570861 rtol = 1e-9
end

@testset "design_efficiency" begin
    edges, terminals = star(8)
    for noise in (BitFlip(), Depolarizing())
        net = Network(edges, terminals, _R1_θ; noise)
        for criterion in (:A, :D)
            d = optimal_design(net; criterion)
            @test design_efficiency(net, d.X, d.p; criterion) ≈ 1.0 atol = 1e-12            # the oracle design
            @test design_efficiency(net, d.X, 1000 .* d.p; criterion) ≈ 1.0 atol = 1e-12    # counts instead of weights
            # a worse design has efficiency in (0, 1): skewed weights 1, 2, 3, ... on the same rows (uniform would be
            # exactly D-optimal here, the D weights of the star being 1/N)
            u = design_efficiency(net, d.X, collect(1.0:size(d.X, 1)); criterion)
            @test 0 < u < 1 - 1e-6
        end
    end
    # seed_uniform on Exp 0's dumbbell(3,3), theta = range(0.05, 0.3, 7), bit flip: Exp 0 measured
    # crb_a(seed_uniform) / crb_a(A_opt) = 1.7751984983374276 on the rounded 20 000-shot protocols
    # (experiments/results/exp0_mse_vs_criterion.csv, the plan's "1.78"); the relaxed efficiency is its inverse up to
    # the apportionment of 20 000 shots (rounding efficiency >= 0.9999 on each side), so rtol = 1e-3.
    let (e, t) = dumbbell(3, 3), θ = collect(range(0.05, 0.3, length = 7))
        net = Network(e, t, θ)
        seed = out_and_back_seed(net)
        @test design_efficiency(net, seed, ones(size(seed, 1))) ≈ 1 / 1.7751984983374276 rtol = 1e-3
    end
    # `reference` is the cached Phi*: passing it changes nothing and skips the solve
    net = Network(edges, terminals, _R1_θ; noise = Depolarizing())
    d = optimal_design(net; criterion = :A)
    seed = out_and_back_seed(net)
    w = ones(size(seed, 1))
    @test design_efficiency(net, seed, w; reference = d.value) == design_efficiency(net, seed, w)
end

@testset "regret in theta units" begin
    edges, terminals = star(8)
    for noise in (BitFlip(), Depolarizing())
        net = Network(edges, terminals, _R1_θ; noise)
        d = optimal_design(net; criterion = :A)
        @test regret(net, d.X, d.p) ≈ 0 atol = 1e-9
        seed = out_and_back_seed(net)
        w = ones(size(seed, 1))
        q = shrink.(Ref(noise), _R1_θ)
        # (Phi - Phi*) / fisher_scale, by hand from the A value of the design
        @test regret(net, seed, w) ≈ (tr(inv(Matrix(info_matrix(w ./ sum(w), seed, q)))) - d.value) / fisher_scale(noise) rtol = 1e-9
        @test regret(net, seed, w; reference = d.value) ≈ regret(net, seed, w)
        # D: the gap of det(M^-1)^(1/N) per probe, in theta units
        dD = optimal_design(net; criterion = :D)
        @test regret(net, dD.X, dD.p; criterion = :D) ≈ 0 atol = 1e-9
        @test regret(net, seed, w; criterion = :D) > 0
    end
end

@testset "metrics are evaluated at the TRUE theta, not the design's (experiments/CLAUDE.md pitfall 1)" begin
    edges, terminals = star(8)
    net = Network(edges, terminals, _R1_θ; noise = Depolarizing())
    θ_wrong = _R1_θ .* 1.5
    ex = design_experiment(net, 20_000; θ = θ_wrong, criterion = :A)
    # the Experiment's own crb_exact is at the design's theta ...
    @test ex.crb_exact / fisher_scale(Depolarizing()) ≈ crb(net, ex; θ = θ_wrong) rtol = 1e-12
    # ... and differs from the truth by more than 5% here, so using it would be a bug
    @test abs(ex.crb_exact / fisher_scale(Depolarizing()) - crb(net, ex)) / crb(net, ex) > 0.05
    # design_efficiency of the wrong-theta design is below 1 at the truth, and 1 when the design theta is the truth
    @test design_efficiency(net, ex.design.X, ex.design.p) < 1 - 1e-3
    ex0 = design_experiment(net, 20_000; criterion = :A)
    @test design_efficiency(net, ex0.design.X, ex0.design.p) ≈ 1.0 atol = 1e-12
    @test ex0.crb_exact / fisher_scale(Depolarizing()) ≈ crb(net, ex0) rtol = 1e-12     # no wrong theta, no gap
end

# A design built at a much smaller theta crosses a channel so often that, at the true theta, the probe's Bloch length
# underflows (0.4^1000 ~ 1e-398 < floatmin, and already Q^2 = 0 at 800 crossings) and its information is exactly 0: the information matrix is singular and the
# design is infinitely bad at the truth. That is a result (efficiency 0, regret Inf), not an error: the two-stage runs of
# Exp 7b hit it when a first-stage estimate sits on the clip floor.
@testset "a design with zero information at the true theta has efficiency 0" begin
    net = Network(star(2)..., [0.3, 0.05])
    q = shrink.(Ref(BitFlip()), net.θ)
    X = [1000 0; 0 1]
    w = [0.5, 0.5]
    @test bloch_length([1000, 0], q) == 0.0                       # the underflow this test is about
    @test design_value(X, w, q) == Inf
    @test design_value(X, w, q; criterion = :D) == Inf
    @test design_efficiency(net, X, w) == 0.0
    @test design_efficiency(net, X, w; criterion = :D) == 0.0
    @test regret(net, X, w) == Inf
    @test regret(net, X, w; criterion = :D) == Inf
end
