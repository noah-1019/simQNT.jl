# Exp 7b (A4): the two-stage plug-in protocol of test/helpers/two_stage.jl (a copy of experiments/two_stage.jl in simQNT-experiments).
using LinearAlgebra, Statistics
include(joinpath(@__DIR__, "helpers", "two_stage.jl"))

_θ8 = collect(range(0.05, 0.3, length = 8))
_star8(noise, routing) = Network(star(8)..., _θ8; noise, routing)

@testset "f = 1 reproduces uninformed exactly on the same seed" begin
    for (noise, routing) in ((BitFlip(), HadamardShield()), (Depolarizing(), EulerTrail()))
        net = _star8(noise, routing)
        T = 5000
        u = uninformed_run(net, T; rng = Xoshiro(11))
        s = two_stage_run(net, T, 1.0; rng1 = Xoshiro(11), rng2 = Xoshiro(99))
        @test s.X == u.X && s.shots == u.shots && s.zeros == u.zeros
        @test s.θhat == u.θhat
        @test s.T1 == T
    end
end

# Information adds: the pooled information is (T1/T) M(seed) + (T2/T) M(stage 2) >= (T2/T) M(stage 2), and the A
# criterion is monotone, so  Phi(pool) <= Phi(stage 2) / (1 - T1/T)  and therefore eta_pool >= (1 - f) eta_design,
# EXACTLY (no tolerance beyond floating point): both etas are computed from the empirical shot counts at the true theta.
@testset "eta >= (1 - f) eta_design on every run" begin
    rng = Xoshiro(2027)
    n = 0
    for (noise, routing) in ((BitFlip(), HadamardShield()), (Depolarizing(), EulerTrail())), rep in 1:6, f in (0.02, 0.05, 0.1, 0.2), T in (5000, 20000)
        net = _star8(noise, routing)
        ref = design_value_at_truth(net)
        s = two_stage_run(net, T, f; rng1 = Xoshiro(hash((rep, f, T, 1))), rng2 = Xoshiro(hash((rep, f, T, 2))))
        eta = efficiency_at_truth(net, s.X, s.shots; reference = ref)
        eta_design = efficiency_at_truth(net, s.X2, s.counts2; reference = ref)
        @test eta >= (s.T - s.T1) / s.T * eta_design * (1 - 1e-12)
        @test s.T1 == round(Int, f * T)
        @test sum(s.shots) == T
        n += 1
    end
    @test n == 96                       # 2 noise models x 6 reps x 4 fractions x 2 budgets
end

@testset "with the design theta forced to the truth, eta >= 1 - f up to rounding" begin
    for (noise, routing) in ((BitFlip(), HadamardShield()), (Depolarizing(), EulerTrail())), f in (0.02, 0.05, 0.1, 0.2)
        net = _star8(noise, routing)
        T = 20000
        ref = design_value_at_truth(net)
        s = two_stage_run(net, T, f; rng1 = Xoshiro(5), rng2 = Xoshiro(6), θdesign = net.θ)
        eta = efficiency_at_truth(net, s.X, s.shots; reference = ref)
        # the stage-2 protocol is the oracle design rounded to T2 shots: rounding efficiency >= 0.999 (experiments/CLAUDE.md C1)
        @test eta >= (1 - f) * (1 - 1e-3)
        @test s.clip_events == 0
    end
end

@testset "clip events are counted" begin
    net = _star8(BitFlip(), HadamardShield())
    # tiny first stage: some theta-hat land on the box edge and are clipped to [1e-3, 0.499]
    clips = [two_stage_run(net, 5000, 0.02; rng1 = Xoshiro(k), rng2 = Xoshiro(k + 1)).clip_events for k in 1:60]
    @test all(0 .<= clips .<= 8)
    @test sum(clips) > 0
end

# --- the shield-aware first stage: every channel probed in isolation, n_i = 2, uniform ------------------------
# Under the shield a single-channel probe pays only for that channel (the transit is noise free), so unlike the
# out-and-back seed it identifies far channels on paths and trees. It does not exist under Euler routing.
@testset "isolated first stage (shield only)" begin
    net = _star8(BitFlip(), HadamardShield())
    X, c = seed_protocol(net, 8000; kind = :isolated)
    @test X == 2 .* Matrix{Int}(LinearAlgebra.I, 8, 8)
    @test c == fill(1000, 8)                                         # 8000 shots uniform over 8 channels
    @test all(feasible(net, X[k, :]) for k in 1:8)
    @test_throws ArgumentError seed_protocol(_star8(Depolarizing(), EulerTrail()), 8000; kind = :isolated)

    # f = 1 reproduces the isolated uninformed run on the same seed
    u = uninformed_run(net, 5000; rng = Xoshiro(3), first_stage = :isolated)
    s = two_stage_run(net, 5000, 1.0; rng1 = Xoshiro(3), rng2 = Xoshiro(4), first_stage = :isolated)
    @test s.X == u.X && s.shots == u.shots && s.θhat == u.θhat

    # information still adds: eta >= (1 - f) eta_design on every run (exact up to floating point)
    ref = design_value_at_truth(net)
    for rep in 1:8, f in (0.02, 0.05, 0.1, 0.2), T in (5000, 20000)
        r = two_stage_run(net, T, f; rng1 = Xoshiro(hash((rep, f, T, 1))), rng2 = Xoshiro(hash((rep, f, T, 2))), first_stage = :isolated)
        eta = efficiency_at_truth(net, r.X, r.shots; reference = ref)
        eta_design = efficiency_at_truth(net, r.X2, r.counts2; reference = ref)
        @test eta >= (r.T - r.T1) / r.T * eta_design * (1 - 1e-12)
    end

    # on a path the isolated first stage identifies the far channels: a path(16) bit flip with the plan's 1.5% first
    # stage (T = 20000, f = 0.02, so 400 shots over 15 channels) gives a far better pooled design than the seed
    edges, terminals = path(16)
    θ = collect(range(0.05, 0.3, length = 15))
    pnet = Network(edges, terminals, θ)
    pref = design_value_at_truth(pnet)
    eta(first_stage) = median([efficiency_at_truth(pnet, r.X, r.shots; reference = pref) for rep in 1:20 for r in
        (two_stage_run(pnet, 20_000, 0.1; rng1 = Xoshiro(rep), rng2 = Xoshiro(100 + rep), first_stage = first_stage),)])
    @test eta(:isolated) > 0.8                                       # near the oracle
    @test eta(:out_and_back) < 0.2                                   # the finding of Exp 7b: the seed cannot
end

# --- Exp 7c: low-noise keywords (θfloor, n_iso) ------------------------------------------------------------------
@testset "clipping floor θfloor" begin
    net = Network(star(8)..., fill(5e-4, 8); noise = BitFlip(), routing = HadamardShield())
    T = 20_000
    kw = (rng1 = Xoshiro(1), rng2 = Xoshiro(2), θdesign = fill(5e-4, 8))
    s = two_stage_run(net, T, 0.1; kw..., θfloor = 1e-5)
    @test s.clip_events == 0                                         # a forced design point is never counted as clipped
    @test s.θdesign == fill(5e-4, 8)                                 # 5e-4 is above the floor 1e-5: not clipped
    s0 = two_stage_run(net, T, 0.1; kw...)                           # default floor 1e-3 lifts 5e-4 to 1e-3
    @test s0.θdesign == fill(1e-3, 8)
    # the first-stage estimate itself is clipped to the floor: with 25 isolated runs per channel at θ = 1e-3 most estimates are 0
    net3 = Network(star(8)..., fill(1e-3, 8); noise = BitFlip(), routing = HadamardShield())
    r = two_stage_run(net3, 200 * 5, 0.2; rng1 = Xoshiro(3), rng2 = Xoshiro(4), first_stage = :isolated, θfloor = 1e-5)
    @test all(r.θdesign .>= 1e-5 - 1e-18) && all(r.θdesign .<= 0.5 - 1e-3 + 1e-18)
    @test count(r.θfirst .<= 1e-9) == count(r.θdesign .== 1e-5) + count((r.θfirst .<= 1e-9) .& (r.θdesign .> 1e-5))
end

@testset "isolated first stage with n_iso crossings" begin
    net = _star8(BitFlip(), HadamardShield())
    X, c = seed_protocol(net, 8000; kind = :isolated, n_iso = 20)
    @test X == 20 .* Matrix{Int}(LinearAlgebra.I, 8, 8)
    @test c == fill(1000, 8)
    @test seed_protocol(net, 8000; kind = :isolated)[1] == 2 .* Matrix{Int}(LinearAlgebra.I, 8, 8)        # default unchanged
    @test_throws ArgumentError seed_protocol(net, 8000; kind = :isolated, n_iso = 3)
    @test_throws ArgumentError seed_protocol(net, 8000; kind = :isolated, n_iso = 0)
    # f = 1 reproduces the long isolated uninformed run on the same seed
    u = uninformed_run(net, 5000; rng = Xoshiro(3), first_stage = :isolated, n_iso = 20)
    s = two_stage_run(net, 5000, 1.0; rng1 = Xoshiro(3), rng2 = Xoshiro(4), first_stage = :isolated, n_iso = 20)
    @test s.X == u.X && s.shots == u.shots && s.θhat == u.θhat
    @test all(s.X .∈ Ref((0, 20)))
end

# The reason for the long isolated variant, from the formula and not from the code: at θ = 0.001 with 25 runs per channel the
# first-stage estimate of a channel is exactly 0 when all 25 outcomes are 0, which has probability ((1 + Q)/2)^25, Q = (1 - 2θ)^n:
# 0.9513 at n = 2 and 0.6093 at n = 20. A fraction of zeros that shrinks with n is the point.
@testset "fraction of zero first-stage estimates at θ = 0.001, 25 runs per channel" begin
    net = Network(star(8)..., fill(0.001, 8); noise = BitFlip(), routing = HadamardShield())
    for (n, expected) in ((2, 0.9513), (20, 0.6093))
        Q = (1 - 2 * 0.001)^n
        p0 = ((1 + Q) / 2)^25
        @test isapprox(p0, expected; atol = 5e-4)
        nz, ntot = 0, 0
        for rep in 1:400
            u = uninformed_run(net, 200; rng = Xoshiro(hash((n, rep))), first_stage = :isolated, n_iso = n)    # 200 / 8 = 25 runs per channel
            @test all(u.shots .== 25)
            nz += count(u.θhat .<= 1e-6); ntot += 8
        end
        z = (nz / ntot - p0) / sqrt(p0 * (1 - p0) / ntot)
        @test abs(z) < 4.5
    end
end
