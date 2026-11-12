# Exp 7b (A4): the two-stage plug-in protocol of experiments/two_stage.jl (needs only simQNT).
using LinearAlgebra, Statistics
include(joinpath(@__DIR__, "..", "experiments", "two_stage.jl"))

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
        # the stage-2 protocol is the oracle design rounded to T2 shots: rounding efficiency >= 0.999 (README C1)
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
