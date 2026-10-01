using Random, Statistics

# --- optimal_design dispatch ---
let (edges, terminals) = star(3)
    netshield = Network(edges, terminals, 0.1)
    neteuler = Network(edges, terminals, 0.1; routing = EulerTrail())
    @test optimal_design(netshield).status == :closed_form
    @test optimal_design(neteuler).status == :optimal

    d1 = optimal_design(netshield; θ = [0.1, 0.1, 0.1])
    d2 = optimal_design(netshield; θ = [0.4, 0.1, 0.1])
    @test d1.X != d2.X || d1.p != d2.p
end

# --- design_experiment on the §5.2 star(3) instance ---
let (edges, terminals) = star(3), θ = [0.05, 0.175, 0.3]
    net = Network(edges, terminals, θ; routing = EulerTrail())
    ex = design_experiment(net, 1000)
    @test sum(ex.counts) == 1000
    # v0.4: 0.991971397579/M is the optimum certified over every feasible route in
    # {0..12}^3 (test_oed_design.jl); the pre-v0.4 value 1.173961349e-3 missed the
    # pass-through probe [1,0,1] (KW efficiency 0.57 on that box).
    @test ex.crb_relaxed ≈ 0.991971397579e-3 rtol = 1e-8
    @test ex.crb_exact ≈ 0.0009919729796 rtol = 1e-6
    @test 0.99 < ex.efficiency <= 1.0 + 1e-6
    @test ex.certificate.certified
end

# --- CRB validation (CLAUDE.md item 2) ---
function _crb_validation(net, ex, θtrue; R, rng)
    N = length(θtrue)
    θhats = zeros(R, N)
    for r in 1:R
        res = simulate(net, ex; rng)
        θhats[r, :] = estimate(net, ex, res)
    end
    bias = vec(mean(θhats, dims = 1)) .- θtrue
    mse = sum(var(θhats, dims = 1)) + sum(bias .^ 2)
    crbval = crb(net, ex; θ = θtrue)
    return mse, crbval, bias
end

@testset "CRB validation (slow)" begin
    let (edges, terminals) = star(3), θ = [0.05, 0.175, 0.3]
        net = Network(edges, terminals, θ; routing = EulerTrail())
        ex = design_experiment(net, 20_000)
        mse, crbval, bias = _crb_validation(net, ex, θ; R = 60, rng = Xoshiro(11))
        @test 0.6 <= mse / crbval <= 1.6
        @test maximum(abs.(bias)) < 3 * sqrt(crbval / 60)
    end

    let (edges, terminals) = path(4), θ = [0.05, 0.175, 0.3]
        net = Network(edges, terminals, θ; noise = Depolarizing(), routing = EulerTrail())
        ex = design_experiment(net, 20_000)
        mse, crbval, bias = _crb_validation(net, ex, θ; R = 60, rng = Xoshiro(12))
        @test 0.6 <= mse / crbval <= 1.6
        @test maximum(abs.(bias)) < 3 * sqrt(crbval / 60)
    end

    let (edges, terminals) = random_graph(8, 3, 0.35; rng = Xoshiro(3))
        θ = fill(0.15, length(edges))
        net = Network(edges, terminals, θ; routing = EulerTrail())
        ex = design_experiment(net, 20_000)
        mse, crbval, bias = _crb_validation(net, ex, θ; R = 60, rng = Xoshiro(13))
        @test 0.6 <= mse / crbval <= 1.6
        @test maximum(abs.(bias)) < 3 * sqrt(crbval / 60)
    end
end

# --- Shield beats Euler (CLAUDE.md item 4) ---
@testset "shield beats euler (slow)" begin
    (edges, terminals) = dumbbell(2, 2)
    θ = [0.05, 0.1125, 0.175, 0.2375, 0.3]
    netshield = Network(edges, terminals, θ)
    neteuler = Network(edges, terminals, θ; routing = EulerTrail())
    M = 5000
    exs = design_experiment(netshield, M)
    exe = design_experiment(neteuler, M)
    @test crb(netshield, exs) < 0.75 * crb(neteuler, exe)

    R = 40
    mses, _, _ = _crb_validation(netshield, exs, θ; R, rng = Xoshiro(21))
    msee, _, _ = _crb_validation(neteuler, exe, θ; R, rng = Xoshiro(22))
    @test mses / msee < 0.9
end
