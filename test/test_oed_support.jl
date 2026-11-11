using LinearAlgebra

# --- efficient_apportionment ---
@test simQNT.efficient_apportionment([0.6, 0.3, 0.1], 10) == [6, 3, 1]
@test_throws ArgumentError simQNT.efficient_apportionment([0.5, 0.5], 1)
let rng = Xoshiro(3)
    for _ in 1:50
        s = rand(rng, 2:6)
        p = rand(rng, s) .+ 0.01
        p ./= sum(p)
        M = rand(rng, s:(s+50))
        n = simQNT.efficient_apportionment(p, M)
        @test sum(n) == M
        @test all(>=(1), n)
    end
end

# --- prune never drops below identifiability ---
let q = [0.9, 0.9, 0.9], X = [8 0 0; 0 8 0; 0 0 3]
    # a 1e-9 weight on the only row spanning direction 3 (far below prune's default tol)
    d = Design([0.5, 0.5 - 1e-9, 1e-9], X, q, :A, 0.0, :test, collect(1:3))
    pruned = prune(d)
    @test 3 in pruned.support
    @test rank(directions(pruned.X[pruned.support, :], q); atol = 1e-9) == 3
    @test sum(pruned.p) ≈ 1.0
end

# --- reduce_support: bounded support, unchanged info matrix ---
let q = [0.9, 0.85], X = simQNT.box_routes([3, 3])
    K = size(X, 1)
    p = fill(1 / K, K)
    d = Design(p, X, q, :A, 0.0, :test, collect(1:K))
    red = reduce_support(d)
    N = length(q)
    @test length(red.support) <= N * (N + 1) ÷ 2 + 1
    @test Matrix(info_matrix(p, X, q)) ≈ Matrix(info_matrix(red)) atol = 1e-9
end

# --- protocol_matrix / efficiency smoke test ---
let θ = [0.05, 0.175, 0.3], q = shrink.(Ref(BitFlip()), θ)
    d = closed_form_design(q)
    X, counts = protocol_matrix(d, 1000)
    @test sum(counts) == 1000
    @test all(>=(1), counts)
    eff = efficiency(d, X, counts)
    @test 0.99 < eff <= 1.0 + 1e-6
end

# --- C1 (R13): pruning must not cost the M-shot protocol its bound ---
# Depolarizing path, N = 31, draw r = 2, exactly as experiments/common.jl `draw(:path, 31, 2)` builds it
# (path(32) is deterministic; theta is the first N variates of Xoshiro(hash((:path, 31, r)) % UInt32)).
# Pruned at tol = 1e-4 (v0.4), the 4.1e-4 of weight on the heavily-informed channels' routes was dropped
# and the M-shot bound was 39.27x the relaxed bound (QNT_paper/verification/prune_threshold.jl).
let M = 20_000, (edges, terminals) = path(32)
    θ = 0.05 .+ 0.25 .* rand(Xoshiro(hash((:path, 31, 2)) % UInt32), 31)
    net = Network(edges, terminals, θ; noise = Depolarizing())
    ex = design_experiment(net, M; criterion = :A)
    # qcrb(rounded) * M / value: 1 = rounding and pruning lose nothing
    @test ex.crb_exact / ex.crb_relaxed < 1.001
    @test ex.efficiency > 0.999
    @test rank(directions(ex.pruned.X[ex.pruned.support, :], ex.pruned.q); atol = 1e-9) == 31
end

# --- A1: what a protocol costs in channel uses and walk length ---
# Hand-built star(3) protocol: probes [2,0,0] x3, [0,2,0] x2, [1,0,1] x5, M = 10; every probe crosses 2 channels,
# so sensing = hops = 2 per shot, under either routing (no shielded transit is needed on a star).
let θ = [0.05, 0.175, 0.3], (edges, terminals) = star(3), X = [2 0 0; 0 2 0; 1 0 1], counts = [3, 2, 5]
    for routing in (EulerTrail(), HadamardShield())
        net = Network(edges, terminals, θ; routing)
        c = simQNT.protocol_cost(net, X, counts)
        @test c.sensing_per_shot ≈ (3 * 2 + 2 * 2 + 5 * 2) / 10
        @test c.hops_per_shot ≈ 2.0
        @test c.max_hops == 2
    end
end
# path(4) (nodes 1-2-3-4, terminals 1 and 4), bit flip, shield: [0,1,0] is one sensing crossing of the middle
# channel plus 2 shielded transits (1->2 and 3->4) = 3 hops; [1,0,1] is 2 sensing + 1 shielded (2->3) = 3 hops.
let θ = [0.05, 0.175, 0.3], (edges, terminals) = path(4), X = [0 1 0; 1 0 1], counts = [4, 6]
    net = Network(edges, terminals, θ; routing = HadamardShield())
    c = simQNT.protocol_cost(net, X, counts)
    @test c.sensing_per_shot ≈ (4 * 1 + 6 * 2) / 10
    @test c.hops_per_shot ≈ (4 * 3 + 6 * 3) / 10
    @test c.max_hops == 3
    for k in 1:2
        w = compile(net, X[k, :])
        @test length(w) == sum(X[k, :]) + simQNT.nshielded(w)     # hops = sensing + shielded
    end
end
