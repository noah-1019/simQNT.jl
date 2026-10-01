edges, terminals = star(3)

# θ = 0 → no noise → every shot returns |0⟩.
for noise in (BitFlip(), Depolarizing())
    net0 = Network(edges, terminals, 0.0; noise = noise)
    for n in ([2, 0, 0], [1, 1, 0], [2, 2, 2])
        @test simulate(net0, n, 1000) == 1000
    end
end

net = Network(edges, terminals, 0.1)
@test simulate(net, [2, 0, 0], 0) == 0

# Running simulate repeatedly on the same Network must not throw (registers
# are freshly built per call and every shot ends measured/unassigned).
@test (simulate(net, [2, 0, 0], 50); simulate(net, [2, 0, 0], 50); true)

# --- Statistical tests against the closed form ---
M = 200_000
seed = 1234

let (e, t) = path(4), net = Network(e, t, [0.3, 0.1, 0.2]; noise = BitFlip())
    for n in ([1, 1, 1], [2, 2, 2])
        zeros = simulate(net, n, M; rng = Xoshiro(seed))
        p0 = P0(net, n)
        @test abs(zscore(zeros, M, p0)) < 4.5
    end
end

let (e, t) = path(4), net = Network(e, t, [0.3, 0.1, 0.2]; noise = Depolarizing())
    n = [1, 1, 1]
    zeros = simulate(net, n, M; rng = Xoshiro(seed))
    p0 = P0(net, n)
    @test p0 ≈ 0.69067 atol = 1e-4
    @test abs(zscore(zeros, M, p0)) < 4.5
end

let (e, t) = star(3), net = Network(e, t, [0.05, 0.05, 0.05]; noise = BitFlip())
    n = [8, 0, 0]
    zeros = simulate(net, n, M; rng = Xoshiro(seed))
    p0 = P0(net, n)
    @test p0 ≈ 0.5 * (1 + 0.9^8) atol = 1e-9
    @test abs(zscore(zeros, M, p0)) < 4.5
end

let (e, t) = dumbbell(2, 2), netd = Network(e, t, [0.1, 0.15, 0.2, 0.25, 0.05]; noise = BitFlip())
    n = [1, 0, 1, 0, 1]   # open walk between terminal 1 and terminal 3
    zeros = simulate(netd, n, M; rng = Xoshiro(seed))
    p0 = P0(netd, n)
    @test abs(zscore(zeros, M, p0)) < 4.5
end

# --- Reproducibility ---
let (e, t) = path(4)
    global netr = Network(e, t, [0.2, 0.2, 0.2]; noise = BitFlip())
end
a = simulate(netr, [1, 1, 1], 5000; rng = Xoshiro(7))
b = simulate(netr, [1, 1, 1], 5000; rng = Xoshiro(7))
@test a == b
c = simulate(netr, [1, 1, 1], 5000; rng = Xoshiro(8))
@test a != c

# --- Walk vs probe agreement (both compile to the same underlying walk) ---
w = Walk(netr, [0, 1, 2, 3])
z1 = simulate(netr, w, M; rng = Xoshiro(99))
z2 = simulate(netr, probe(w), M; rng = Xoshiro(99))
@test z1 == z2
p0 = P0(netr, probe(w))
@test abs(zscore(z1, M, p0)) < 4.5

# --- Non-terminal endpoint rejected before simulation ---
@test_throws ArgumentError simulate(net, Walk(net, [1, 0]), 10)

# --- Pauli-frame backend (v0.4) ---
let pf = PauliFrameBackend(), (e, t) = star(4), θ = [0.05, 0.1, 0.2, 0.3]
    # θ = 0: every shot returns |0⟩ (reference outcome 0, no frame flips)
    for noise in (BitFlip(), Depolarizing())
        @test simulate(Network(e, t, 0.0; noise), [2, 2, 0, 0], 1000; backend = pf) == 1000
    end
    @test simulate(Network(e, t, 0.1), [2, 0, 0, 0], 0; backend = pf) == 0

    # closed form P0 = (1 + Q)/2 for each noise model and routing, including odd counts
    # and shielded hops (the H sandwich)
    for (noise, routing, n) in ((BitFlip(), EulerTrail(), [2, 0, 2, 0]), (BitFlip(), HadamardShield(), [0, 0, 3, 1]),
                                (Depolarizing(), EulerTrail(), [0, 4, 0, 0]), (Depolarizing(), EulerTrail(), [1, 1, 2, 0]))
        net = Network(e, t, θ; noise, routing)
        z = simulate(net, n, M; rng = Xoshiro(seed), backend = pf)
        @test abs(zscore(z, M, P0(net, n))) < 4.5
        # and the two backends agree with each other (two-sample z)
        zr = simulate(net, n, M; rng = Xoshiro(seed + 1))
        p = (z + zr) / 2M
        @test abs((z - zr) / M / sqrt(2p * (1 - p) / M)) < 4.5
    end

    # reproducible from `rng`, and the caller's global RNG stream is left untouched
    net = Network(e, t, θ; noise = Depolarizing(), routing = EulerTrail())
    @test simulate(net, [0, 2, 0, 0], 5000; rng = Xoshiro(7), backend = pf) ==
          simulate(net, [0, 2, 0, 0], 5000; rng = Xoshiro(7), backend = pf)
    Random.seed!(42); x1 = rand()
    Random.seed!(42); simulate(net, [0, 2, 0, 0], 5000; rng = Xoshiro(7), backend = pf); x2 = rand()
    @test x1 == x2

    # the backend keyword reaches the design-runner and protocol-matrix methods
    X = [0 2 0 0; 2 0 2 0]
    r1 = simulate(net, X, [100, 200]; rng = Xoshiro(3), backend = pf)
    @test r1.shots == [100, 200] && all(0 .<= r1.zeros .<= r1.shots)
    @test simulate(net, X, [0.5, 0.5], 300; rng = Xoshiro(3), backend = pf).shots == [150, 150]
end

# The generic sampler behind the backend handles circuits whose noiseless reference
# outcome is random -- the case multi-qubit probes will need. Bell pair, measure both:
# outcomes must agree shot by shot and be 50/50 (outcome = random reference ⊻ frame flip).
let circ = [QC.sHadamard(1), QC.sCNOT(1, 2), QC.sMZ(1, 1), QC.sMZ(2, 2)]
    out = simQNT._pf_sample(circ, 2, 2, M, Xoshiro(11))
    @test all(out[:, 1] .== out[:, 2])
    @test abs(zscore(M - count(out[:, 1]), M, 0.5)) < 4.5
end
