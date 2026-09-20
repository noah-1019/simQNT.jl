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
