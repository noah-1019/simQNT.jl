# --- default routing / validation ---
edges, terminals = star(3)
@test Network(edges, terminals, 0.1).routing isa HadamardShield                    # BitFlip default
@test Network(edges, terminals, 0.1; noise = Depolarizing()).routing isa EulerTrail
@test_throws ArgumentError Network(edges, terminals, 0.1;
                                    noise = Depolarizing(), routing = HadamardShield())

# --- Walk with shielded hops ---
edges4, terminals4 = path(4)
net4 = Network(edges4, terminals4, 0.1)   # HadamardShield

w = Walk(net4, [0, 1, 2, 3]; shielded = [true, false, true])
@test probe(w) == [0, 1, 0]
@test transit(w) == [1, 0, 1]
@test simQNT.nshielded(w) == 2
io = IOBuffer()
show(io, w)
@test occursin("⇢", String(take!(io)))

@test_throws ArgumentError Walk(net4, [0, 1, 2, 3]; shielded = [true, false])

net4dep = Network(edges4, terminals4, 0.1; noise = Depolarizing(), routing = EulerTrail())
@test_throws ArgumentError Walk(net4dep, [0, 1, 2, 3]; shielded = [true, false, false])

# --- compile under the shield: literal expectations ---
net3 = Network(edges, terminals, 0.1)   # star(3), HadamardShield

w1 = compile(net3, [1, 0, 0])
@test w1.nodes == [1, 0, 1]
@test [h.shielded for h in w1.hops] == [false, true]
@test probe(w1) == [1, 0, 0]

w2 = compile(net3, [0, 0, 3])
@test w2.nodes == [3, 0, 3, 0, 1]
@test [h.shielded for h in w2.hops] == [false, false, false, true]

w3 = compile(net3, [1, 1, 1])
@test w3.nodes == [1, 0, 2, 0, 3]
@test [h.shielded for h in w3.hops] == [false, false, true, false]

w4a = compile(net4, [0, 1, 0])
@test w4a.nodes == [0, 1, 2, 3]
@test [h.shielded for h in w4a.hops] == [true, false, true]

w4b = compile(net4, [0, 2, 0])
@test w4b.nodes == [0, 1, 2, 1, 0]
@test [h.shielded for h in w4b.hops] == [true, false, false, true]

edgesd, terminalsd = dumbbell(2, 2)
netd = Network(edgesd, terminalsd, 0.1)   # HadamardShield
wd = compile(netd, [0, 0, 0, 0, 1])       # the bridge, once
@test wd.nodes == [1, 0, 5, 3]
@test [h.shielded for h in wd.hops] == [true, false, true]

# a disconnected network
dnet = Network([(0, 1), (2, 3)], [0], 0.1)
@test feasible(dnet, [0, 1]) == false
@test_throws InfeasibleProbeError compile(dnet, [0, 1])

# --- shield compile property (fixed + random topologies, both routings) ---
let rng = Xoshiro(4242)
    fixed = [Network(star(5)..., 0.1), Network(path(6)..., 0.1),
             Network(dumbbell(3, 2)..., 0.1), Network(full_tree(2, 3)..., 0.1)]
    randnets = Network[]
    for seed in 1:5
        e, t = random_graph(12, 3, 0.25; rng = Xoshiro(2000 + seed))
        push!(randnets, Network(e, t, 0.1))
    end
    nets = vcat(fixed, randnets)

    for _ in 1:200
        net_ = nets[rand(rng, 1:length(nets))]
        N = simQNT.nchannels(net_)
        n = rand(rng, 0:4, N)
        while all(iszero, n)
            n = rand(rng, 0:4, N)
        end

        @test feasible(net_, n)
        w_ = compile(net_, n)
        @test probe(w_) == n
        @test net_.isterminal[net_.label2vertex[w_.nodes[1]]]
        @test net_.isterminal[net_.label2vertex[w_.nodes[end]]]

        w_again = compile(net_, n)
        @test w_.nodes == w_again.nodes
        shvec = [h.shielded for h in w_.hops]
        @test shvec == [h.shielded for h in w_again.hops]
        @test (Walk(net_, w_.nodes; shielded = shvec); true)
    end
end

# --- statistics ---
let M = 200_000
    e, t = path(4)
    net_ = Network(e, t, [0.3, 0.1, 0.2])

    # all-shielded: |+>-basis transit is information-free regardless of θ.
    wall = Walk(net_, [0, 1, 2, 3]; shielded = trues(3))
    @test simulate(net_, wall, M; rng = Xoshiro(1)) == M

    w01 = compile(net_, [0, 1, 0])
    zeros1 = simulate(net_, w01, M; rng = Xoshiro(2))
    p01 = 0.5 * (1 + 0.8)
    z1 = (zeros1 / M - p01) / sqrt(p01 * (1 - p01) / M)
    @test abs(z1) < 4.5

    e3, t3 = star(3)
    net3θ = Network(e3, t3, 0.3)
    net3euler = Network(e3, t3, 0.3; routing = EulerTrail())
    w003 = compile(net3θ, [0, 0, 3])
    zeros2 = simulate(net3θ, w003, M; rng = Xoshiro(3))
    p02 = 0.5 * (1 + 0.4^3)
    z2 = (zeros2 / M - p02) / sqrt(p02 * (1 - p02) / M)
    @test abs(z2) < 4.5
    @test_throws InfeasibleProbeError compile(net3euler, [0, 0, 3])
end

# --- simulate(net, X, counts): exact per-row shot counts, shared rng in row order ---
let
    e, t = star(3)
    net_ = Network(e, t, [0.1, 0.1, 0.1])
    X = [8 0 0; 0 8 0; 0 0 8]
    counts = [10, 20, 30]

    res = simulate(net_, X, counts; rng = Xoshiro(5))
    @test res.shots == counts
    @test length(res.zeros) == 3

    rng2 = Xoshiro(5)
    manual = [simulate(net_, compile(net_, X[k, :]), counts[k]; rng = rng2) for k in 1:3]
    res2 = simulate(net_, X, counts; rng = Xoshiro(5))
    @test res2.zeros == manual
end
