@test star(3) == ([(0, 1), (0, 2), (0, 3)], [1, 2, 3])
@test path(4) == ([(0, 1), (1, 2), (2, 3)], [0, 3])
@test dumbbell(2, 2) == ([(0, 1), (0, 2), (5, 3), (5, 4), (0, 5)], [1, 2, 3, 4])
@test full_tree(2, 2) == ([(0, 1), (0, 2), (1, 3), (1, 4), (2, 5), (2, 6)], [0, 3, 4, 5, 6])

for builder in (() -> star(3), () -> path(4), () -> dumbbell(2, 2), () -> full_tree(2, 2))
    e, t = builder()
    topo_net = Network(e, t, 0.1)
    @test simQNT.nchannels(topo_net) == length(e)
end

# --- random_graph ---
e1, t1 = random_graph(10, 3, 0.3; rng = Xoshiro(1))
e2, t2 = random_graph(10, 3, 0.3; rng = Xoshiro(1))
@test e1 == e2 && t1 == t2                                    # deterministic

seen_labels = Set{Int}()
for (u, v) in e1
    @test 0 <= u <= 9 && 0 <= v <= 9
    @test u < v
    push!(seen_labels, u); push!(seen_labels, v)
end
@test seen_labels == Set(0:9)                                  # every label appears in some edge
@test length(unique(e1)) == length(e1)                          # no duplicates
@test issorted(e1)                                              # lexicographic order

@test length(t1) == 3
@test issorted(t1)
@test length(unique(t1)) == 3

for noise in (BitFlip(), Depolarizing())
    rgnet = Network(e1, t1, 0.1; noise = noise)
    @test is_connected(rgnet.graph)
end
@test identifiability(Network(e1, t1, 0.1; routing = EulerTrail())).identifiable

for seed in 1:50
    e, t = random_graph(8, 2, 0.35; rng = Xoshiro(1000 + seed))
    g = SimpleGraph(8)
    for (u, v) in e
        add_edge!(g, u + 1, v + 1)
    end
    @test is_connected(g)
    @test ne(g) >= 7
end

@test_throws ArgumentError random_graph(1, 1, 0.5)
@test_throws ArgumentError random_graph(5, 0, 0.5)
@test_throws ArgumentError random_graph(5, 6, 0.5)
@test_throws ArgumentError random_graph(5, 2, 0.0)
@test_throws ArgumentError random_graph(5, 2, 1.5)
@test_throws ArgumentError random_graph(20, 3, 0.01; max_tries = 5)

eK4, tK4 = random_graph(4, 4, 1.0)
@test eK4 == [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
@test tK4 == [0, 1, 2, 3]

# --- random_graph(n, m; ne) ---
e3, t3 = random_graph(10, 3; ne = 15, rng = Xoshiro(1))
e4, t4 = random_graph(10, 3; ne = 15, rng = Xoshiro(1))
@test e3 == e4 && t3 == t4                                     # deterministic
@test length(e3) == 15
gne = SimpleGraph(10)
for (u, v) in e3
    add_edge!(gne, u + 1, v + 1)
end
@test is_connected(gne)
@test ne(gne) == 15

@test_throws ArgumentError random_graph(5, 2; ne = 3)           # ne < n-1
@test_throws ArgumentError random_graph(5, 2; ne = 11)          # ne > n(n-1)/2
@test_throws ArgumentError random_graph(20, 3; ne = 19, max_tries = 5)   # spanning-tree edge count: vanishingly unlikely to be a tree

eKfull, tKfull = random_graph(4, 4; ne = 6)                      # complete graph, only one option
@test eKfull == [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
@test tKfull == [0, 1, 2, 3]

# --- complete_tree ---
@test complete_tree(6) == full_tree(2, 2)
@test complete_tree(12; branching = 3) == full_tree(2, 3)
@test complete_tree(7) == ([(0, 1), (0, 2), (1, 3), (1, 4), (2, 5), (2, 6), (3, 7)], [0, 4, 5, 6, 7])

for N in 1:40
    e, t = complete_tree(N)
    @test length(e) == N
    g = SimpleGraph(N + 1)
    for (u, v) in e
        add_edge!(g, u + 1, v + 1)
    end
    @test is_connected(g)
    ct_net = Network(e, t, 0.1)
    @test simQNT.nchannels(ct_net) == N
end

@test_throws ArgumentError complete_tree(0)
@test_throws ArgumentError complete_tree(5; branching = 0)
