using LinearAlgebra

# --- box_routes / suggest_caps ---
@test simQNT.box_routes([1, 1]) == [0 1; 1 0; 1 1]
@test simQNT.box_routes([2, 2]) == [0 1; 0 2; 1 0; 1 1; 1 2; 2 0; 2 1; 2 2]
Xtm = simQNT.box_routes([2, 2]; total_max = 2)
@test size(Xtm, 1) == 5                       # (0,1)(0,2)(1,0)(1,1)(2,0)
@test all(sum(Xtm[k, :]) <= 2 for k in 1:size(Xtm, 1))
@test simQNT.suggest_caps([0.9, 0.9]) == max.(1, ceil.(Int, 2.5 .* n_star([0.9, 0.9])))

# --- out_and_back_seed ---
edges3, terminals3 = star(3)
net3 = Network(edges3, terminals3, 0.1; routing = EulerTrail())
@test out_and_back_seed(net3) == 2 * Matrix(LinearAlgebra.I, 3, 3)

edges4, terminals4 = path(4)
net4 = Network(edges4, terminals4, 0.1; routing = EulerTrail())
@test out_and_back_seed(net4) == [2 0 0; 2 2 0; 0 0 2]

edgesd, terminalsd = dumbbell(2, 2)
netd = Network(edgesd, terminalsd, 0.1; routing = EulerTrail())
@test out_and_back_seed(netd)[5, :] == [2, 0, 0, 0, 2]   # the bridge

# a channel in a terminal-free component is dropped, and identifiability
# reports it as unreachable with rank < N.
dnet = Network([(0, 1), (2, 3)], [0], 0.1; routing = EulerTrail())
@test out_and_back_seed(dnet) == [2 0]
id = identifiability(dnet)
@test id.rank < 2
@test id.identifiable == false
@test id.unreachable == [2]

# --- ray_prune ---
X44 = simQNT.box_routes([4, 4])
q2 = [0.9, 0.9]
keep = simQNT.ray_prune(X44, q2)
kept_rows = X44[keep, :]
for r in ([1, 1], [2, 2], [3, 3], [4, 4])
    matches = count(k -> kept_rows[k, :] == r, 1:size(kept_rows, 1))
    @test matches == (r == [4, 4] ? 1 : 0)   # exactly one survivor on that ray
end
@test count(k -> kept_rows[k, :] in ([1, 1], [2, 2], [3, 3], [4, 4]), 1:size(kept_rows, 1)) == 1

# --- price_local ---
q3 = fill(0.9, 3)
X0 = out_and_back_seed(net3)               # 2I
p0 = fill(1 / 3, 3)
M0 = info_matrix(p0, X0, q3)
starts = [X0[k, :] for k in 1:3]
n_euler, ψ_euler = simQNT.price_local(net3, q3, M0, starts)
@test n_euler !== nothing
@test feasible(net3, n_euler)
best_start_ψ = maximum(simQNT.sensitivity(p0, X0, q3, :A; X_scan = X0))
@test ψ_euler >= best_start_ψ - 1e-9

net3shield_edges, net3shield_terminals = star(3)
θ4 = 0.3
q4 = fill(shrink(BitFlip(), θ4), 3)
net3euler = Network(net3shield_edges, net3shield_terminals, θ4; routing = EulerTrail())
net3shield = Network(net3shield_edges, net3shield_terminals, θ4)
Xs = out_and_back_seed(net3euler)
ps = fill(1 / 3, 3)
Ms = info_matrix(ps, Xs, q4)
n_shield, ψ_shield = simQNT.price_local(net3shield, q4, Ms, [[2, 0, 0]])
@test n_shield == [1, 0, 0]

# --- out_and_back_routes: every channel entered from each of its nearest terminals ---
let (e, t) = path(4)                                # 3 edges, terminals at both ends
    net = Network(e, t, 0.1; noise = Depolarizing())
    R = [out_and_back_routes(net)[k, :] for k in 1:size(out_and_back_routes(net), 1)]
    @test [2, 2, 0] in R && [0, 2, 2] in R           # the middle edge from the left AND the right
    @test [2, 0, 0] in R && [0, 0, 2] in R
    @test [2, 2, 2] in R                            # an end edge from the far terminal
    @test all(n -> feasible(net, n), R)
end
