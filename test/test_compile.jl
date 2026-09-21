# --- star(3) (terminals 1,2,3; center 0) ---
edges, terminals = star(3)
net = Network(edges, terminals, 0.1; routing = EulerTrail())
netshield = Network(edges, terminals, 0.1)   # default: HadamardShield

@test compile(net, [2, 0, 0]).nodes == [1, 0, 1]
@test compile(net, [1, 1, 0]).nodes == [1, 0, 2]

w = compile(net, [2, 2, 0])
@test w.nodes[1] == 1 && w.nodes[end] == 1
@test probe(w) == [2, 2, 0]

@test_throws InfeasibleProbeError compile(net, [1, 0, 0])
@test_throws InfeasibleProbeError compile(net, [0, 0, 0])
@test_throws InfeasibleProbeError compile(net, [1, 1, 1])

# HadamardShield (the default routing for bit-flip networks) makes the two
# probes above feasible — the shield only ever grows the feasible set.
for n in ([1, 0, 0], [1, 1, 1])
    @test feasible(netshield, n)
    @test probe(compile(netshield, n)) == n
end
@test !feasible(netshield, [0, 0, 0])
@test_throws InfeasibleProbeError compile(netshield, [0, 0, 0])

# --- path(4) (terminals 0,3) ---
edges4, terminals4 = path(4)
net4 = Network(edges4, terminals4, 0.1; routing = EulerTrail())
net4shield = Network(edges4, terminals4, 0.1)

@test compile(net4, [1, 1, 1]).nodes == [0, 1, 2, 3]
w4 = compile(net4, [2, 2, 2])
@test w4.nodes[1] == 0 && w4.nodes[end] == 0
@test_throws InfeasibleProbeError compile(net4, [1, 1, 0])
@test_throws InfeasibleProbeError compile(net4, [0, 2, 0])

for n in ([1, 1, 0], [0, 2, 0])
    @test feasible(net4shield, n)
    @test probe(compile(net4shield, n)) == n
end

# --- dumbbell(2,2) ---
edgesd, terminalsd = dumbbell(2, 2)
netd = Network(edgesd, terminalsd, 0.1; routing = EulerTrail())

wd1 = compile(netd, [2, 0, 0, 0, 2])
@test wd1.nodes[1] == 1 && wd1.nodes[end] == 1
@test probe(wd1) == [2, 0, 0, 0, 2]

wd2 = compile(netd, [1, 0, 1, 0, 1])
@test wd2.nodes == [1, 0, 5, 3]

# --- disconnected support: full_tree(2,2) ---
edgest, terminalst = full_tree(2, 2)
nett = Network(edgest, terminalst, 0.1; routing = EulerTrail())
nettshield = Network(edgest, terminalst, 0.1)
@test_throws InfeasibleProbeError compile(nett, [2, 0, 0, 0, 0, 2])

# HadamardShield does not require the support itself to be connected — only
# that every support channel is reachable from some terminal.
@test feasible(nettshield, [2, 0, 0, 0, 0, 2])
@test probe(compile(nettshield, [2, 0, 0, 0, 0, 2])) == [2, 0, 0, 0, 0, 2]

# --- generic round-trip / determinism properties (EulerTrail) ---
function random_terminal_walk(rng, net, minlen, maxlen)
    while true
        len = rand(rng, minlen:maxlen)
        start_label = net.terminals[rand(rng, 1:length(net.terminals))]
        v = net.label2vertex[start_label]
        nodes = [v]
        ok = true
        for _ in 1:len
            nbrs = neighbors(net.graph, v)
            isempty(nbrs) && (ok = false; break)
            v = nbrs[rand(rng, 1:length(nbrs))]
            push!(nodes, v)
        end
        ok || continue
        net.isterminal[v] || continue
        return [net.vertex2label[x] for x in nodes]
    end
end

rng = Xoshiro(2024)
function net_with_θ(builder, args...)
    e, t = builder(args...)
    return Network(e, t, 0.1; noise = BitFlip(), routing = EulerTrail())
end
testnets = [net_with_θ(star, 5), net_with_θ(path, 6),
            net_with_θ(dumbbell, 3, 2), net_with_θ(full_tree, 2, 3)]
for _ in 1:200
    net_ = testnets[rand(rng, 1:length(testnets))]
    nodes = random_terminal_walk(rng, net_, 1, 12)
    n = probe(Walk(net_, nodes))
    w_ = compile(net_, n)
    @test probe(w_) == n
    @test (Walk(net_, w_.nodes); true)
    w_again = compile(net_, n)
    @test w_.nodes == w_again.nodes
end

@test_throws ArgumentError compile(net, [1, 1])
@test_throws ArgumentError compile(net, [1, -1, 0])
