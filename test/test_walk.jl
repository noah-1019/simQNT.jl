edges, terminals = star(3)
net = Network(edges, terminals, 0.1)

w = Walk(net, [1, 0, 2])
@test length(w) == 2
@test probe(w) == [1, 1, 0]
@test w.hops[1].channel == 1

w2 = Walk(net, [1, 0, 1])
@test probe(w2) == [2, 0, 0]

@test_throws ArgumentError Walk(net, [1])
@test_throws ArgumentError Walk(net, [0, 1])
@test_throws ArgumentError Walk(net, [1, 2])
@test_throws ArgumentError Walk(net, [1, 0, 7])
@test_throws ArgumentError Walk(net, [1, 0])

p = probe(w)
@test length(p) == simQNT.nchannels(net)
@test sum(p) == length(w)

io = IOBuffer()
show(io, w)
@test occursin("→", String(take!(io)))

# --- shielded hops ---
edges4, terminals4 = path(4)
net4 = Network(edges4, terminals4, 0.1)   # default: HadamardShield (BitFlip)

ws = Walk(net4, [0, 1, 2, 3]; shielded = [true, false, true])
@test probe(ws) == [0, 1, 0]
@test transit(ws) == [1, 0, 1]
@test simQNT.nshielded(ws) == 2

io2 = IOBuffer()
show(io2, ws)
@test occursin("⇢", String(take!(io2)))

@test_throws ArgumentError Walk(net4, [0, 1, 2, 3]; shielded = [true, false])   # wrong length

net4euler = Network(edges4, terminals4, 0.1; noise = Depolarizing(), routing = EulerTrail())
@test_throws ArgumentError Walk(net4euler, [0, 1, 2, 3]; shielded = [true, false, false])
