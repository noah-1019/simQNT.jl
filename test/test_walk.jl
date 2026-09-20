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
