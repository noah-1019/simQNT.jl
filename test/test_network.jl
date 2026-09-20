edges, terminals = star(3)

net = Network(edges, terminals, [0.1, 0.2, 0.3]; noise = BitFlip())
@test simQNT.nchannels(net) == 3
@test simQNT.nnodes(net) == 4
@test simQNT.terminals(net) == [1, 2, 3]
for l in keys(net.label2vertex)
    @test net.vertex2label[net.label2vertex[l]] == l
end

net2 = Network(edges, terminals, 0.1; noise = BitFlip())
@test net2.θ == [0.1, 0.1, 0.1]

# edge_index maps both orientations (via internal min/max) to the same channel.
for (i, (u, v)) in enumerate(net.edges)
    iu, iv = net.label2vertex[u], net.label2vertex[v]
    @test net.edge_index[(min(iu, iv), max(iu, iv))] == i
end

@test_throws ArgumentError Network(Tuple{Int,Int}[], terminals, 0.1)
@test_throws ArgumentError Network([(1, 1)], [1], 0.1)
@test_throws ArgumentError Network([(0, 1), (1, 0)], [0, 1], 0.1)
@test_throws ArgumentError Network(edges, [99], 0.1)
@test_throws ArgumentError Network(edges, terminals, [0.1, 0.2])
@test_throws ArgumentError Network(edges, terminals, -0.1)
@test_throws ArgumentError Network(edges, terminals, simQNT.θmax(BitFlip()) + 0.1)
@test_throws ArgumentError Network(edges, terminals, simQNT.θmax(Depolarizing()) + 0.1; noise = Depolarizing())
@test_throws ArgumentError Network(edges, Int[], 0.1)

io = IOBuffer()
show(io, net)
s = String(take!(io))
@test occursin("nodes", s)
@test occursin("channels", s)
