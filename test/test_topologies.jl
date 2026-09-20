@test star(3) == ([(0, 1), (0, 2), (0, 3)], [1, 2, 3])
@test path(4) == ([(0, 1), (1, 2), (2, 3)], [0, 3])
@test dumbbell(2, 2) == ([(0, 1), (0, 2), (5, 3), (5, 4), (0, 5)], [1, 2, 3, 4])
@test full_tree(2, 2) == ([(0, 1), (0, 2), (1, 3), (1, 4), (2, 5), (2, 6)], [0, 3, 4, 5, 6])

for builder in (() -> star(3), () -> path(4), () -> dumbbell(2, 2), () -> full_tree(2, 2))
    e, t = builder()
    topo_net = Network(e, t, 0.1)
    @test simQNT.nchannels(topo_net) == length(e)
end
