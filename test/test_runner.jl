@test simQNT.apportion([0.5, 0.5], 7) == [4, 3]
@test sum(simQNT.apportion([0.5, 0.5], 7)) == 7

@test simQNT.apportion([0.2, 0.3, 0.5], 10) == [2, 3, 5]
@test sum(simQNT.apportion([1/3, 1/3, 1/3], 100)) == 100

@test simQNT.apportion([0.0, 1.0], 10) == [0, 10]
@test_throws ArgumentError simQNT.apportion([-0.1, 1.1], 10)
@test_throws ArgumentError simQNT.apportion([0.0, 0.0], 10)

edges, terminals = star(3)
net = Network(edges, terminals, [0.05, 0.05, 0.05]; noise = BitFlip(), routing = EulerTrail())
X = [8 0 0; 0 8 0; 0 0 8]
p = fill(1/3, 3)

res = simulate(net, X, p, 30_000; rng = Xoshiro(1))
@test sum(res.shots) == 30_000
@test all(res.zeros .<= res.shots)
@test length(res.shots) == 3
@test length(res.zeros) == 3

# channel 2 alone has no valid Eulerian trail starting/ending at a terminal
@test_throws InfeasibleProbeError simulate(net, [0 1 0], p[1:1], 100)

# HadamardShield (default routing for bit-flip networks) makes it feasible.
netshield = Network(edges, terminals, [0.05, 0.05, 0.05])
@test feasible(netshield, [0, 1, 0])
res_shield = simulate(netshield, [0 1 0], p[1:1], 100)
@test sum(res_shield.shots) == 100

@test_throws ArgumentError simulate(net, [8 0; 0 8], p[1:2], 100)          # wrong size(X,2)
@test_throws ArgumentError simulate(net, X, [0.5, 0.5], 100)               # wrong length(p)

# Statistical: each row's zeros/shots close to the oracle P0.
M = 300_000
res2 = simulate(net, X, p, M; rng = Xoshiro(5))
p0 = 0.5 * (1 + 0.9^8)
for k in 1:3
    z = (res2.zeros[k] / res2.shots[k] - p0) / sqrt(p0 * (1 - p0) / res2.shots[k])
    @test abs(z) < 4.5
end
