using LinearAlgebra

# --- efficient_apportionment ---
@test simQNT.efficient_apportionment([0.6, 0.3, 0.1], 10) == [6, 3, 1]
@test_throws ArgumentError simQNT.efficient_apportionment([0.5, 0.5], 1)
let rng = Xoshiro(3)
    for _ in 1:50
        s = rand(rng, 2:6)
        p = rand(rng, s) .+ 0.01
        p ./= sum(p)
        M = rand(rng, s:(s+50))
        n = simQNT.efficient_apportionment(p, M)
        @test sum(n) == M
        @test all(>=(1), n)
    end
end

# --- prune never drops below identifiability ---
let q = [0.9, 0.9, 0.9], X = [8 0 0; 0 8 0; 0 0 3]
    # a 1e-5 weight on the only row spanning direction 3 (below prune's default tol = 1e-4)
    d = Design([0.5, 0.49999, 0.00001], X, q, :A, 0.0, :test, collect(1:3))
    pruned = prune(d)
    @test 3 in pruned.support
    @test rank(directions(pruned.X[pruned.support, :], q); atol = 1e-9) == 3
    @test sum(pruned.p) ≈ 1.0
end

# --- reduce_support: bounded support, unchanged info matrix ---
let q = [0.9, 0.85], X = simQNT.box_routes([3, 3])
    K = size(X, 1)
    p = fill(1 / K, K)
    d = Design(p, X, q, :A, 0.0, :test, collect(1:K))
    red = reduce_support(d)
    N = length(q)
    @test length(red.support) <= N * (N + 1) ÷ 2 + 1
    @test Matrix(info_matrix(p, X, q)) ≈ Matrix(info_matrix(red)) atol = 1e-9
end

# --- protocol_matrix / efficiency smoke test ---
let θ = [0.05, 0.175, 0.3], q = shrink.(Ref(BitFlip()), θ)
    d = closed_form_design(q)
    X, counts = protocol_matrix(d, 1000)
    @test sum(counts) == 1000
    @test all(>=(1), counts)
    eff = efficiency(d, X, counts)
    @test 0.99 < eff <= 1.0 + 1e-6
end
