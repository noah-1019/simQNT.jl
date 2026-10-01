using LinearAlgebra

# --- shrink / unshrink / fisher_scale ---
for noise in (BitFlip(), Depolarizing())
    for θi in (0.0, 0.05, 0.1, 0.3)
        θi > simQNT.θmax(noise) && continue
        q = shrink(noise, θi)
        @test unshrink(noise, q) ≈ θi atol = 1e-12
    end
end
@test simQNT.fisher_scale(BitFlip()) == 1.0
@test simQNT.fisher_scale(Depolarizing()) ≈ 4 / 9

# --- bloch_length / weights ---
@test bloch_length([8 0 0], [0.9, 0.9, 0.9])[1] ≈ 0.9^8
@test bloch_length([8, 0, 0], [0.9, 0.9, 0.9]) ≈ 0.9^8      # Vector convenience overload
@test_throws ArgumentError simQNT.weights([0 0 0], [0.9, 0.9, 0.9])

# --- n_star / best_length ---
@test n_star([0.9])[1] ≈ 0.7968121 / (-log(0.9)) atol = 1e-6
@test simQNT.best_length(0.9) == 8
@test simQNT.best_length(0.9; cap = 5) == 5

# --- magic numbers: Q = q^best_length(q) sits near the universal optimum ---
for θi in (0.01, 0.05, 0.1, 0.2, 0.3)
    q = shrink(BitFlip(), θi)
    n = simQNT.best_length(q)
    Q = q^n
    @test 0.35 <= Q <= 0.52
    θi == 0.2 && (@test n == 2; @test Q ≈ 0.36 atol = 1e-9)
end
@test exp(-simQNT.U_STAR / 2) ≈ 0.4508 atol = 1e-4

# --- qfim / qcrb: the §5.2 star(3) protocol ---
edges, terminals = star(3)
θ = [0.05, 0.175, 0.3]
q = shrink.(Ref(BitFlip()), θ)
X = [0 0 2; 0 2 0; 8 0 0]
counts = simQNT.efficient_apportionment([0.569406, 0.321738, 0.108856], 1000)
@test qfim(X, counts, q) ≈ info_matrix(Float64.(counts), X, q)
@test qcrb(X, counts, q) ≈ 0.001173961349 rtol = 1e-6

# --- v0.4 numerics: log-shrinkage weights (expm1 form) vs BigFloat ---
let q = [0.999999, 0.9, 0.5, 0.1]
    # reference w = 4Q²/(1-Q²) in BigFloat
    for n in ([1, 0, 0, 0], [0, 3, 0, 0], [0, 0, 40, 0], [0, 0, 0, 100], [1, 1, 1, 1])
        Qb = prod(big.(q) .^ n)
        wb = 4Qb^2 / (1 - Qb^2)
        @test simQNT.weights(permutedims(n), q)[1] ≈ Float64(wb) rtol = 1e-12
    end
end
