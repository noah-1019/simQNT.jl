# Corollary 2 and the Euler-vs-shield gap (Phase 2, Exp 6).
using LinearAlgebra, Statistics

# --- Corollary 2: routing only ever hurts ---------------------------------------------------------------
# The Euler-routed optimum (column generation over feasible walks) is a constrained version of the unconstrained
# optimum (closed form, any n allowed), so its A value must be >= the closed form evaluated with the SAME q.
# 300 random connected graphs (3-7 nodes, 2-7 channels, 1-3 terminals), theta ~ U(0.05, 0.3), both noise models.
# The expected value comes from `closed_form_design`, which never sees the routing. Tolerance 1e-8 relative:
# the multiplicative inner solver stops at a relative equivalence-theorem gap of 1e-9.
@testset "Corollary 2: Euler A value >= unconstrained closed form" begin
    rng = Xoshiro(2026)
    n_cases, viol, gaps = 0, 0, Float64[]
    while n_cases < 300
        V = rand(rng, 3:7)
        ne = rand(rng, (V - 1):min(V * (V - 1) ÷ 2, 7))
        m = rand(rng, 1:min(3, V))
        edges, terminals = random_graph(V, m; ne, rng)
        θ = 0.05 .+ 0.25 .* rand(rng, ne)
        for noise in (BitFlip(), Depolarizing())
            net = Network(edges, terminals, θ; noise, routing = EulerTrail())
            q = shrink.(Ref(noise), θ)
            d, _, converged = column_generation(net, q, out_and_back_seed(net), :A)
            lower = closed_form_design(q; criterion = :A).value
            @test converged
            d.value >= lower * (1 - 1e-8) || (viol += 1)
            push!(gaps, d.value / lower)
        end
        n_cases += 1
    end
    @test viol == 0
    @test minimum(gaps) >= 1 - 1e-8
    @test maximum(gaps) > 1.05            # the corollary is not vacuous: routing really costs something somewhere
end

# --- the gap reproduces check_theory_claims.jl section 6 --------------------------------------------------
# Bit flip, same graph and theta, shield vs Euler, A-optimal; the ratio of the means over r = 1..3 on that script's
# own seeds Xoshiro(100r + N). Expected values are the script's saved output (QNT_paper/verification/outputs/
# theory_claims.txt), printed to 2 decimals, so rtol = 6e-3 (half a unit in the last printed digit of 1.09).
@testset "Euler / shield ratio on check_theory_claims section 6" begin
    topo(f, N) = f == :star ? star(N) : f == :dumbbell ? dumbbell((N - 1) ÷ 2, (N - 1) ÷ 2) :
                 f == :tree ? complete_tree(N) : path(N + 1)
    expected = ((:star, 16, 1.09), (:dumbbell, 17, 1.21), (:tree, 16, 2.17), (:path, 7, 63.24), (:path, 11, 1208.47))
    for (f, N, want) in expected
        shield, euler = Float64[], Float64[]
        for r in 1:3
            rng = Xoshiro(100r + N)
            edges, terms = topo(f, N)
            θ = 0.05 .+ 0.25 .* rand(rng, N)
            push!(shield, optimal_design(Network(edges, terms, θ); criterion = :A).value)
            push!(euler, optimal_design(Network(edges, terms, θ; routing = EulerTrail()); criterion = :A).value)
        end
        @test all(euler .>= shield .* (1 - 1e-8))
        @test isapprox(mean(euler) / mean(shield), want; rtol = 6e-3)
    end
end
