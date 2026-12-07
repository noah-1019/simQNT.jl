# Exp 5 (Phase 3): the naive designs the optimal design is compared with. The constructors live in
# test/helpers/naive_designs.jl, a copy of experiments/naive_designs.jl in simQNT-experiments (they need only simQNT).
using LinearAlgebra, Statistics
include(joinpath(@__DIR__, "helpers", "naive_designs.jl"))

_grid_nets(routing_of) = vcat(
    [(:star, N, star(N)) for N in (2, 4, 8, 16, 32, 64)],
    [(:dumbbell, N, dumbbell((N - 1) ÷ 2, (N - 1) ÷ 2)) for N in (3, 5, 9, 17, 33, 65)],
    [(:tree, N, complete_tree(N)) for N in (2, 4, 6, 8, 12, 16, 24, 32, 48, 64)],
    [(:path, N, path(N + 1)) for N in (2, 3, 5, 7, 11, 15, 23, 31)])

# --- every naive design is feasible, has rank N and is a probability vector --------------------------------
# Every non-random family and every N of the standard grid (the random families are checked on 30 random graphs
# below, and on every real cell inside run_exp5 itself, which throws if a design is infeasible or rank deficient).
# Bit flip under the shield, bit flip under Euler routing, and depolarizing (Euler).
@testset "naive designs: feasible, rank N, normalized" begin
    for (noise, routing) in ((BitFlip(), HadamardShield()), (BitFlip(), EulerTrail()), (Depolarizing(), EulerTrail()))
        for (fam, N, (edges, terminals)) in _grid_nets(nothing)
            θ = 0.05 .+ 0.25 .* rand(Xoshiro(hash((fam, N))), N)
            net = Network(edges, terminals, θ; noise, routing)
            q = shrink.(Ref(noise), θ)
            # opt_support_uniform needs a solved optimum: closed form under the shield, column generation (N <= 16) else
            opt = routing isa HadamardShield ? closed_form_design(q) :
                  N <= 16 ? first(column_generation(net, q, out_and_back_seed(net), :A)) : nothing
            ds = naive_designs(net, opt)
            labels = first.(ds)
            @test "seed_uniform" in labels && "single_pass" in labels
            @test ("fixed_n2" in labels) == (routing isa HadamardShield)
            @test ("opt_support_uniform" in labels) == (opt !== nothing)
            for (label, d) in ds
                sup = d.support
                @test sum(d.p) ≈ 1.0
                @test all(feasible(net, d.X[k, :]) for k in sup)
                @test rank(Float64.(d.X[sup, :])) == N
            end
        end
    end
    rng = Xoshiro(7)
    for _ in 1:30
        V = rand(rng, 4:9); ne = rand(rng, (V - 1):min(V * (V - 1) ÷ 2, 10))
        edges, terminals = random_graph(V, rand(rng, 1:3); ne, rng)
        for routing in (HadamardShield(), EulerTrail())
            net = Network(edges, terminals, 0.05 .+ 0.25 .* rand(rng, ne); routing)
            for (label, d) in naive_designs(net, nothing)
                @test all(feasible(net, d.X[k, :]) for k in d.support)
                @test rank(Float64.(d.X[d.support, :])) == ne
            end
        end
    end
end

# --- single_pass under the shield on a common theta: the ratio is H(u*) / H(2 l) -----------------------------
# Common theta on every channel, shield: the optimal design is uniform over single-channel probes n* e_i and the
# single_pass design is uniform over e_i, so  A(single_pass) / A(optimal) = s(n*) / s(1), where the per-probe
# information is s(n) = H(2 n l) / (l q)^2, H(u) = u^2 / (e^u - 1), l = -log q (QNT_paper derivation; the
# l q factor cancels). The integer optima n* are R6 of PLAN_v0.5 (bit flip): theta 0.05 -> 8, 0.01 -> 39,
# 0.001 -> 398. For small theta this is about H(u*)/(4 theta) = 0.162 / theta, u* = 1.5936, H(u*) = 0.6476.
@testset "single_pass / optimal = H(2 n* l) / H(2 l) on a common theta" begin
    H(u) = u^2 / expm1(u)
    for (θ, nstar) in ((0.05, 8), (0.01, 39), (0.001, 398))
        N = 4
        edges, terminals = star(N)
        net = Network(edges, terminals, fill(θ, N))
        q = shrink.(Ref(BitFlip()), fill(θ, N))
        opt = closed_form_design(q)
        @test all(diag(opt.X) .== nstar)
        d = Dict(naive_designs(net, opt))
        ℓ = -log(1 - 2θ)
        expected = H(2 * nstar * ℓ) / H(2ℓ)
        measured = simQNT.criterion_value(:A, info_matrix(d["single_pass"])) / simQNT.criterion_value(:A, info_matrix(opt))
        @test measured ≈ expected rtol = 1e-9
        θ <= 0.01 && @test measured ≈ 0.162 / θ rtol = 0.06      # the small-theta asymptote; the 6% is the
                                                                  # integer-n* wobble of H(u*) (u* = 2 n* l, not 1.5936)
        # fixed_n2: s(2)
        @test simQNT.criterion_value(:A, info_matrix(d["fixed_n2"])) / simQNT.criterion_value(:A, info_matrix(opt)) ≈ H(2 * nstar * ℓ) / H(4ℓ) rtol = 1e-9
    end
end

# --- no naive design beats the optimum ----------------------------------------------------------------------
# The A value of any design on a feasible candidate set is >= the A-optimal value over that set; for the shield
# the optimum is the closed form, so the check needs no solver. 300 random shielded networks, random theta,
# bit flip. Tolerance 1e-9 relative (closed form is exact; rounding enters only in the M-shot protocol).
@testset "naive designs never beat the optimum (property)" begin
    rng = Xoshiro(55)
    for _ in 1:300
        V = rand(rng, 3:8); ne = rand(rng, (V - 1):min(V * (V - 1) ÷ 2, 9))
        edges, terminals = random_graph(V, rand(rng, 1:3); ne, rng)
        θ = 0.02 .+ 0.4 .* rand(rng, ne)
        net = Network(edges, terminals, θ)
        q = shrink.(Ref(BitFlip()), θ)
        opt = closed_form_design(q)
        for (label, d) in naive_designs(net, opt)
            @test simQNT.criterion_value(:A, info_matrix(d)) >= opt.value * (1 - 1e-9)
        end
    end
end
