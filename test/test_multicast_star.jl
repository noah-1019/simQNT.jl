# Phase 9a (A6): multicast protocols on a bit-flip star, from their outcome distributions (De Andrade et al.,
# arXiv:2307.05854, eqs. 14-22, Tables I, II, IV, V). Their theta_j is the NON-flip probability: theta_paper = 1 - theta_ours.
using LinearAlgebra, Statistics
include(joinpath(@__DIR__, "..", "experiments", "multicast_star.jl"))

_θ8 = collect(range(0.05, 0.3, length = 8))                        # PLAN_v0.5 R1: theta of the 8-channel star

@testset "every outcome table sums to 1" begin
    rng = Xoshiro(9)
    for N in (3, 4, 6, 9), _ in 1:10
        θ = 0.02 .+ 0.46 .* rand(rng, N)
        @test sum(table_ie(θ)) ≈ 1 atol = 1e-13
        @test sum(table_bf(θ)) ≈ 1 atol = 1e-13
        @test sum(table_m(θ)) ≈ 1 atol = 1e-13
        @test sum(table_z_ie(θ)) ≈ 1 atol = 1e-13
        @test sum(table_z_bf(θ)) ≈ 1 atol = 1e-13
        @test sum(table_x(θ)) ≈ 1 atol = 1e-13
        for root in 1:N
            @test sum(table_ri(θ, root)) ≈ 1 atol = 1e-13
        end
        @test length(table_ie(θ)) == 2^N && length(table_ri(θ, 1)) == 2^(N - 1) && length(table_m(θ)) == 2^(N - 1)
    end
end

# Tables I and II of the 4-node star (three channels, root theta_0), entry by entry, typed from the paper with
# t = theta_paper = 1 - theta_ours and tb = 1 - t. Label s = (s0, s1, s2), read left to right, index = binary value of the label.
@testset "N = 3 reproduces Tables I and II of De Andrade et al." begin
    θ = [0.12, 0.27, 0.41]
    t = 1 .- θ; tb = 1 .- t
    pm = [t[1] * t[2] * t[3] + tb[1] * tb[2] * tb[3], t[1] * t[2] * tb[3] + tb[1] * tb[2] * t[3],
          t[1] * tb[2] * t[3] + tb[1] * t[2] * tb[3], t[1] * tb[2] * tb[3] + tb[1] * t[2] * t[3]]      # Table I, p_M, labels 00 01 10 11
    pri = [t[2] * t[3], t[2] * tb[3], tb[2] * t[3], tb[2] * tb[3]]                                    # Table I, p_RI
    @test table_m(θ) ≈ pm atol = 1e-14
    @test table_ri(θ, 1) ≈ pri atol = 1e-14
    pie = [t[1] * t[2] * t[3], t[1] * t[2] * tb[3], t[1] * tb[2] * t[3], t[1] * tb[2] * tb[3],
           tb[1] * t[2] * t[3], tb[1] * t[2] * tb[3], tb[1] * tb[2] * t[3], tb[1] * tb[2] * tb[3]]       # Table II, p_IE, labels 000 ... 111
    pbf = vcat(t[1] .* pm, tb[1] .* pm)                                                                # Table II, p_BF: theta_0 (..) for s0 = 0, 1 - theta_0 (..) for s0 = 1
    @test table_ie(θ) ≈ pie atol = 1e-14
    @test table_bf(θ) ≈ pbf atol = 1e-14
    # Table IV (Z basis): p^Z_IE = theta_1 theta_2 / 2 ..., p^Z_BF = (p_M entries) / 2, each repeated for s0 = 0, 1
    @test table_z_ie(θ) ≈ vcat(pri ./ 2, pri ./ 2) atol = 1e-14
    @test table_z_bf(θ) ≈ vcat(pm ./ 2, pm ./ 2) atol = 1e-14
    # Table V (X basis): theta_0 / 4 when the label has even parity, (1 - theta_0) / 4 when odd
    px = [isodd(count_ones(k)) ? tb[1] / 4 : t[1] / 4 for k in 0:7]
    @test table_x(θ) ≈ px atol = 1e-14
end

@testset "Fisher information by enumeration: closed forms" begin
    θ = _θ8; N = 8
    F_ie = fisher_from_table(table_ie, θ)
    @test F_ie ≈ Diagonal(1 ./ (θ .* (1 .- θ))) atol = 1e-9                       # IE: independent samples of every channel
    for root in (1, 4, 8)
        F_ri = fisher_from_table(t -> table_ri(t, root), θ)
        want = Diagonal([j == root ? 0.0 : 1 / (θ[j] * (1 - θ[j])) for j in 1:N])
        @test Matrix(F_ri)[setdiff(1:N, root), setdiff(1:N, root)] ≈ want[setdiff(1:N, root), setdiff(1:N, root)] atol = 1e-9
    end
    # X basis: only the root channel is informed, F_00 = 1 / (theta_0 (1 - theta_0))
    F_x = fisher_from_table(table_x, θ)
    @test F_x[1, 1] ≈ 1 / (θ[1] * (1 - θ[1])) atol = 1e-9
    @test norm(F_x - Diagonal(diag(F_x))) < 1e-12 && all(abs.(diag(F_x)[2:end]) .< 1e-12)
end

# BF, M and the local protocols have no closed form: the Fisher information from the table must equal minus the Hessian of the
# expected log-likelihood, E_s[log p(s; theta)] at the true theta, taken with CENTRAL FINITE DIFFERENCES (independent of the
# complex-step derivative the implementation uses).
@testset "Fisher information by enumeration = - Hessian of the expected log-likelihood" begin
    θ0 = [0.08, 0.19, 0.31, 0.24]
    for (name, tab) in (("BF", table_bf), ("M", table_m), ("Z of BF", table_z_bf), ("IE", table_ie), ("X", table_x))
        p0 = tab(θ0)
        ll(θ) = sum(p0[k] * log(tab(θ)[k]) for k in eachindex(p0) if p0[k] > 0)
        N = length(θ0); h = 1e-4
        Hh = zeros(N, N)
        for i in 1:N, j in 1:N
            e(k) = (v = zeros(N); v[k] = h; v)
            Hh[i, j] = (ll(θ0 .+ e(i) .+ e(j)) - ll(θ0 .+ e(i) .- e(j)) - ll(θ0 .- e(i) .+ e(j)) + ll(θ0 .- e(i) .- e(j))) / (4h^2)
        end
        F = fisher_from_table(tab, θ0)
        @test F ≈ -Hh atol = 2e-5 * max(1.0, maximum(abs.(F)))        # FD error of the 4-point mixed second difference ~ h^2 f'''' ~ 1e-6 on O(10-100) entries
    end
end

@testset "per-state bounds at R1's theta (PLAN_v0.5 R3)" begin
    θ = _θ8; N = 8
    # The plan prints R3a-R3c to 10 decimals, so against the printed constants the tolerance is half a unit in the last
    # printed digit, 5e-11; the exact closed forms are checked to 1e-14 next to them.
    # R3a: IE with GHZ, tr F^-1 = sum theta (1 - theta) = 1.1014285714
    @test tr(inv(fisher_from_table(table_ie, θ))) ≈ sum(θ .* (1 .- θ)) atol = 1e-9
    @test tr_inv(protocol_fisher(:IE, θ)) ≈ sum(θ .* (1 .- θ)) atol = 1e-14
    @test tr_inv(protocol_fisher(:IE, θ)) ≈ 1.1014285714 atol = 5e-11
    # R3c: RI with uniform roots = N/(N-1) sum theta (1 - theta) = 1.2587755102
    @test tr_inv(protocol_fisher(:RI_uniform, θ)) ≈ N / (N - 1) * sum(θ .* (1 .- θ)) atol = 1e-14
    @test tr_inv(protocol_fisher(:RI_uniform, θ)) ≈ 1.2587755102 atol = 5e-11
    # R3b: RI with Wang et al.'s A-optimal root allocation (their Algorithm 4): 1.2072284917, allocation below
    φ = ri_allocation(θ)
    @test φ ≈ [0.449282, 0.292625, 0.174663, 0.080384, 0.003046, 0, 0, 0] atol = 1e-6
    @test sum(φ) ≈ 1 atol = 1e-12
    @test tr_inv(protocol_fisher(:RI_Aopt, θ)) ≈ 1.2072284917 atol = 5e-10
    # the allocation is a valid probability vector and beats the uniform one
    @test all(φ .>= 0) && tr_inv(protocol_fisher(:RI_Aopt, θ)) < tr_inv(protocol_fisher(:RI_uniform, θ))
end

@testset "resource counts (De Andrade et al., Fig. 2)" begin
    for N in (3, 8, 16)
        r = protocol_resources(:IE, N);       @test (r.qubits, r.uses, r.global_measurement) == (N, N, true)
        r = protocol_resources(:BF, N);       @test (r.qubits, r.uses, r.global_measurement) == (N, N + 1, true)
        r = protocol_resources(:RI_Aopt, N);  @test (r.qubits, r.uses, r.global_measurement) == (N - 1, N, false)
        r = protocol_resources(:IE_ZX, N);    @test (r.qubits, r.uses, r.global_measurement) == (N, N, false)
        r = protocol_resources(:RI_M, N);     @test (r.qubits, r.uses, r.global_measurement) == (N - 1, N, false)
        @test protocol_resources(:IE, N).center_ancillas && !protocol_resources(:unicast, N).center_ancillas
    end
end
