# Phase T (b): a finite radius for the certificate. The scripts live in the paper's verification folder
# (QNT_paper/verification/certificate_radius.jl); the test loads its functions and skips if that folder is not next to the repo.
using LinearAlgebra, Statistics

const _CR = joinpath(@__DIR__, "..", "..", "QNT_paper", "verification", "certificate_radius.jl")

if !isfile(_CR)
    @info "QNT_paper/verification/certificate_radius.jl not found; skipping the certificate radius tests"
else
    include(_CR)

    # The derivation (QNT_paper, Phase T (b)):  psi_A(n) = w(n) n' D^-1 M^-2 D^-1 n <= w(n) ||n||_2^2 lmax(D^-1 M^-2 D^-1),
    # w(n) = 4 / (e^u - 1) with u = 2 <n, l>, ||n||_2 <= sum(n) <= u / (2 l_min); hence
    #     psi_A(n) <= H(u) lmax(D^-1 M^-2 D^-1) / l_min^2,   H(u) = u^2 / (e^u - 1),
    # and the same with M^-1 for D. H decreases for u > u* = 1.5936, so beyond U0 (the root of H(u) lmax / l_min^2 = bound) no
    # probe can exceed the Kiefer-Wolfowitz bound (tr M^-1 for A, N for D).
    H(u) = u^2 / expm1(u)

    @testset "psi(n) <= H(u) lmax / lmin^2 on every enumerated probe, and no probe beyond U0 violates the certificate" begin
        rng = Xoshiro(414)
        n_inst, n_probes, n_beyond = 0, 0, 0
        for _ in 1:24
            V = rand(rng, 3:5); ne = rand(rng, (V - 1):min(V * (V - 1) ÷ 2, 4))
            edges, terminals = random_graph(V, rand(rng, 1:2); ne, rng)
            for noise in (BitFlip(), Depolarizing()), criterion in (:A, :D)
                θ = 0.05 .+ 0.25 .* rand(rng, ne)
                net = Network(edges, terminals, θ; noise, routing = EulerTrail())
                q = shrink.(Ref(noise), θ)
                d, _, _ = column_generation(net, q, out_and_back_seed(net), criterion)
                cr = certificate_radius(d, q)
                cap = ne <= 3 ? 14 : 8
                box = simQNT.box_routes(fill(cap, ne))
                box = box[[feasible(net, view(box, k, :)) for k in 1:size(box, 1)], :]
                ψ = sensitivity(d.p, d.X, q, criterion; X_scan = box)
                ℓ = -log.(q)
                u = 2 .* (box * ℓ)
                for k in 1:size(box, 1)
                    @test ψ[k] <= H(u[k]) * cr.lambda / minimum(ℓ)^2 * (1 + 1e-9) + 1e-12
                    if u[k] > cr.U0
                        @test ψ[k] <= cr.bound * (1 + 1e-9)
                        n_beyond += 1
                    end
                end
                # U0 is the largest root of H(u) lambda / l_min^2 = bound beyond u* (or 0 when the bound is never reached)
                if cr.U0 > 0
                    @test cr.U0 > 1.5936
                    @test H(cr.U0) * cr.lambda / minimum(ℓ)^2 ≈ cr.bound rtol = 1e-9
                end
                n_inst += 1; n_probes += size(box, 1)
            end
        end
        @test n_inst == 96
        @test n_beyond > 0                          # the check "beyond U0" is exercised, not vacuous
    end

    @testset "certificate_radius on a hand-worked diagonal example" begin
        # star(2), bit flip, theta = (0.1, 0.2); closed-form design: M diagonal. lambda_max(D^-1 M^-2 D^-1) is the larger of
        # (1 / (p_i s_i q_i))^2 over channels (diagonal M, M_ii = p_i s_i): computed here directly from the closed form.
        q = shrink.(Ref(BitFlip()), [0.1, 0.2])
        d = closed_form_design(q)
        M = Matrix(info_matrix(d))
        @test isdiag(M) || norm(M - Diagonal(diag(M))) < 1e-12
        lam = maximum((1 ./ (diag(M) .* q)) .^ 2)
        cr = certificate_radius(d, q)
        @test cr.lambda ≈ lam rtol = 1e-9
        @test cr.bound ≈ tr(inv(M)) rtol = 1e-9
    end
end
