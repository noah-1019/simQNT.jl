# Diagnosis of the 26 outliers of Exp 5 (paper 1 version 3, Part 3.1 of the prompt; PLAN_paper1_v3.md Phase 3).
#
# Nothing in src/ is changed and no grid is rerun. Every stage writes a new CSV to results/diagnostics/ (never overwritten).
#
#   julia --project=experiments experiments/diagnose_outliers.jl STAGE [CELL...]
#
#   STAGE  reps       3.1-3.2: reproduce the Exp 5 row, then one record per repetition (outliers_reps.csv)
#          restarts   3.3: re-maximize the bad repetitions from other starts (outliers_restarts.csv), and the 1-D profile
#          simulator  3.4: pooled z-scores per probe and long-probe frequencies, both backends (outliers_probe_freq.csv)
#          bound      3.5: tr(F^-1) in BigFloat against a_crb (outliers_bound.csv)
#          budget     3.6: the tree cell at M = 2e4, 2e5, 2e6 (outliers_budget.csv)
#   CELL   family:N:r:scale, e.g. tree:2:10:10 (default: the three cells of the plan, all depolarizing, optimal design)
#
# Everything is rebuilt as `_exp5_cell` (run_exp5.jl) does it: same draw, same design, same rounding, same rng.

include(joinpath(@__DIR__, "run_exp5.jl"))       # common.jl, _solve, naive_designs
using Printf, LinearAlgebra, Statistics, Random
const Optim = simQNT.Optim

const DIAG = get(ENV, "DIAG_DIR", joinpath(@__DIR__, "results", "diagnostics"))      # DIAG_DIR: a scratch directory for trial runs
const DEFAULT_CELLS = [(:tree, 2, 10, 10), (:random_sparse, 12, 9, 10), (:dumbbell, 17, 7, 100)]
cell_tag(c) = string(c[1], "_", c[2], "_", c[3], "_s", c[4])

# ----------------------------------------------------------------------------------------------------------------------
# The cell, exactly as Exp 5 builds it
# ----------------------------------------------------------------------------------------------------------------------
struct DiagCell
    family::Symbol; N::Int; r::Int; scale::Int
    noise
    net; θ::Vector{Float64}
    design; pruned
    X::Matrix{Int}; counts::Vector{Int}
    M::Int
end

function build_cell(family::Symbol, N::Integer, r::Integer, scale::Integer; noise = Depolarizing(), M::Integer = 20_000,
                    routing = nothing)
    edges, terminals, θ0 = draw(family, N, r; grid = N_GRID[family])
    θ = θ0 ./ scale
    net = network(edges, terminals, θ, noise, routing)
    design, _, _ = _solve(net, :A)
    pruned = prune(design)
    X, counts = protocol_matrix(pruned, M)
    return DiagCell(family, N, r, scale, noise, net, θ, design, pruned, X, counts, M)
end

exp5_row(c::DiagCell, d5; label = "optimal") = d5[(d5.family .== String(c.family)) .& (d5.N .== c.N) .& (d5.r .== c.r) .&
    (d5.noise .== String(_noise_tag(c.noise))) .& (d5.theta_range .== theta_range_tag(c.scale)) .& (d5.design .== label), :][1, :]

# the R = 30 repetitions of `mse()` (common.jl): `estimate` never draws from the rng, so the data can be drawn first
function draw_reps(c::DiagCell; R::Integer = 30, tag::Symbol = :optimal, rng = sim_rng(c.family, c.N, c.r, c.noise, tag))
    return [simulate(c.net, c.X, c.counts; rng, backend = PauliFrameBackend()) for _ in 1:R]
end

# ----------------------------------------------------------------------------------------------------------------------
# estimate_traced: the body of `estimate` (src/estimate.jl) with the optimizer's internals returned. `θstart` and the
# options only choose where and how L-BFGS runs; with the defaults it is `estimate` itself.
# ----------------------------------------------------------------------------------------------------------------------
function wls_start(net, Xk, shotsk, zerosk; ℓmax = 50.0, init = :weighted)
    tmax = simQNT.θmax(net.noise)
    Qhat = clamp.(2 .* zerosk ./ shotsk .- 1, 1e-3, 1 - 1e-3)
    y = -log.(Qhat)
    wls = init == :weighted ? sqrt.(shotsk .* Qhat .^ 2 ./ (1 .- Qhat .^ 2)) : ones(length(y))
    ℓ0 = clamp.((wls .* Xk) \ (wls .* y), 1e-6, ℓmax)
    return clamp.(simQNT.unshrink.(Ref(net.noise), exp.(-ℓ0)), 1e-6, tmax - 1e-6)
end

function estimate_traced(net, X, shots, zeroshots; ℓmax::Real = 50.0, init::Symbol = :weighted, θstart = nothing,
                         g_tol::Real = 1e-10, iterations::Integer = 500)
    N = size(X, 2)
    keep = findall(>(0), shots)
    Xk = X[keep, :]
    rank(Xk; atol = 1e-9) == N || throw(ArgumentError("design is not identifiable"))
    shotsk = Float64.(shots[keep]); zerosk = Float64.(zeroshots[keep])
    tmax = simQNT.θmax(net.noise)
    θ0 = θstart === nothing ? wls_start(net, Xk, shotsk, zerosk; ℓmax, init) : Vector{Float64}(θstart)
    f(θ) = -simQNT.loglikelihood(net, θ, Xk, shotsk, zerosk)
    function g!(g, θ)
        simQNT.loglikelihood_grad!(g, net, θ, Xk, shotsk, zerosk)
        g .*= -1
        return g
    end
    res = Optim.optimize(f, g!, zeros(N), fill(tmax - 1e-9, N), θ0, Optim.Fminbox(Optim.LBFGS()),
                         Optim.Options(g_tol = g_tol, iterations = iterations))
    θ = Optim.minimizer(res)
    g = zeros(N); g!(g, θ)
    return (θ = θ, res = res, θ0 = θ0, converged = Optim.converged(res), iterations = Optim.iterations(res),
            gnorm = norm(g), nedge = count(x -> x < 1e-6 || x > tmax - 1e-6, θ), Xk = Xk, shotsk = shotsk, zerosk = zerosk)
end

ll(c::DiagCell, θ, res) = simQNT.loglikelihood(c.net, θ, c.X, res.shots, res.zeros)
sqerr(c::DiagCell, θ) = sum(abs2, θ .- c.θ)

# ----------------------------------------------------------------------------------------------------------------------
# 3.1 + 3.2: reproduce the row, record every repetition
# ----------------------------------------------------------------------------------------------------------------------
function stage_reps(cells; d5 = CSV.read(joinpath(@__DIR__, "results", "exp5_gain.csv"), DataFrame))
    out = NamedTuple[]
    for (family, N, r, scale) in cells
        t0 = time()
        c = build_cell(family, N, r, scale)
        row = exp5_row(c, d5)
        reps = draw_reps(c)
        ests = [estimate(c.net, c.X, x.shots, x.zeros) for x in reps]
        tr = [estimate_traced(c.net, c.X, x.shots, x.zeros) for x in reps]
        same = all(tr[k].θ == ests[k] for k in eachindex(reps))
        errs = [sqerr(c, θh) for θh in ests]
        tmax = simQNT.θmax(c.noise)
        bf = count(x -> x < 1e-6 || x > tmax - 1e-6, reduce(vcat, ests)) / (30 * c.N)
        println("== ", cell_tag((family, N, r, scale)), " (", round(time() - t0; digits = 1), " s)")
        @printf("   support_size  rebuilt %d  csv %d\n", length(c.pruned.support), row.support_size)
        @printf("   crb_a         rebuilt %.10e  csv %.10e  rel.diff %.2e\n", a_crb(c.net, c.X, c.counts), row.crb_a,
                abs(a_crb(c.net, c.X, c.counts) / row.crb_a - 1))
        @printf("   mse_total     rebuilt %.16e  csv %.16e  %s\n", mean(errs), row.mse_total, isapprox(mean(errs), row.mse_total; rtol = 1e-12) ? "EQUAL (rel. 1e-12; the sum is ordered differently from mse())" : "DIFFERENT")
        @printf("   boundary_frac rebuilt %.6f  csv %.6f\n", bf, row.boundary_frac)
        @printf("   estimate_traced == estimate on all %d repetitions: %s\n", length(reps), same)
        tot = sum(errs)
        for k in eachindex(reps)
            x, t = reps[k], tr[k]
            Lh, Lt = ll(c, t.θ, x), ll(c, c.θ, x)
            w = argmax(abs.(t.θ .- c.θ))
            push!(out, (cell = cell_tag((family, N, r, scale)), rep = k, sq_err = errs[k], share = errs[k] / tot,
                        L_hat = Lh, L_true = Lt, dL = Lh - Lt, converged = t.converged, iterations = t.iterations,
                        gnorm = t.gnorm, n_on_edge = t.nedge, worst_channel = w, theta_hat_worst = t.θ[w], theta_true_worst = c.θ[w],
                        theta_hat = join(round.(t.θ; sigdigits = 5), ";"), zeros = join(x.zeros, ";")))
        end
        o = filter(x -> x.cell == cell_tag((family, N, r, scale)), out)
        bad = sort(o; by = x -> -x.sq_err)[1:min(4, length(o))]
        println("   largest repetitions (rep, sq.err, share, ΔL = L(θ̂) − L(θtrue), converged, iterations, ‖grad‖, channels on the edge):")
        for b in bad
            @printf("     rep %2d  %.3e  %5.1f%%  ΔL %+12.4f  conv %-5s it %3d  ‖g‖ %.2e  edge %d\n", b.rep, b.sq_err, 100b.share, b.dL, b.converged,
                    b.iterations, b.gnorm, b.n_on_edge)
        end
    end
    path = joinpath(DIAG, "outliers_reps" * get(ENV, "DIAG_SUFFIX", "") * ".csv")
    write_new(path, DataFrame(out))
    return out
end

function write_new(path, df)
    isfile(path) && error("$path exists; results are never overwritten (rename or remove it deliberately)")
    mkpath(dirname(path)); CSV.write(path, df); println("wrote ", path)
end

# ----------------------------------------------------------------------------------------------------------------------
# 3.3 restarts of the bad repetitions
# ----------------------------------------------------------------------------------------------------------------------
# log-shrinkage coordinates: ℓ = -log q, L(ℓ) = Σ k log((1+e^-u)/2) + (T-k) log((1-e^-u)/2), u = Xℓ, box [0, ℓmax]
function estimate_logshrink(net, Xk, shotsk, zerosk; ℓ0, ℓmax = 50.0, g_tol = 1e-10, iterations = 500)
    N = size(Xk, 2)
    function f(ℓ)
        u = Xk * ℓ; Q = exp.(-u)
        return -sum(@. zerosk * log((1 + Q) / 2) + (shotsk - zerosk) * log(max(-expm1(-u) / 2, 1e-300)))
    end
    function g!(g, ℓ)
        u = Xk * ℓ; Q = exp.(-u)
        cvec = @. Q * (zerosk / (1 + Q) - (shotsk - zerosk) / max(-expm1(-u), 1e-300))
        g .= Xk' * cvec            # d(-L)/dℓ = X' c  (u = Xℓ, dQ/dℓ = -Q X)
        return g
    end
    res = Optim.optimize(f, g!, zeros(N), fill(ℓmax, N), clamp.(ℓ0, 1e-9, ℓmax - 1e-9), Optim.Fminbox(Optim.LBFGS()),
                         Optim.Options(g_tol = g_tol, iterations = iterations))
    ℓ = Optim.minimizer(res)
    return simQNT.unshrink.(Ref(net.noise), exp.(-ℓ))
end

function stage_restarts(cells; reps_csv = joinpath(DIAG, "outliers_reps.csv"), coverage = 0.9, nrandom = 20)
    allreps = CSV.read(reps_csv, DataFrame)
    out = NamedTuple[]
    for (family, N, r, scale) in cells
        tag = cell_tag((family, N, r, scale))
        c = build_cell(family, N, r, scale)
        reps = draw_reps(c)
        sub = sort(allreps[allreps.cell .== tag, :], :sq_err; rev = true)
        nbad = something(findfirst(cumsum(sub.share) .>= coverage), nrow(sub))
        bad = sub.rep[1:nbad]
        tmax = simQNT.θmax(c.noise)
        println("== ", tag, ": ", nbad, " bad repetitions (90% of the squared error): ", bad)
        for k in bad
            x = reps[k]
            keep = findall(>(0), x.shots); Xk = c.X[keep, :]; sh = Float64.(x.shots[keep]); zr = Float64.(x.zeros[keep])
            rec(start, θ) = (push!(out, (cell = tag, rep = k, start = start, L = simQNT.loglikelihood(c.net, θ, c.X, x.shots, x.zeros),
                                         sq_err = sqerr(c, θ), theta = join(round.(θ; sigdigits = 6), ";"))); nothing)
            rec("truth_of_the_run_(θ_true)_L", c.θ)                                          # L(θ_true) itself
            rec("default_estimate", estimate(c.net, c.X, x.shots, x.zeros))
            rec("from_θ_true", estimate_traced(c.net, c.X, x.shots, x.zeros; θstart = c.θ).θ)
            rec("from_WLS_weighted", estimate_traced(c.net, c.X, x.shots, x.zeros; init = :weighted).θ)
            rec("from_unweighted", estimate_traced(c.net, c.X, x.shots, x.zeros; init = :unweighted).θ)
            rec("tight_options", estimate_traced(c.net, c.X, x.shots, x.zeros; g_tol = 1e-14, iterations = 10_000).θ)
            for j in 1:nrandom
                rs = Xoshiro(hash((tag, k, :restart, j)) % UInt32)
                rec("random_$j", estimate_traced(c.net, c.X, x.shots, x.zeros; θstart = tmax .* rand(rs, c.N)).θ)
            end
            ℓ0 = -log.(simQNT.shrink.(Ref(c.noise), wls_start(c.net, Xk, sh, zr)))
            rec("log_shrinkage_coordinates", estimate_logshrink(c.net, Xk, sh, zr; ℓ0))
            o = filter(y -> y.cell == tag && y.rep == k, out)
            Lt = o[1].L
            println("  rep ", k, ": L(θ_true) = ", round(Lt; digits = 3))
            for y in o[2:end]
                (startswith(y.start, "random_") && parse(Int, y.start[8:end]) > 3) && continue
                @printf("    %-26s L - L(θ_true) = %+12.4f   sq.err %.3e   θ = %s\n", y.start, y.L - Lt, y.sq_err, y.theta)
            end
            Ls = [y.L for y in o[2:end]]
            @printf("    over all %d starts: best L − L(θ_true) = %+.4f, worst %+.4f; starts within 1e-6 of the best L: %d\n",
                    length(Ls), maximum(Ls) - Lt, minimum(Ls) - Lt, count(L -> L >= maximum(Ls) - 1e-6, Ls))
        end
    end
    write_new(joinpath(DIAG, "outliers_restarts.csv"), DataFrame(out))
    return out
end

# ----------------------------------------------------------------------------------------------------------------------
# 3.4 simulator (hypothesis 4)
# ----------------------------------------------------------------------------------------------------------------------
probeQ(c::DiagCell, n) = prod(simQNT.shrink.(Ref(c.noise), c.θ) .^ n)

function stage_simulator(cells; n_pauli = 1_000_000, n_register = 10_000)
    out = NamedTuple[]
    for (family, N, r, scale) in cells
        tag = cell_tag((family, N, r, scale))
        c = build_cell(family, N, r, scale)
        reps = draw_reps(c)
        zs = sum(x.zeros for x in reps); shots = sum(x.shots for x in reps)
        println("== ", tag)
        nbad = 0
        for k in axes(c.X, 1)
            Q = probeQ(c, c.X[k, :]); p = (1 + Q) / 2
            z = (zs[k] - shots[k] * p) / sqrt(shots[k] * p * (1 - p))
            abs(z) > 4.5 && (nbad += 1)
            push!(out, (cell = tag, kind = "pooled_reps", probe = k, crossings = sum(c.X[k, :]), runs = shots[k], observed_p0 = zs[k] / shots[k],
                        predicted_p0 = p, z = z))
        end
        @printf("   pooled 30 repetitions: %d probes, %d with |z| > 4.5\n", size(c.X, 1), nbad)
        k = argmax(vec(sum(c.X, dims = 2)))                    # the longest probe
        n = c.X[k, :]; Q = probeQ(c, n); p = (1 + Q) / 2
        for (name, backend, M) in (("PauliFrameBackend", PauliFrameBackend(), n_pauli), ("RegisterBackend", RegisterBackend(), n_register))
            nz = simulate(c.net, compile(c.net, n), M; rng = Xoshiro(hash((tag, name, :longest)) % UInt32), backend)   # the zero count
            ph = nz / M; z = (nz - M * p) / sqrt(M * p * (1 - p))
            push!(out, (cell = tag, kind = name, probe = k, crossings = sum(n), runs = M, observed_p0 = ph, predicted_p0 = p, z = z))
            @printf("   longest probe (%d crossings, Q = %.4g): %-18s %8d runs  P0 observed %.5f  predicted %.5f  z = %+.2f\n", sum(n), Q, name, M, ph, p, z)
        end
    end
    write_new(joinpath(DIAG, "outliers_probe_freq.csv"), DataFrame(out))
    return out
end

# ----------------------------------------------------------------------------------------------------------------------
# 3.5 bound in BigFloat (hypothesis 3)
# ----------------------------------------------------------------------------------------------------------------------
function bound_bigfloat(c::DiagCell, X = c.X, counts = c.counts; prec = 256)
    setprecision(BigFloat, prec) do
        N = size(X, 2)
        q = [BigFloat(simQNT.shrink(c.noise, θ)) for θ in c.θ]
        dq = [BigFloat(simQNT.dshrink(c.noise, θ)) for θ in c.θ]
        F = zeros(BigFloat, N, N)
        for k in axes(X, 1)
            Q = prod(q .^ X[k, :])
            g = [X[k, μ] * dq[μ] / q[μ] for μ in 1:N]
            F .+= counts[k] * Q^2 / (1 - Q^2) * (g * g')
        end
        # trace of the inverse by solving F x_j = e_j in BigFloat (LU)
        Fi = inv(F)
        return (tr = tr(Fi), F = F)
    end
end

function stage_bound(cells; d5 = CSV.read(joinpath(@__DIR__, "results", "exp5_gain.csv"), DataFrame))
    out = NamedTuple[]
    # first: a normal Exp 5 row, to settle the units
    norm_row = d5[(d5.design .== "optimal") .& (d5.noise .== "Depolarizing") .& (d5.theta_range .== "0.005-0.03") .& (d5.family .== "tree") .&
                  (d5.N .== 6) .& (d5.r .== 1), :]
    for (family, N, r, scale) in vcat([(:tree, 6, 1, 10)], cells)
        tag = cell_tag((family, N, r, scale))
        c = build_cell(family, N, r, scale)
        row = exp5_row(c, d5)
        b = bound_bigfloat(c)
        acrb = a_crb(c.net, c.X, c.counts)
        conds = Float64(cond(Float64.(b.F)))
        push!(out, (cell = tag, a_crb = acrb, tr_Finv_bigfloat = Float64(b.tr), rel_diff = Float64(abs(b.tr / acrb - 1)), cond_F = conds,
                    csv_crb_a = row.crb_a, csv_mse_total = row.mse_total, mse_over_bound_csv = row.mse_total / row.crb_a))
        @printf("%-22s a_crb %.10e  tr(F⁻¹) BigFloat %.10e  rel.diff %.2e  cond(F) %.2e  (csv crb_a %.10e)\n", tag, acrb, Float64(b.tr),
                Float64(abs(b.tr / acrb - 1)), conds, row.crb_a)
    end
    write_new(joinpath(DIAG, "outliers_bound.csv"), DataFrame(out))
    return out
end

# ----------------------------------------------------------------------------------------------------------------------
# 3.6 budget on the tree cell
# ----------------------------------------------------------------------------------------------------------------------
function stage_budget(; family = :tree, N = 2, r = 10, scale = 10, Ms = (20_000, 200_000, 2_000_000), R = 200)
    out = NamedTuple[]
    for M in Ms
        c = build_cell(family, N, r, scale; M)
        bound = a_crb(c.net, c.X, c.counts)
        rng = Xoshiro(hash((family, N, r, :Depolarizing, M, :budget)) % UInt32)
        t0 = time()
        errs = Float64[]
        for _ in 1:R
            x = simulate(c.net, c.X, c.counts; rng, backend = PauliFrameBackend())
            push!(errs, sqerr(c, estimate(c.net, c.X, x.shots, x.zeros)))
        end
        ratio = mean(errs) / bound
        se = std(errs) / sqrt(R) / bound
        push!(out, (family = String(family), N = N, r = r, scale = scale, M = M, R = R, bound = bound, mse_over_bound = ratio, se = se,
                    median_sqerr_over_bound = median(errs) / bound, frac_over_100x = count(>(100bound), errs) / R,
                    seconds = time() - t0))
        @printf("M = %9d  bound %.3e  MSE/bound %.3f ± %.3f   median(sq.err)/bound %.3f   fraction of reps with sq.err > 100×bound: %.3f   (%.0f s)\n",
                M, bound, ratio, se, median(errs) / bound, count(>(100bound), errs) / R, time() - t0)
    end
    write_new(joinpath(DIAG, "outliers_budget.csv"), DataFrame(out))
    return out
end

# ----------------------------------------------------------------------------------------------------------------------
# 3.7 spread to the other outliers, and to designs that are not outliers
# ----------------------------------------------------------------------------------------------------------------------
# the candidate fix evaluated here, NOT applied to src/: maximize from both the weighted and the unweighted start, keep the higher L
function estimate_best(net, X, shots, zeroshots)
    a = estimate_traced(net, X, shots, zeroshots; init = :weighted)
    b = estimate_traced(net, X, shots, zeroshots; init = :unweighted)
    La = simQNT.loglikelihood(net, a.θ, X, shots, zeroshots); Lb = simQNT.loglikelihood(net, b.θ, X, shots, zeroshots)
    return Lb > La ? b.θ : a.θ
end

const OUTLIERS_26 = [(:dumbbell, 17, 7, 100), (:dumbbell, 33, 2, 100), (:random_dense, 24, 2, 100), (:random_sparse, 16, 4, 100),
    (:star, 32, 5, 100), (:star, 64, 7, 100), (:path, 15, 9, 10), (:path, 23, 1, 10), (:path, 23, 2, 10), (:path, 23, 7, 10),
    (:path, 31, 5, 10), (:random_dense, 16, 5, 10), (:random_dense, 16, 9, 10), (:random_dense, 24, 2, 10), (:random_dense, 32, 3, 10),
    (:random_dense, 32, 8, 10), (:random_dense, 32, 10, 10), (:random_sparse, 12, 4, 10), (:random_sparse, 12, 9, 10),
    (:random_sparse, 16, 4, 10), (:random_sparse, 16, 10, 10), (:random_sparse, 24, 4, 10), (:random_sparse, 32, 1, 10),
    (:random_sparse, 32, 2, 10), (:random_sparse, 32, 9, 10), (:tree, 2, 10, 10)]

function nonoutlier_cells(d5; n = 20, maxN = 32, seed = 20261117)
    o = d5[(d5.design .== "optimal") .& (d5.noise .== "Depolarizing") .& (d5.theta_range .!= "0.05-0.3") .& (d5.N .<= maxN) .&
           isfinite.(d5.mse_total) .& (d5.mse_total ./ d5.crb_a .<= 5), :]
    idx = randperm(Xoshiro(seed), nrow(o))[1:n]
    return [(Symbol(o.family[i]), o.N[i], o.r[i], o.theta_range[i] == "0.005-0.03" ? 10 : 100) for i in idx]
end

function spread_row(c::DiagCell, group, d5)
    t0 = time()
    row = exp5_row(c, d5)
    reps = draw_reps(c)
    crb = a_crb(c.net, c.X, c.counts)
    tr = [estimate_traced(c.net, c.X, x.shots, x.zeros) for x in reps]
    errs = [sqerr(c, t.θ) for t in tr]
    dL = [ll(c, tr[k].θ, reps[k]) - ll(c, c.θ, reps[k]) for k in eachindex(reps)]
    bad = errs .> 25crb
    best = [bad[k] ? estimate_best(c.net, c.X, reps[k].shots, reps[k].zeros) : tr[k].θ for k in eachindex(reps)]
    unw = [bad[k] ? estimate_traced(c.net, c.X, reps[k].shots, reps[k].zeros; init = :unweighted).θ : tr[k].θ for k in eachindex(reps)]
    errs_best = [sqerr(c, θ) for θ in best]; errs_unw = [sqerr(c, θ) for θ in unw]
    return (group = group, cell = cell_tag((c.family, c.N, c.r, c.scale)), status = String(c.design.status), mse_over_bound_rebuilt = mean(errs) / crb,
            mse_over_bound_csv = row.mse_total / row.crb_a, reproduces = isapprox(mean(errs), row.mse_total; rtol = 1e-9), n_bad = count(bad),
            n_bad_optimizer = count(bad .& (dL .< 0)), n_bad_mle_far = count(bad .& (dL .>= 0)), n_bad_repaired_unweighted = count(bad .& (errs_unw .<= 25crb)),
            n_bad_repaired_best_of_two = count(bad .& (errs_best .<= 25crb)), mse_over_bound_best_of_two = mean(errs_best) / crb,
            max_abs_theta_hat_minus_half_tmax = isempty(findall(bad)) ? NaN : minimum(abs(tr[k].θ[argmax(abs.(tr[k].θ .- c.θ))] - simQNT.θmax(c.noise) / 2) for k in findall(bad)),
            seconds = time() - t0)
end

function stage_spread()
    d5 = CSV.read(joinpath(@__DIR__, "results", "exp5_gain.csv"), DataFrame)
    out = NamedTuple[]
    for (group, cells) in (("outlier", OUTLIERS_26), ("non_outlier", nonoutlier_cells(d5)))
        for cell in cells
            try
                c = build_cell(cell...)
                r = spread_row(c, group, d5)
                push!(out, r)
                @printf("%-12s %-24s status %-18s MSE/bound rebuilt %9.2f (csv %9.2f)  bad reps %2d (optimizer %2d, MLE far %2d)  repaired: unweighted %2d, best-of-two %2d  → MSE/bound %.3f   %.0f s\n",
                        group, r.cell, r.status, r.mse_over_bound_rebuilt, r.mse_over_bound_csv, r.n_bad, r.n_bad_optimizer, r.n_bad_mle_far,
                        r.n_bad_repaired_unweighted, r.n_bad_repaired_best_of_two, r.mse_over_bound_best_of_two, r.seconds)
            catch e
                println(group, " ", cell_tag(cell), " FAILED: ", first(sprint(showerror, e), 150))
            end
        end
    end
    write_new(joinpath(DIAG, "outliers_spread.csv"), DataFrame(out))
    return out
end

# ----------------------------------------------------------------------------------------------------------------------
# 3.8 bit flip under Euler routing: do the 1.68x (tree N = 64) and 1.79x (path N = 7) excesses of routing_mse_check.py shrink?
# ----------------------------------------------------------------------------------------------------------------------
function stage_bitflip(; cells = ((:tree, 64), (:path, 7)), R_θ = 10)
    e = CSV.read(joinpath(@__DIR__, "results", "scaling_bitflip_euler.csv"), DataFrame)
    s = CSV.read(joinpath(@__DIR__, "results", "scaling.csv"), DataFrame)
    s = s[(s.noise .== "BitFlip") .& (s.criterion .== "A"), :]
    out = NamedTuple[]
    for (family, N) in cells, r in 1:R_θ
        c = build_cell(family, N, r, 1; noise = BitFlip(), routing = EulerTrail())
        er = e[(e.family .== String(family)) .& (e.N .== N) .& (e.r .== r) .& (e.criterion .== "A"), :][1, :]
        sr = s[(s.family .== String(family)) .& (s.N .== N) .& (s.r .== r), :][1, :]
        reps = draw_reps(c; tag = :A)
        cur = [estimate(c.net, c.X, x.shots, x.zeros) for x in reps]
        tr = [estimate_traced(c.net, c.X, x.shots, x.zeros) for x in reps]
        best = [estimate_best(c.net, c.X, x.shots, x.zeros) for x in reps]
        crb = a_crb(c.net, c.X, c.counts)
        nbad = count(sqerr(c, cur[k]) > 25crb for k in eachindex(reps))
        mcur, mbest = mean(sqerr(c, θ) for θ in cur), mean(sqerr(c, θ) for θ in best)
        tmax = simQNT.θmax(c.noise)
        bfrac(v) = count(x -> x < 1e-6 || x > tmax - 1e-6, reduce(vcat, v)) / (length(v) * N)
        push!(out, (family = String(family), N = N, r = r, a_ratio = er.value / sr.value, mse_euler_csv = er.mse_total, mse_euler_rebuilt = mcur,
                    mse_euler_best_of_two = mbest, mse_shield_csv = sr.mse_total, boundary_euler_csv = er.boundary_frac,
                    boundary_shield_csv = sr.boundary_frac, n_reps_over_25x_bound = nbad,
                    reproduces = isapprox(mcur, er.mse_total; rtol = 1e-9), traced_equals_estimate = all(tr[k].θ == cur[k] for k in eachindex(reps))))
        @printf("%-5s N=%2d r=%2d  A ratio %8.3f  MSE Euler csv %.4e rebuilt %.4e best-of-two %.4e   shield %.4e   reps > 25×bound: %d   reproduces %s\n", family, N, r,
                er.value / sr.value, er.mse_total, mcur, mbest, sr.mse_total, nbad, isapprox(mcur, er.mse_total; rtol = 1e-9))
    end
    df = DataFrame(out)
    # the check of routing_mse_check.py: draws with <= 1% of estimates on the edge for both, mean of the ratios, q = MSE ratio / A ratio
    for (family, N) in cells
        g = df[(df.family .== String(family)) .& (df.N .== N), :]
        ok = g[(g.boundary_euler_csv .<= 0.01) .& (g.boundary_shield_csv .<= 0.01), :]
        q(m) = mean(m ./ ok.mse_shield_csv) / mean(ok.a_ratio)       # the script averages ratios: mean(rm) / mean(ra)
        qs(col) = mean(ok[!, col] ./ ok.mse_shield_csv) / mean(ok.a_ratio)
        @printf("%-5s N=%2d: %d draws with <= 1%% on the edge;  q = MSE ratio / A ratio:  csv %.3f   rebuilt %.3f   best-of-two %.3f\n", family, N, nrow(ok),
                qs(:mse_euler_csv), qs(:mse_euler_rebuilt), qs(:mse_euler_best_of_two))
    end
    write_new(joinpath(DIAG, "outliers_bitflip_euler.csv"), df)
    return df
end

# ----------------------------------------------------------------------------------------------------------------------
function parse_cells(args)
    isempty(args) && return DEFAULT_CELLS
    return [(Symbol(a[1]), parse(Int, a[2]), parse(Int, a[3]), parse(Int, a[4])) for a in split.(args, ":")]
end

if abspath(PROGRAM_FILE) == (@__FILE__) && !isempty(ARGS)
    LinearAlgebra.BLAS.set_num_threads(1)
    stage = ARGS[1]
    cells = parse_cells(ARGS[2:end])
    stage == "reps" && stage_reps(cells)
    stage == "restarts" && stage_restarts(cells)
    stage == "simulator" && stage_simulator(cells)
    stage == "bound" && stage_bound(cells)
    stage == "budget" && stage_budget()
    stage == "spread" && stage_spread()
    stage == "bitflip" && stage_bitflip()
end
