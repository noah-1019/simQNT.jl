# Validation of the v0.4 changes (QNT_paper/update.tex cites every table this writes).
#
#   julia --project=experiments --threads=4 experiments/validate_v04.jl   (V7 needs > 1 thread)
#
# Writes results/validation/V*.csv. Each section is independent and documented where it
# is defined; nothing here is used by the Exp 0-4 pipeline. The v0.3 baseline numbers are
# read from results/v0.3/ (the CSVs of commit 18e924f).

using simQNT
using Random
using Statistics
using LinearAlgebra
using Printf
using CSV
using DataFrames
include("run_scaling.jl")     # common.jl + _scaling_cell

const VDIR = joinpath(@__DIR__, "results", "validation")
const V03 = joinpath(@__DIR__, "results", "v0.3")

function _feasible_box(net, cap)
    B = simQNT.box_routes(fill(cap, nchannels(net)))
    return B[[feasible(net, view(B, k, :)) for k in 1:size(B, 1)], :]
end

function _load_fixture()
    lines = readlines(joinpath(pkgdir(simQNT), "test", "fixtures", "constrained_reference.csv"))[2:end]
    return map(lines) do line
        f = split(line, ",")
        support_str = strip(join(f[7:end-2], ","), '"')
        sup = [(parse.(Int, split(a, ",")), parse(Float64, b)) for part in split(support_str, " | ") for (a, b) in (split(part, ":"),)]
        (instance = String(f[1]), criterion = Symbol(f[2]), θ = parse.(Float64, split(f[4], "|")),
         phi = parse(Float64, f[5]), X = reduce(vcat, permutedims.(first.(sup))), p = last.(sup))
    end
end

# V1. The four Python-reference instances (EulerTrail, bit flip): Kiefer-Wolfowitz
# efficiency of the fixture design and of the v0.4 design against EVERY feasible route
# in the box {0..cap}^N. Efficiency 1 = optimal over that whole set.
function v1_fixture_box()
    builders = Dict("star3" => (star(3), 12), "path4" => (path(4), 12),
                    "dumbbell2_2" => (dumbbell(2, 2), 9), "full_tree2_2" => (full_tree(2, 2), 8))
    rows = NamedTuple[]
    for fx in _load_fixture()
        (edges, terminals), cap = builders[fx.instance]
        net = Network(edges, terminals, fx.θ; routing = EulerTrail())
        q = shrink.(Ref(BitFlip()), fx.θ)
        box = _feasible_box(net, cap)
        dfix = Design(fx.p, fx.X, q, fx.criterion)
        t = @elapsed d, rounds = column_generation(net, q, out_and_back_seed(net), fx.criterion)
        dsdp, _ = column_generation(net, q, out_and_back_seed(net), fx.criterion; solver = :sdp)
        push!(rows, (instance = fx.instance, criterion = String(fx.criterion), box_cap = cap, n_feasible = size(box, 1),
                     fixture_value = fx.phi, fixture_eff_box = certify(dfix; X_scan = box).efficiency_bound,
                     v04_value = d.value, v04_eff_box = certify(d; X_scan = box).efficiency_bound,
                     v04_sdp_value = dsdp.value, rounds = rounds,
                     v04_support = join([join(d.X[k, :], " ") for k in d.support], " | "), seconds = t))
    end
    return DataFrame(rows)
end

# V2. Solver comparison on the scaling cells, depolarizing (EulerTrail), draw r = 1:
# v0.4 column generation with the multiplicative inner solver vs the same loop with the
# SDP inner solver (`solver = :sdp`), and the v0.3 value of the same cell from
# results/v0.3/scaling.csv (non-random families only: their draws are bit-identical).
function v2_solver(; cells = [(:star, 8), (:star, 16), (:dumbbell, 9), (:dumbbell, 17), (:tree, 8), (:tree, 16),
                               (:tree, 24), (:path, 7), (:path, 11), (:path, 15)], sdp_max_N = 17)
    old = CSV.read(joinpath(V03, "scaling.csv"), DataFrame)
    rows = NamedTuple[]
    for (fam, N) in cells, crit in (:A, :D)
        edges, terminals, θ = draw(fam, N, 1)
        net = Network(edges, terminals, θ; noise = Depolarizing())
        q = shrink.(Ref(net.noise), θ)
        seed = out_and_back_seed(net)
        t_m = @elapsed dm, rm = column_generation(net, q, seed, crit)
        vs, t_s, rs = NaN, NaN, -1
        if N <= sdp_max_N
            t_s = @elapsed ds, rs = column_generation(net, q, seed, crit; solver = :sdp)
            vs = ds.value
        end
        o = old[(old.family .== String(fam)) .& (old.N .== N) .& (old.r .== 1) .& (old.noise .== "Depolarizing") .&
                (old.criterion .== String(crit)), :]
        v03 = nrow(o) == 1 ? o.value[1] : NaN                    # θ units: a_value / d_value
        t03 = nrow(o) == 1 ? o.design_seconds[1] : NaN
        # convert the q-unit criterion to the CSV's θ units for the comparison
        new_θ = crit == :A ? a_value(dm, net.noise) : d_value(dm, net.noise)
        push!(rows, (family = String(fam), N = N, criterion = String(crit),
                     v04_value = new_θ, v03_value = v03, rel_change = (new_θ - v03) / v03,
                     mult_vs_sdp_rel = (dm.value - vs) / abs(vs),
                     v04_seconds = t_m, sdp_loop_seconds = t_s, v03_seconds = t03,
                     rounds_mult = rm, rounds_sdp = rs, K = size(dm.X, 1), support = length(dm.support),
                     kw_eff = certify(dm).efficiency_bound))
        println(rows[end])
    end
    return DataFrame(rows)
end

# V3. Wishart correction of the generalized variance, by pure Monte Carlo with a KNOWN
# Σ (no simulator involved): R samples x_r ~ N(0, Σ), Σ a random SPD matrix with
# condition number ~1e3. Reports E[g/g_true] for g_true = det(Σ)^{1/N} and:
#   raw     : det(S0)^{1/N},           S0 = (1/R) Σ x xᵀ          (v0.4 gen_var_raw)
#   logcorr : exp((logdet S0 - b)/N),  b = wishart_logdet_bias(N, R)   (v0.4 gen_var)
#   old     : det(cov(x) + x̄x̄ᵀ)^{1/N}                               (v0.3 gen_var)
# plus the predicted means wishart_det_factor(N, R)^{1/N} and exp(b/N), and the mean of
# log(g/g_true) (0 for an estimator unbiased in log).
function v3_wishart(; Ns = (4, 8, 16, 24, 32), Rs = (30, 60), trials = 4000)
    rng = Xoshiro(3)
    rows = NamedTuple[]
    for N in Ns, R in (Rs..., 5N)
        R > N || continue
        A = randn(rng, N, N); U = Matrix(qr(A).Q)
        Σ = Symmetric(U * Diagonal(10.0 .^ range(0, -3, length = N)) * U')
        L = cholesky(Σ).L
        gtrue = exp(logdet(Σ) / N)
        b = wishart_logdet_bias(N, R)
        raw = Float64[]; lc = Float64[]; old = Float64[]
        for _ in 1:trials
            Xs = (L * randn(rng, N, R))'                          # R × N
            S0 = Symmetric(Xs' * Xs ./ R)
            ld = logdet(S0)
            push!(raw, exp(ld / N) / gtrue)
            push!(lc, exp((ld - b) / N) / gtrue)
            xb = vec(mean(Xs, dims = 1))
            push!(old, exp(logdet(Symmetric(cov(Xs) + xb * xb')) / N) / gtrue)
        end
        push!(rows, (N = N, R = R, trials = trials,
                     mean_raw = mean(raw), pred_raw_mean = wishart_det_factor(N, R)^(1 / N),
                     pred_raw_geo = exp(b / N), mean_old = mean(old),
                     mean_logcorr = mean(lc), mean_log_logcorr = mean(log.(lc)), sd_log_logcorr = std(log.(lc)),
                     pred_sd_log = wishart_logdet_sd(N, R) / N,
                     coverage_logcorr_95 = mean(abs.(log.(lc)) .<= 1.96 * wishart_logdet_sd(N, R) / N),
                     mean_log_raw = mean(log.(raw))))
    end
    return DataFrame(rows)
end

# V4. The total-MSE estimator and its 95% interval, with a KNOWN answer: θ̂_r = θ + e_r,
# e_r ~ N(b, Σ), so the true total MSE is tr Σ + |b|². Per trial, compares
#   v0.3 estimator  Σ_i var_i + b̂_i²  (1/(R-1) variance)   -- mean / truth
#   v0.4 estimator  tr S0 = mean_r |e_r|²                 -- mean / truth
# and the coverage of two intervals for the v0.4 estimator: a percentile bootstrap
# (B = 400) and the Satterthwaite interval used by `mse` (common.jl).
function v4_mse_interval(; Ns = (7, 16, 32, 64), Rs = (30, 60), trials = 2000, B = 400)
    rng = Xoshiro(4)
    rows = NamedTuple[]
    for N in Ns, R in Rs
        A = randn(rng, N, N)
        Σ = Symmetric(A * A' ./ N + 0.2I) .* 1e-4
        L = cholesky(Σ).L
        b = fill(2e-3, N)
        truth = tr(Σ) + sum(abs2, b)
        old = Float64[]; new = Float64[]; cov_boot = 0; cov_sat = 0
        for _ in 1:trials
            Eb = (L * randn(rng, N, R))' .+ b'
            push!(old, sum(var(Eb, dims = 1)) + sum(abs2, mean(Eb, dims = 1)))
            t0 = sum(abs2, Eb) / R
            push!(new, t0)
            bs = [sum(abs2, Eb[rand(rng, 1:R, R), :]) / R for _ in 1:B]
            cov_boot += quantile(bs, 0.025) <= truth <= quantile(bs, 0.975)
            C = cov(Eb); n = R - 1; bh = vec(mean(Eb, dims = 1))
            trΣ2 = max(n / (n + 1) * (tr(C * C) - tr(C)^2 / n), 0.0)
            lo, hi = _satterthwaite(t0, (2trΣ2 + 4dot(bh, C * bh)) / R)
            cov_sat += lo <= truth <= hi
        end
        push!(rows, (N = N, R = R, trials = trials, mean_old_over_truth = mean(old) / truth,
                     pred_old_over_truth = (tr(Σ) * (1 + 1 / R) + sum(abs2, b)) / truth,
                     mean_new_over_truth = mean(new) / truth,
                     mc_se_new = std(new) / sqrt(trials) / truth,
                     coverage_bootstrap = cov_boot / trials, coverage_satterthwaite = cov_sat / trials))
        println(rows[end])
    end
    return DataFrame(rows)
end

# V5. Numerics. (a) w(n) = 4Q²/(1-Q²): direct formula vs expm1 form vs BigFloat across
# 1 - Q from 1e-1 to 1e-14. (b) conditioning of the information matrices of real optimal
# designs (depolarizing, EulerTrail, including the longest-route cells) and the accuracy
# of tr M⁻¹ by plain `inv` vs BigFloat -- the evidence that neither a Jacobi-scaled
# inverse nor extended precision is needed.
function v5_numerics(; cells = [(:path, 15), (:path, 23), (:path, 31), (:dumbbell, 33), (:tree, 32), (:star, 32)])
    rows_w = NamedTuple[]
    for k in 1:14
        oneminusQ = 10.0^(-k)
        u = -log1p(-oneminusQ)                       # Q = e^-u exactly in Float64 terms
        Q = exp(-u)
        direct = 4Q^2 / (1 - Q^2)
        new = 4 / expm1(2u)
        Qb = exp(-big(u)); wb = 4Qb^2 / (1 - Qb^2)
        push!(rows_w, (one_minus_Q = oneminusQ, relerr_direct = Float64(abs(direct - wb) / wb),
                       relerr_expm1 = Float64(abs(new - wb) / wb)))
    end
    rows_m = NamedTuple[]
    for (fam, N) in cells, crit in (:A, :D)
        edges, terminals, θ = draw(fam, N, 1)
        net = Network(edges, terminals, θ; noise = Depolarizing())
        d = optimal_design(net; criterion = crit)
        M = Matrix(info_matrix(d))
        Mib = inv(big.(M))
        trb = tr(Mib)
        ldb = logdet(big.(M))
        dg = diag(M)
        push!(rows_m, (family = String(fam), N = N, criterion = String(crit), cond = cond(M),
                       diag_spread = maximum(dg) / minimum(dg),
                       relerr_tr_inv = Float64(abs(tr(inv(M)) - trb) / trb),
                       relerr_logdet = Float64(abs(logdet(Symmetric(M)) - ldb) / abs(ldb)),
                       max_relerr_inv_entries = Float64(maximum(abs.((big.(inv(M)) .- Mib) ./ Mib)))))
    end
    return DataFrame(rows_w), DataFrame(rows_m)
end

# V6. Estimator warm start: on three cells, R repetitions each, the MLE from the v0.4
# Fisher-weighted start vs the v0.3 unweighted start, on the SAME simulated data.
function v6_estimator(; cells = [(:dumbbell, 9, BitFlip()), (:tree, 16, Depolarizing()), (:path, 11, Depolarizing())],
                      R = 100, M = 20_000)
    rows = NamedTuple[]
    for (fam, N, noise) in cells
        edges, terminals, θ = draw(fam, N, 1)
        net = Network(edges, terminals, θ; noise)
        d = optimal_design(net; criterion = :A)
        X, counts = protocol_matrix(prune(d), M)
        let res = simulate(net, X, counts; rng = Xoshiro(0))            # warm-up: compile both paths
            estimate(net, X, res.shots, res.zeros); estimate(net, X, res.shots, res.zeros; init = :unweighted)
        end
        rng = Xoshiro(hash((fam, N, :v6)) % UInt32)
        dmax = 0.0; llgap = 0.0; tw = 0.0; tu = 0.0; fw = 0; fu = 0
        for _ in 1:R
            res = simulate(net, X, counts; rng, backend = PauliFrameBackend())
            a = b = nothing
            tw += @elapsed try a = estimate(net, X, res.shots, res.zeros) catch; fw += 1 end
            tu += @elapsed try b = estimate(net, X, res.shots, res.zeros; init = :unweighted) catch; fu += 1 end
            (a === nothing || b === nothing) && continue
            dmax = max(dmax, maximum(abs.(a .- b)))
            la = simQNT.loglikelihood(net, a, X, res.shots, res.zeros)
            lb = simQNT.loglikelihood(net, b, X, res.shots, res.zeros)
            llgap = max(llgap, abs(la - lb))
        end
        sd_min = sqrt(minimum(diag(inv(qfim(X, counts, shrink.(Ref(noise), θ)))))) /
                 sqrt(simQNT.fisher_scale(noise))                      # smallest per-edge CRB sd
        push!(rows, (family = String(fam), N = N, noise = String(nameof(typeof(noise))), R = R,
                     max_abs_theta_diff = dmax, min_crb_sd = sd_min, max_loglik_diff = llgap,
                     fails_weighted = fw, fails_unweighted = fu,
                     ms_per_fit_weighted = 1000tw / R, ms_per_fit_unweighted = 1000tu / R))
    end
    return DataFrame(rows)
end

# V7. Thread independence: the same scaling cells computed serially and on threads must
# give identical rows (apart from wall-clock columns).
function v7_threads(; family = :tree, N = 12, rs = 1:6)
    noise = Depolarizing()
    cell(r) = begin
        edges, terminals, θ = draw(family, N, r)
        net = network(edges, terminals, θ, noise)
        _scaling_cell(family, N, r, noise, "Depolarizing", :A, net, terminals, θ; M = 20_000, R_mse = 20,
                      design_time_limit = 300.0)
    end
    serial = [cell(r) for r in rs]
    threaded = Vector{Any}(undef, length(rs))
    Threads.@threads for i in eachindex(collect(rs))
        threaded[i] = cell(collect(rs)[i])
    end
    strip(row) = Base.structdiff(row, (design_seconds = 0, mse_seconds = 0, design_cpu_seconds = 0, mse_cpu_seconds = 0))
    Threads.nthreads() > 1 || @warn "V7 needs julia -t >1 to test anything (running with 1 thread)"
    same = all(isequal(strip(serial[i]), strip(threaded[i])) for i in eachindex(serial))
    return DataFrame([(family = String(family), N = N, cells = length(rs), threads = Threads.nthreads(), identical = same)])
end

# V8. Nested random graphs: for each nested family and draw r = 1..10, along the grid:
# edge list and terminal set are prefixes/subsets of the next N's, every graph is
# connected with exactly N edges and V(N) nodes, and θ is nested.
function v8_nested(; rs = 1:10)
    rows = NamedTuple[]
    for fam in NESTED_FAMILIES, r in rs
        grid = sort(N_GRID[fam])
        ok_edges = ok_terms = ok_theta = ok_conn = ok_size = true
        prev = nothing
        for N in grid
            e, t, θ = draw(fam, N, r)
            net = Network(e, t, θ)
            ok_size &= length(e) == N && nnodes(net) == simQNT_V(fam, N) && length(t) == _random_m(fam, N)
            ok_conn &= Graphs.is_connected(net.graph)
            if prev !== nothing
                pe, pt, pθ = prev
                ok_edges &= e[1:length(pe)] == pe
                ok_terms &= issubset(pt, t)
                ok_theta &= θ[1:length(pθ)] == pθ
            end
            prev = (e, t, θ)
        end
        push!(rows, (family = String(fam), r = r, nested_edges = ok_edges, nested_terminals = ok_terms,
                     nested_theta = ok_theta, connected = ok_conn, sizes = ok_size))
    end
    return DataFrame(rows)
end
simQNT_V(fam, N) = _random_V(fam, N)
import Graphs

# V9. The two simulation backends on the probes that actually occur: for each cell, the
# A-optimal design's support rows, M shots per row with RegisterBackend and with
# PauliFrameBackend; z-score of each against the exact P0 = (1 + Q)/2, and the speed-up.
function v9_backends(; cells = [(:star, 8, Depolarizing()), (:dumbbell, 9, BitFlip()), (:tree, 16, Depolarizing()),
                                (:tree, 16, BitFlip()), (:path, 15, Depolarizing()), (:random_sparse, 16, Depolarizing())],
                      M = 200_000)
    rows = NamedTuple[]
    for (fam, N, noise) in cells
        edges, terminals, θ = draw(fam, N, 1)
        net = Network(edges, terminals, θ; noise)
        d = optimal_design(net; criterion = :A)
        q = shrink.(Ref(noise), θ)
        simulate(net, d.X[d.support[1], :], 100; backend = PauliFrameBackend())       # compile
        for k in d.support
            n = d.X[k, :]
            P0 = (1 + bloch_length(n, q)) / 2
            w = compile(net, n)
            seed = hash((fam, N, k, :v9)) % UInt32
            tr_ = @elapsed zr = simulate(net, w, M; rng = Xoshiro(seed))
            tp = @elapsed zp = simulate(net, w, M; rng = Xoshiro(seed), backend = PauliFrameBackend())
            zsc(z) = (z / M - P0) / sqrt(P0 * (1 - P0) / M)
            push!(rows, (family = String(fam), N = N, noise = String(nameof(typeof(noise))), probe = k,
                         hops = length(w.hops), shielded = count(h -> h.shielded, w.hops), P0 = P0,
                         z_register = zsc(zr), z_pauliframe = zsc(zp),
                         us_per_shot_register = 1e6tr_ / M, us_per_shot_pauliframe = 1e6tp / M, speedup = tr_ / tp))
        end
    end
    return DataFrame(rows)
end

# V10. Pricing completeness on the scaling cells themselves (depolarizing, EulerTrail).
# (a) every cell whose draw is bit-identical in v0.3 (star, dumbbell, tree, path): the
#     v0.4 design must be no worse than v0.3's (the CSV in results/v0.3);
# (b) every cell with N <= 6: Kiefer-Wolfowitz efficiency against EVERY feasible route
#     in the box {0..cap}^N, cap = 12 (N <= 4) or 9 (N = 5, 6).
function v10_pricing()
    old = CSV.read(joinpath(V03, "scaling.csv"), DataFrame)
    old = old[(old.noise .== "Depolarizing") .& in.(old.status, Ref(("optimal", "optimal_inaccurate"))), :]
    rows = NamedTuple[]
    for row in eachrow(old)
        fam = Symbol(row.family)
        fam in (:star, :dumbbell, :tree, :path) || continue
        crit = Symbol(row.criterion)
        edges, terminals, θ = draw(fam, row.N, row.r)
        net = Network(edges, terminals, θ; noise = Depolarizing())
        d = optimal_design(net; criterion = crit)
        v = crit == :A ? a_value(d, net.noise) : d_value(d, net.noise)
        box_eff = NaN
        if row.N <= 6
            box = _feasible_box(net, row.N <= 4 ? 12 : 9)
            box_eff = certify(d; X_scan = box).efficiency_bound
        end
        push!(rows, (family = row.family, N = row.N, r = row.r, criterion = row.criterion,
                     v04_value = v, v03_value = row.value, rel_change = (v - row.value) / abs(row.value),
                     box_eff = box_eff))
    end
    return DataFrame(rows)
end

function validate_all(; dir = VDIR)
    mkpath(dir)
    LinearAlgebra.BLAS.set_num_threads(1)
    w(name, df) = (CSV.write(joinpath(dir, name), df); println("wrote ", name); show(stdout, df; allcols = true, allrows = true); println())
    w("V8_nested.csv", v8_nested())
    w("V7_threads.csv", v7_threads())
    w("V3_wishart.csv", v3_wishart())
    w("V4_mse_interval.csv", v4_mse_interval())
    vw, vm = v5_numerics()
    w("V5a_weights.csv", vw)
    w("V5b_inverse.csv", vm)
    w("V1_fixture_box.csv", v1_fixture_box())
    w("V6_estimator.csv", v6_estimator())
    w("V2_solver.csv", v2_solver())
    w("V9_backends.csv", v9_backends())
    w("V10_pricing.csv", v10_pricing())
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    validate_all()
end
