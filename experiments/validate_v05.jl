# Validation of the v0.5 changes (PLAN_v0.5.md, section 1, step 5).
#
#   julia --project=experiments --threads=4 experiments/validate_v05.jl
#
# Writes results/validation_v05/*.csv. Every row carries the expected value, the measured
# value, the tolerance and whether it passed, so the owner can check it by eye. Each
# section is independent and added by the phase that needs it (C1 in Phase 1, V-S1..V-S3
# in Phase 7, ...). Nothing here is used by the Exp 0-11 pipeline. The v0.4 baseline is
# read from results/v0.4/ (the CSVs as they were before Phase 1 reran anything).

using simQNT
using Random
using Statistics
using LinearAlgebra
using Printf
using CSV
using DataFrames
include("run_scaling.jl")     # common.jl + _scaling_cell
include("naive_designs.jl")
include("multicast_star.jl")

const VDIR = joinpath(@__DIR__, "results", "validation_v05")
const V04 = joinpath(@__DIR__, "results", "v0.4")

# One validation row. `tol` is absolute unless `relative = true`.
function check_row(id, quantity, expected, measured, tol; relative = false)
    err = abs(measured - expected) / (relative ? abs(expected) : 1)
    return (id = id, quantity = quantity, expected = expected, measured = measured,
            tolerance = tol, relative = relative, error = err, pass = err <= tol)
end

# C1 (Phase 1): which prune policy. For every cell, the design is solved once at the v0.4 draw and
# pruned under each candidate; `ratio` = (bound of the M-shot protocol) / (relaxed bound of the unpruned
# design), 1 = pruning and rounding lose nothing. Candidates: the v0.4 tol = 1e-4; tol = 1e-5 and 1e-6;
# and the shot-budget rule tol = 1/(2M), i.e. keep every weight that proportional rounding would give a shot.
# Nothing here changes a result: it only measures. `Nmax` caps the non-path families (path: every N).
function c1_prune_policy(; M = 20_000, Nmax = 24, tols = (1e-4, 1e-5, 0.5 / 20_000, 1e-6))
    cells = [(fam, N, r, noise, crit) for fam in FAMILIES for N in sort(N_GRID[fam]) if (fam == :path || N <= Nmax)
             for r in 1:10 for noise in (BitFlip(), Depolarizing()) for crit in (:A, :D)]
    rows = Vector{Any}(undef, length(cells))
    Threads.@threads :dynamic for k in eachindex(cells)
        fam, N, r, noise, crit = cells[k]
        edges, terminals, θ = draw(fam, N, r)
        net = network(edges, terminals, θ, noise)
        d = optimal_design(net; criterion = crit)
        val = crit == :A ? a_value(d, noise) : d_value(d, noise)
        out = NamedTuple[]
        for tol in tols
            X, counts = protocol_matrix(prune(d; tol), M)
            crb = crit == :A ? a_crb(net, X, counts) : d_crb(net, X, counts)
            push!(out, (family = String(fam), N = N, r = r, noise = String(_noise_tag(noise)), criterion = String(crit),
                        tol = tol, support = size(X, 1), ratio = crb * M / val))
        end
        rows[k] = out
    end
    return DataFrame(reduce(vcat, rows))
end

# C1 / C2 / A1 (Phase 1): every cell of the rerun scaling grid against the v0.4 CSV. Per cell: v0.4 and v0.5 `value`,
# `crb_a`, `crb_d`, `mse_total`, `support_size`, their relative changes, and the rounding efficiency
# `value / (M * crb)` (A rows: crb_a, D rows: crb_d) of both. Plus `exp4_slopes.csv` old vs new.
_rel(new, old) = (new - old) / abs(old)
function c1_vs_v04(; new_path = joinpath(@__DIR__, "results", "scaling.csv"))
    old = CSV.read(joinpath(V04, "scaling.csv"), DataFrame)
    new = CSV.read(new_path, DataFrame)
    key = [:family, :N, :r, :noise, :criterion]
    j = innerjoin(old, new; on = key, renamecols = "_v04" => "_v05")
    rows = map(eachrow(j)) do c
        crb4 = c.criterion == "A" ? c.crb_a_v04 : c.crb_d_v04
        crb5 = c.criterion == "A" ? c.crb_a_v05 : c.crb_d_v05
        (family = c.family, N = c.N, r = c.r, noise = c.noise, criterion = c.criterion,
         status_v04 = c.status_v04, status_v05 = c.status_v05,
         value_v04 = c.value_v04, value_v05 = c.value_v05, d_value = _rel(c.value_v05, c.value_v04),
         crb_v04 = crb4, crb_v05 = crb5, d_crb = _rel(crb5, crb4),
         crb_a_v04 = c.crb_a_v04, crb_a_v05 = c.crb_a_v05, d_crb_a = _rel(c.crb_a_v05, c.crb_a_v04),
         mse_total_v04 = c.mse_total_v04, mse_total_v05 = c.mse_total_v05, d_mse_total = _rel(c.mse_total_v05, c.mse_total_v04),
         support_v04 = c.support_size_v04, support_v05 = c.support_size_v05,
         round_eff_v04 = c.value_v04 / (c.M_v04 * crb4), round_eff_v05 = c.value_v05 / (c.M_v05 * crb5),
         rounds = c.rounds_v05, hit_cap = c.hit_cap_v05)
    end
    return DataFrame(rows)
end

function c1_slopes()
    old = CSV.read(joinpath(V04, "exp4_slopes.csv"), DataFrame)
    new = CSV.read(joinpath(@__DIR__, "results", "exp4_slopes.csv"), DataFrame)
    j = innerjoin(old, new; on = [:family, :noise], renamecols = "_v04" => "_v05")
    j.d_slope_crb = j.slope_crb_v05 .- j.slope_crb_v04
    j.d_slope_emp = j.slope_emp_v05 .- j.slope_emp_v04
    return j
end

# Exp 6 (Phase 2): Corollary 2 on every cell that solved. Euler A value >= shield A value on the same draw
# (bit flip, same theta), and where each line stops. `pass` = value_euler >= value_shield * (1 - 1e-8): the
# shield design is closed form and the Euler one is solved to a relative gap of 1e-9.
function exp6_corollary(; euler_path = joinpath(@__DIR__, "results", "scaling_bitflip_euler.csv"),
                          shield_path = joinpath(@__DIR__, "results", "scaling.csv"))
    e = CSV.read(euler_path, DataFrame)
    s = CSV.read(shield_path, DataFrame)
    s = s[(s.noise .== "BitFlip") .& (s.criterion .== "A"), :]
    j = innerjoin(e, s; on = [:family, :N, :r], renamecols = "_euler" => "_shield")
    return DataFrame(family = j.family, N = j.N, r = j.r, status = j.status_euler, rounds = j.rounds_euler,
                     hit_cap = j.hit_cap_euler, value_shield = j.value_shield, value_euler = j.value_euler,
                     gain = j.value_euler ./ j.value_shield,
                     pass = ifelse.(j.status_euler .== "optimal", j.value_euler .>= j.value_shield .* (1 - 1e-8), missing))
end

function exp6_line_ends(; euler_path = joinpath(@__DIR__, "results", "scaling_bitflip_euler.csv"))
    e = CSV.read(euler_path, DataFrame)
    return combine(groupby(e, :family), :N => maximum => :N_max_attempted,
                   :status => (s -> join(sort(unique(s)), "/")) => :statuses,
                   [:N, :status] => ((n, s) -> maximum(n[s .== "optimal"]; init = 0)) => :N_max_solved,
                   :design_cpu_seconds => maximum => :max_design_cpu_s, :rounds => maximum => :max_rounds)
end

# Exp 5 (Phase 3), three checks, each saved with expected / measured / tolerance.
#  (a) the new constructors reproduce Exp 0's seed_uniform row: Exp 0's dumbbell(3,3), theta = range(0.05, 0.3, 7),
#      M = 20 000; the ratio crb_a(seed_uniform) / crb_a(A-optimal) from `exp0_mse_vs_criterion.csv` (1.775 bit flip,
#      1.284 depolarizing; the plan predicts 1.78 and 1.28) against the same ratio from `naive_designs`. Exp 0's
#      optimum is the SDP on a candidate set and ours is the closed form / column generation, so rtol is 1e-3
#      (both rounded protocols are at least 0.9999 efficient, so the ratios agree to ~2e-4).
#  (b) single_pass / optimal on a common theta under the shield, star(4): expected H(2 n* l) / H(2 l) from
#      the closed form of the derivation, n* the integer optimum of R6 (theta 0.05 -> 8, 0.01 -> 39, 0.001 -> 398);
#      reported next to 0.162 / theta.
#  (c) every row of exp5_gain.csv: crb_a_ratio >= 1 - 1e-3 (both protocols are rounded; rounding costs at most 1e-4).
function e5_vs_exp0(; M = 20_000)
    old = CSV.read(joinpath(@__DIR__, "results", "exp0_mse_vs_criterion.csv"), DataFrame)
    edges, terminals = dumbbell(3, 3)
    θ = collect(range(0.05, 0.3, length = 7))
    rows = NamedTuple[]
    for noise in (BitFlip(), Depolarizing())
        tag = String(_noise_tag(noise))
        net = network(edges, terminals, θ, noise)
        opt = optimal_design(net; criterion = :A)
        ds = Dict(naive_designs(net, opt))
        function protocol_crb(d)
            Xp, cp = protocol_matrix(prune(d), M)
            return a_crb(net, Xp, cp)
        end
        ratio = protocol_crb(ds["seed_uniform"]) / protocol_crb(opt)
        o = old[old.noise .== tag, :]
        expected = o[o.design .== "seed_uniform", :crb_a][1] / o[o.design .== "A_opt", :crb_a][1]
        push!(rows, check_row("E5a", "dumbbell(3,3) $tag crb_a seed_uniform / optimal", expected, ratio, 1e-3; relative = true))
    end
    return DataFrame(rows)
end

function e5_common_theta()
    H(u) = u^2 / expm1(u)
    rows = NamedTuple[]
    for (θ, nstar) in ((0.05, 8), (0.01, 39), (0.001, 398)), N in (4, 16)
        edges, terminals = star(N)
        net = network(edges, terminals, fill(θ, N), BitFlip())
        q = shrink.(Ref(BitFlip()), fill(θ, N))
        opt = closed_form_design(q)
        d = Dict(naive_designs(net, opt))
        ℓ = -log(1 - 2θ)
        measured = simQNT.criterion_value(:A, info_matrix(d["single_pass"])) / opt.value
        push!(rows, check_row("E5b", "star($N) theta=$θ single_pass / optimal (n* = $nstar), vs H(2 n* l) / H(2 l)",
                              H(2 * nstar * ℓ) / H(2ℓ), measured, 1e-9; relative = true))
        push!(rows, (check_row("E5b", "star($N) theta=$θ single_pass / optimal vs 0.162 / theta (asymptote, informational)",
                               0.162 / θ, measured, 0.06; relative = true)))
    end
    return DataFrame(rows)
end

function e5_rows(; path = joinpath(@__DIR__, "results", "exp5_gain.csv"))
    d = CSV.read(path, DataFrame)
    g = d[(d.design .!= "optimal") .& .!ismissing.(d.crb_a_ratio) .& isfinite.(d.crb_a_ratio), :]
    s = combine(groupby(g, [:routing, :theta_range, :design]), :crb_a_ratio => minimum => :min_crb_a_ratio,
                :crb_a_ratio => median => :median_crb_a_ratio, :crb_a_ratio => maximum => :max_crb_a_ratio, nrow => :n_rows)
    s.pass = s.min_crb_a_ratio .>= 1 - 1e-3
    return s
end

# Exp 7 (Phase 5). Pass condition: under the shield with A-optimal weights, 1/eta <= Proposition 6's bound computed from
# the row's own rho and kappa, on EVERY row. Also: the delta = 0 row has eta = 1 (it defines Phi*), and efficiencies never
# exceed 1 under the shield (the closed form is the exact optimum there).
function e7_check(; path = joinpath(@__DIR__, "results", "exp7_robustness.csv"))
    d = CSV.read(path, DataFrame)
    ok = d[d.status .∈ Ref(("closed_form", "optimal", "optimal_inaccurate")), :]
    sh = ok[ok.routing .== "HadamardShield", :]
    rows = [check_row("E7a", "shield rows: 1/eta <= Proposition 6 bound ($(nrow(sh)) rows; tolerance is the 1e-9 slack in the runner)",
                      0.0, Float64(count(.!sh.bound_pass)), 0.0),
            check_row("E7b", "shield rows: max eta (<= 1)", 1.0, maximum(sh.eta), 1e-9),
            check_row("E7c", "delta = 0 rows: min eta", 1.0, minimum(ok[(ok.kind .== "common") .& (ok.param .== 0.0), :eta]), 1e-12),
            check_row("E7d", "delta = 0 rows: max eta", 1.0, maximum(ok[(ok.kind .== "common") .& (ok.param .== 0.0), :eta]), 1e-12)]
    return DataFrame(rows)
end

function e7_summary(; path = joinpath(@__DIR__, "results", "exp7_robustness.csv"))
    d = CSV.read(path, DataFrame)
    ok = d[d.status .∈ Ref(("closed_form", "optimal", "optimal_inaccurate")), :]
    s = combine(groupby(ok, [:family, :N, :noise, :kind, :param]), :eta => mean => :eta_mean, :eta => minimum => :eta_min,
                :clip_events => sum => :clip_events, nrow => :n)
    s.margin_min = [begin
        sub = ok[(ok.family .== r.family) .& (ok.N .== r.N) .& (ok.noise .== r.noise) .& (ok.kind .== r.kind) .& (ok.param .== r.param) .& .!isnan.(ok.bound), :]
        isempty(sub) ? NaN : minimum(sub.bound .* sub.eta)
    end for r in eachrow(s)]
    return s
end

# Exp 7b. (1) the proposition's bound over (1 - f) on every shielded run, (2) eta >= (1 - f) eta_design on every run
# (information adds; exact up to floating point), (3) per family / noise / N / T: the smallest first-stage fraction whose
# MSE is within 2 standard errors of the oracle's, and the MSEs of nominal and uninformed relative to the oracle.
function e7b_check(; path = joinpath(@__DIR__, "results", "exp7b_two_stage.csv"))
    d = CSV.read(path, DataFrame)
    rows = NamedTuple[]
    for proto in ("two_stage", "two_stage_isolated")
        ts = d[d.protocol .== proto, :]
        isempty(ts) && continue
        sh = ts[ts.routing .== "HadamardShield", :]
        push!(rows, check_row("E7b-a/$proto", "shield runs: bound_pass failures ($(nrow(sh)) runs; margin >= 1 - 1e-3)", 0.0, Float64(count(.!sh.bound_pass)), 0.0))
        push!(rows, check_lower("E7b-b/$proto", "shield runs: min bound margin (must be >= 1; slack = rounding of the second stage)", 1.0, minimum(sh.bound_margin), 1e-3))
        push!(rows, check_row("E7b-c/$proto", "all runs: violations of eta >= (1 - f) eta_design",
                              0.0, Float64(count(ts.eta .< (1 .- ts.f) .* ts.eta_design .* (1 - 1e-12))), 0.0))
    end
    return DataFrame(rows)
end

# Per family / noise / N / T: for the plan's two-stage protocol and the shield-aware `two_stage_isolated`, the smallest
# first-stage fraction whose MSE is within `nsigma` standard errors of the oracle's, and the MSE ratios to the oracle at
# f = 0.02 and f = 0.2; plus the ratios of nominal and uninformed (both first stages).
function e7b_summary(; path = joinpath(@__DIR__, "results", "exp7b_two_stage.csv"), nsigma = 2.0)
    d = CSV.read(path, DataFrame)
    n_failed = hasproperty(d, :status) ? count(coalesce.(d.status, "ok") .== "failed") : 0        # plug-in designs that could not be solved
    n_failed > 0 && println("e7b_summary: ", n_failed, " failed two-stage runs (no estimate) are excluded")
    d = d[isfinite.(d.mse_total), :]
    out = NamedTuple[]
    for g in groupby(d, [:family, :N, :noise, :routing, :T])
        stat(sub) = (m = mean(sub.mse_total), se = std(sub.mse_total) / sqrt(nrow(sub)), n = nrow(sub))
        orc = stat(g[g.protocol .== "oracle", :])
        within(s) = abs(s.m - orc.m) <= nsigma * sqrt(s.se^2 + orc.se^2)
        row = (family = g.family[1], N = g.N[1], noise = g.noise[1], routing = g.routing[1], T = g.T[1], n_runs = orc.n, oracle_mse = orc.m,
               ratio_nominal = stat(g[g.protocol .== "nominal", :]).m / orc.m, ratio_uninformed = stat(g[g.protocol .== "uninformed", :]).m / orc.m)
        for (proto, tag) in (("two_stage", "plan"), ("two_stage_isolated", "isolated"))
            sub = g[g.protocol .== proto, :]
            fs = sort(unique(sub.f))
            if isempty(fs)
                row = merge(row, NamedTuple{(Symbol("smallest_f_within_", tag), Symbol("ratio_f002_", tag), Symbol("ratio_f020_", tag), Symbol("clip_per_run_", tag))}((NaN, NaN, NaN, NaN)))
                continue
            end
            ratios = Dict(f => stat(sub[sub.f .== f, :]) for f in fs)
            k = findfirst(f -> within(ratios[f]), fs)
            row = merge(row, NamedTuple{(Symbol("smallest_f_within_", tag), Symbol("ratio_f002_", tag), Symbol("ratio_f020_", tag), Symbol("clip_per_run_", tag))}(
                (k === nothing ? NaN : fs[k], ratios[fs[1]].m / orc.m, ratios[fs[end]].m / orc.m, mean(sub.clip_events))))
        end
        push!(out, row)
    end
    return DataFrame(out)
end

# Exp 9 / Exp 10 (Phase 4).
#  (a) every simulated P0 agrees with (1 + q^n)/2: |z| < 4.5 (repo convention) and the share inside the 95% Wilson interval;
#  (b) the distance of the prediction from 0.7254 at theta = 0.05, 0.01, 0.001 (it must shrink);
#  (c) the budget: bit-flip M_req / N of the Exp 9 star/tree cells at theta ~ U(0.05, 0.3), against R16 of the plan
#      (star 64: 1088, tree 64: 1078, rel 1e-3) and the formula's 1074.
function e9_check(; constants = joinpath(@__DIR__, "results", "exp9_constants.csv"), noise = joinpath(@__DIR__, "results", "exp9_noise.csv"))
    c = CSV.read(constants, DataFrame)
    rows = [check_row("E9a", "simulated P0 vs (1 + q^n)/2: max |z| over $(nrow(c)) points (< 4.5)", 0.0, maximum(abs.(c.z)), 4.5),
            check_row("E9a'", "points outside their 95% Wilson interval (expect ~5% by chance)", 0.0, Float64(count(.!c.in_ci)), 0.1 * nrow(c))]
    for nz in ("BitFlip", "Depolarizing"), θ in (0.05, 0.01, 0.001)
        r = c[(c.noise .== nz) .& (c.theta .== θ), :]
        push!(rows, check_row("E9b", "$nz theta=$θ: |(1 + q^n)/2 - 0.7254| (informational, must be < 0.011)", 0.0, abs(r.dist_pred[1]), 0.011))
    end
    nz = CSV.read(noise, DataFrame)
    std = nz[(nz.noise .== "BitFlip") .& (nz.theta_range .== "0.05-0.3"), :]
    for (fam, N, want) in (("star", 64, 1088.0), ("tree", 64, 1078.0))
        r = std[(std.family .== fam) .& (std.N .== N), :]
        isempty(r) || push!(rows, check_row("E9c", "bit flip $fam N=$N M_req/N at eps = 0.01 vs R16", want, r.M_req_abs_per_N[1], 1e-3; relative = true))
    end
    push!(rows, check_row("E9c", "formula N (mean q l)^2 / (c H eps^2) at U(0.05, 0.3), per N (paper: 1074)", 1074.0,
                          mean(std.M_pred_abs ./ std.N), 0.05; relative = true))
    return DataFrame(rows)
end

# Exp 10: per cell and budget, the mean MSE / CRB over the draws (and std), the boundary fraction, and for each cell the
# smallest M at which the largest per-channel CRB standard deviation is below the width 0.25 of the theta range, with the
# boundary fraction there.
function e10_summary(; path = joinpath(@__DIR__, "results", "exp10_budget.csv"))
    d = CSV.read(path, DataFrame)
    d = d[(d.status .∈ Ref(("optimal", "optimal_inaccurate"))) .& isfinite.(d.mse_over_crb), :]
    s = combine(groupby(d, [:family, :N, :M]), :mse_over_crb => mean => :ratio_mean, :mse_over_crb => median => :ratio_median,
                :mse_over_crb => minimum => :ratio_min, :mse_over_crb => maximum => :ratio_max, :boundary_frac => mean => :boundary_mean,
                :chan_sd_max => median => :chan_sd_max_median, nrow => :n_draws)
    s.sd_below_range = s.chan_sd_max_median .< 0.25
    return s
end

# Exp 11 (Phase 9a): the Julia bounds at R1's theta (star(8), theta = range(0.05, 0.3, 8), bit flip) against the independent Python
# preview QNT_paper/verification/multicast_preview.py (functions `unicast` and `ri_opal`, evaluated on this theta and printed to
# 10 digits), and the plan's R3a-R3c. Per-state values; channel uses of unicast are the walk lengths of `compile` (shielded hops
# included) against the preview's n + (n mod 2).
function e11_check()
    θ = collect(range(0.05, 0.3, length = 8))
    rows = NamedTuple[]
    u = unicast_row(θ); u1 = unicast_row(θ, 1); u2 = unicast_row(θ, 2)
    for (id, quantity, want, got) in (
            ("E11a", "unicast (n*) tr F^-1 per shot", 6.7156036916, u.A), ("E11a", "unicast (n*) channel uses per shot", 2.6247943157, u.uses),
            ("E11a", "unicast n = 1 tr F^-1", 8.4222469119, u1.A), ("E11a", "unicast n = 1 channel uses", 2.0, u1.uses),
            ("E11a", "unicast n = 2 tr F^-1", 8.5588263218, u2.A), ("E11a", "unicast n = 2 channel uses", 2.0, u2.uses),
            ("E11b", "IE + GHZ tr F^-1 (R3a)", 1.1014285714, tr_inv(protocol_fisher(:IE, θ))),
            ("E11b", "RI, Wang A-optimal roots, tr F^-1 (R3b)", 1.2072284917, tr_inv(protocol_fisher(:RI_Aopt, θ))),
            ("E11b", "RI, uniform roots, tr F^-1 (R3c)", 1.2587755102, tr_inv(protocol_fisher(:RI_uniform, θ))))
        push!(rows, check_row(id, quantity, want, got, 1e-9; relative = true))
    end
    return DataFrame(rows)
end

# A7: experiments/paper_numbers.jl, run on the v0.4 CSVs, must reproduce five numbers that are already in the paper
# (version2/results/): the budget prefactor 1074 (eq:mreq), the star's A-value slope 2.00 and budget slope 1.00, the tree's
# routing factor 2.08 and the bit-flip MSE/CRB range 0.92 to 1.09. The comparison is on the paper's printed digits.
function a7_check()
    include(joinpath(@__DIR__, "paper_numbers.jl"))
    nums = Dict(Base.invokelatest(scaling_numbers, joinpath(V04, "scaling.csv")))
    rows = [check_row("A7", "budget prefactor N (mean q l)^2 / (c H eps^2) per channel (paper: 1074)", 1074.0, nums["budgetPrefactorFormula"], 0.5),
            check_row("A7", "star, bit flip, A-value log-log slope (paper: 2.00)", 2.00, nums["slopeABitflipStar"], 0.005),
            check_row("A7", "star, bit flip, budget log-log slope (paper: 1.00)", 1.00, nums["budgetSlopeBitflipStar"], 0.005),
            check_row("A7", "tree N = 64 routing factor (paper prints 2.08)", 2.08, nums["routingFactorTree"], 0.005),
            # the exact value is 2.0749: the verification script printed 2.075 (3 decimals) and the paper rounded that again
            check_row("A7", "tree N = 64 routing factor rounded to 2 decimals (the paper's 2.08 is a double rounding of 2.0749)", 2.07, round(nums["routingFactorTree"], digits = 2), 1e-12),
            check_row("A7", "bit flip MSE/CRB, smallest ratio over all A and D cells (paper: 0.92)", 0.92, nums["mseOverCrbBitflipMin"], 0.005),
            check_row("A7", "bit flip MSE/CRB, largest ratio over all A and D cells (paper: 1.09)", 1.09, nums["mseOverCrbBitflipMax"], 0.005)]
    return DataFrame(rows)
end

# One-sided variant of `check_row`: passes when `measured >= bound - slack` (e.g. a bound margin that must be >= 1).
check_lower(id, quantity, bound, measured, slack) =
    (id = id, quantity = quantity, expected = bound, measured = measured, tolerance = slack, relative = false,
     error = max(bound - measured, 0.0), pass = measured >= bound - slack)

function validate_all(; dir = VDIR)
    mkpath(dir)
    LinearAlgebra.BLAS.set_num_threads(1)
    w(name, df) = (CSV.write(joinpath(dir, name), df); println("wrote ", name))
    w("C1_vs_v04.csv", c1_vs_v04())
    w("C1_slopes.csv", c1_slopes())
    w("E5a_vs_exp0.csv", e5_vs_exp0())
    w("E5b_common_theta.csv", e5_common_theta())
    w("E11_check.csv", e11_check())
    w("A7_check.csv", Base.invokelatest(a7_check))
    isfile(joinpath(@__DIR__, "results", "exp9_constants.csv")) && isfile(joinpath(@__DIR__, "results", "exp9_noise.csv")) && w("E9_check.csv", e9_check())
    isfile(joinpath(@__DIR__, "results", "exp10_budget.csv")) && w("E10_summary.csv", e10_summary())
    isfile(joinpath(@__DIR__, "results", "exp7_robustness.csv")) && (w("E7_check.csv", e7_check()); w("E7_summary.csv", e7_summary()))
    isfile(joinpath(@__DIR__, "results", "exp7b_two_stage.csv")) && (w("E7b_check.csv", e7b_check()); w("E7b_summary.csv", e7b_summary()))
    isfile(joinpath(@__DIR__, "results", "exp5_gain.csv")) && w("E5c_ratio_check.csv", e5_rows())
    isfile(joinpath(@__DIR__, "results", "scaling_bitflip_euler.csv")) && (w("E6_corollary.csv", exp6_corollary()); w("E6_line_ends.csv", exp6_line_ends()))
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    validate_all()
end
