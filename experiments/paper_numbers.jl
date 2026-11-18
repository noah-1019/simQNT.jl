# Every number and table body that goes into the paper is written here, from the result CSVs; no number is typed by hand and a
# rerun cannot leave a stale value behind (PLAN_v0.5 A7).
#
#   julia --project=experiments experiments/paper_numbers.jl
#
# Writes results/paper/numbers.tex (one \newcommand per number, named after what it is, letters only), one .tex file per table
# body, and changed_vs_v04.csv: every number of the scaling experiments (Exps 1-4) that differs from the same number computed
# from results/v0.4/, with the old and new values. The script never solves an SDP, runs column generation or simulates anything:
# it reads CSVs and evaluates closed forms (`closed_form_design`, a formula) on the v0.4 draws.

using CSV, DataFrames, Statistics, Printf, LinearAlgebra
isdefined(@__MODULE__, :draw) || include(joinpath(@__DIR__, "common.jl"))      # draw(...), closed forms via simQNT

const PN_RESULTS = joinpath(@__DIR__, "results")
const PN_FAMILIES = (:star, :dumbbell, :random_sparse, :random_dense, :tree, :path)
const PN_OK = ("closed_form", "optimal", "optimal_inaccurate")
const PN_EPS = 0.01
const PN_USTAR = 1.5936242600400400

# --- naming and formatting ----------------------------------------------------------------------------------
_cap(s) = uppercase(first(s)) * s[2:end]
_camel(x) = join(_cap.(split(replace(String(x), r"[^A-Za-z]" => "_"), "_"; keepempty = false)))
_noise(n) = n == "BitFlip" ? "Bitflip" : "Depol"
_slope(x, y) = (lx = log.(Float64.(x)); ly = log.(Float64.(y)); cov(lx, ly) / var(lx))
_hat(v) = isempty(v) ? NaN : mean(v)

fmt(x::Real; d = 2) = isnan(x) ? "---" : abs(x) >= 1e4 || (x != 0 && abs(x) < 1e-3) ?
    (m = x / 10.0^floor(Int, log10(abs(x))); e = floor(Int, log10(abs(x)));
     @sprintf("\\ensuremath{%.*f\\times10^{%d}}", d - 1, m, e)) : @sprintf("%.*f", d, x)

# a list of (name, value, digits) with an insertion-ordered registry
mutable struct Numbers
    items::Vector{Tuple{String,Float64,Int}}
end
Numbers() = Numbers(Tuple{String,Float64,Int}[])
add!(n::Numbers, name::AbstractString, value::Real; d::Int = 2) = (push!(n.items, (String(name), Float64(value), d)); n)
Base.Dict(n::Numbers) = Dict(name => v for (name, v, _) in n.items)

# --- Exps 1-4: everything that is also in v0.4 (these feed the changed-versus-v0.4 report and the A7 acceptance test) -------
"""
    scaling_numbers(path) -> Vector{Pair{String,Float64}}

The numbers of the scaling experiments recomputed from a `scaling.csv`: log-log slopes of the A and D values and of the budget,
the depolarizing / bit-flip ratio at the largest N split into noise and routing factors, the budget per channel, the
MSE / CRB ranges, and the rounding efficiency. Works on `results/scaling.csv` and on `results/v0.4/scaling.csv` alike.
"""
scaling_numbers(path::AbstractString) = scaling_numbers(CSV.read(path, DataFrame))
function scaling_numbers(d::DataFrame)
    d = d[d.status .∈ Ref(PN_OK), :]
    n = Numbers()
    cell(f, noise, c, N) = d[(d.family .== String(f)) .& (d.noise .== noise) .& (d.criterion .== c) .& (d.N .== N), :]
    Ns(f, noise, c) = sort(unique(d[(d.family .== String(f)) .& (d.noise .== noise) .& (d.criterion .== c), :N]))
    for noise in ("BitFlip", "Depolarizing"), f in PN_FAMILIES
        for c in ("A", "D")
            ns = Ns(f, noise, c)
            length(ns) >= 2 || continue
            add!(n, "slope" * c * _noise(noise) * _camel(f), _slope(ns, [mean(cell(f, noise, c, N).value) for N in ns]))
        end
        ns = Ns(f, noise, "A")
        length(ns) >= 2 && add!(n, "budgetSlope" * _noise(noise) * _camel(f),
                                _slope(ns, [mean(cell(f, noise, "A", N).value) / (N * PN_EPS^2) for N in ns]))
    end
    # depolarizing / bit flip at the largest N: total = noise x routing (noise: the closed form with depolarizing q, a lower
    # bound on every Euler design; routing: Euler design over that closed form)
    c_dep = fisher_scale(Depolarizing())
    for f in PN_FAMILIES
        N = maximum(Ns(f, "BitFlip", "A"))
        vb, vd, vu = Float64[], Float64[], Float64[]
        for r in 1:10
            sb = cell(f, "BitFlip", "A", N); sb = sb[sb.r .== r, :]
            sd = cell(f, "Depolarizing", "A", N); sd = sd[sd.r .== r, :]
            (isempty(sb) || isempty(sd)) && continue
            _, _, θ = draw(f, N, r)
            push!(vb, sb.value[1]); push!(vd, sd.value[1])
            push!(vu, closed_form_design(shrink.(Ref(Depolarizing()), θ); criterion = :A).value / c_dep)
        end
        isempty(vb) && continue
        add!(n, "ratioA" * _camel(f), mean(vd) / mean(vb)); add!(n, "noiseFactor" * _camel(f), mean(vu) / mean(vb))
        add!(n, "routingFactor" * _camel(f), mean(vd) / mean(vu))
    end
    # the budget formula (eq:mreq) at theta ~ U(0.05, 0.3), bit flip, and the measured budget per channel at the largest N
    K = 200_000
    θs = 0.05 .+ 0.25 .* ((1:K) .- 0.5) ./ K
    qℓ = (1 .- 2 .* θs) .* (-log.(1 .- 2 .* θs))
    Hs = PN_USTAR^2 / expm1(PN_USTAR)
    add!(n, "budgetPrefactorFormula", mean(qℓ)^2 / (Hs * PN_EPS^2); d = 0)
    per = [mean(cell(f, "BitFlip", "A", maximum(Ns(f, "BitFlip", "A"))).value) / (maximum(Ns(f, "BitFlip", "A")) * PN_EPS)^2 for f in PN_FAMILIES]
    add!(n, "budgetPerChannelMin", minimum(per); d = 0); add!(n, "budgetPerChannelMax", maximum(per); d = 0)
    # MSE / CRB (bit flip): A by the mean of mse_total / crb_a over the draws, D by the geometric mean of gen_var / crb_d
    ratios = Float64[]
    for f in PN_FAMILIES, c in ("A", "D"), N in Ns(f, "BitFlip", c)
        s = cell(f, "BitFlip", c, N)
        push!(ratios, c == "A" ? mean(s.mse_total ./ s.crb_a) : exp(mean(log.(s.gen_var ./ s.crb_d))))
    end
    add!(n, "mseOverCrbBitflipMin", minimum(ratios)); add!(n, "mseOverCrbBitflipMax", maximum(ratios))
    for noise in ("BitFlip", "Depolarizing"), c in ("A", "D")
        s = d[(d.noise .== noise) .& (d.criterion .== c), :]
        e = s.value ./ (s.M .* (c == "A" ? s.crb_a : s.crb_d))
        add!(n, "roundingEffMin" * c * _noise(noise), minimum(e); d = 4)
        # support size over N, worst draw, at the largest N of each family and over the whole grid
        add!(n, "supportPerNMax" * c * _noise(noise), maximum(s.support_size ./ s.N); d = 2)
    end
    # MSE / CRB per family and noise model: the range over N of the cell mean (A: mean of mse_total / crb_a; D: geometric mean of
    # gen_var / crb_d), and how many cells have a 95% interval (from the standard errors of the cells) that excludes 1
    for noise in ("BitFlip", "Depolarizing")
        excl = Dict("A" => 0, "D" => 0)
        for c in ("A", "D"), f in PN_FAMILIES
            lo, hi = Inf, -Inf
            for N in Ns(f, noise, c)
                s = cell(f, noise, c, N)
                if c == "A"
                    ρ = s.mse_total ./ s.crb_a; μ = mean(ρ); sem = sqrt(sum((s.mse_total_se ./ s.crb_a) .^ 2)) / nrow(s)
                    excl[c] += abs(μ - 1) > 1.96 * sem
                else
                    k = s.gen_var .> 0; lg = log.(s.gen_var[k] ./ s.crb_d[k]); μ = mean(lg); sem = sqrt(sum(s.logvar_se[k] .^ 2)) / length(lg)
                    excl[c] += abs(μ) > 1.96 * sem
                    μ = exp(μ)
                end
                lo, hi = min(lo, c == "A" ? mean(s.mse_total ./ s.crb_a) : μ), max(hi, c == "A" ? mean(s.mse_total ./ s.crb_a) : μ)
            end
            isfinite(lo) && (add!(n, "mseOverCrb" * c * _noise(noise) * _camel(f) * "Min", lo); add!(n, "mseOverCrb" * c * _noise(noise) * _camel(f) * "Max", hi))
        end
        add!(n, "intervalsExcludingOneA" * _noise(noise), excl["A"]; d = 0); add!(n, "intervalsExcludingOneD" * _noise(noise), excl["D"]; d = 0)
    end
    return [name => v for (name, v, _) in n.items]
end

# --- the new experiments of v0.5 ----------------------------------------------------------------------------------------------
_read(name; dir = PN_RESULTS) = (p = joinpath(dir, name); isfile(p) ? CSV.read(p, DataFrame) : (@warn "missing $p"; nothing))

function new_numbers(dir::AbstractString = PN_RESULTS)
    n = Numbers()
    # Exp 6: what the shield buys
    e = _read("scaling_bitflip_euler.csv"; dir); s = _read("scaling.csv"; dir)
    if e !== nothing && s !== nothing
        s = s[(s.noise .== "BitFlip") .& (s.criterion .== "A"), :]
        j = innerjoin(e[e.status .== "optimal", :], s; on = [:family, :N, :r], renamecols = "_e" => "_s")
        add!(n, "exSixViolations", count(j.value_e .< j.value_s .* (1 - 1e-8)); d = 0)
        add!(n, "exSixTimeouts", count(e.status .== "timeout"); d = 0)
        for f in PN_FAMILIES
            jf = j[j.family .== String(f), :]; isempty(jf) && continue
            N = maximum(jf.N); jn = jf[jf.N .== N, :]
            add!(n, "shieldGain" * _camel(f), mean(jn.value_e) / mean(jn.value_s))
        end
    end
    # Exp 5: gain over naive designs (bound ratio, ratio of means over the draws, at the largest N of each family)
    g = _read("exp5_gain.csv"; dir)
    if g !== nothing
        g = g[(g.status .∈ Ref(("closed_form", "optimal", "optimal_inaccurate", "manual"))) .& isfinite.(g.crb_a), :]
        opt = g[g.design .== "optimal", [:family, :N, :r, :noise, :theta_range, :crb_a]]; rename!(opt, :crb_a => :opt)
        for (rg, tag) in (("0.05-0.3", "Std"), ("0.005-0.03", "Low"), ("0.0005-0.003", "Verylow")), noise in ("BitFlip", "Depolarizing"),
            (design, dn) in (("single_pass", "Singlepass"), ("seed_uniform", "Seeduniform"))
            vals = Float64[]
            for f in PN_FAMILIES
                sub = g[(g.family .== String(f)) .& (g.noise .== noise) .& (g.theta_range .== rg) .& (g.design .== design), :]
                isempty(sub) && continue
                N = maximum(sub.N)
                jj = innerjoin(sub[sub.N .== N, :], opt[(opt.family .== String(f)) .& (opt.N .== N), :]; on = [:family, :N, :r, :noise, :theta_range])
                isempty(jj) || push!(vals, mean(jj.crb_a) / mean(jj.opt))
            end
            isempty(vals) && continue
            add!(n, "gain" * dn * _noise(noise) * tag * "Min", minimum(vals); d = 1); add!(n, "gain" * dn * _noise(noise) * tag * "Max", maximum(vals); d = 1)
        end
        add!(n, "exFiveMinBoundRatio", minimum(g[g.design .!= "optimal", :crb_a_ratio]); d = 5)
    end
    # Exp 7: robustness (mean efficiency over all cells and draws at each design point)
    r = _read("exp7_robustness.csv"; dir)
    if r !== nothing
        r = r[(r.status .∈ Ref(("closed_form", "optimal", "optimal_inaccurate"))) .& isfinite.(r.eta), :]
        pt(noise, kind, par) = mean(r[(r.noise .== noise) .& (r.kind .== kind) .& (r.param .== par), :eta])
        for noise in ("BitFlip", "Depolarizing")
            for (nm, par) in (("MinusHalf", -0.5), ("MinusQuarter", -0.25), ("PlusQuarter", 0.25), ("PlusHalf", 0.5))
                add!(n, "robustEta" * _noise(noise) * "Delta" * nm, pt(noise, "common", par); d = 2)
            end
            add!(n, "robustEta" * _noise(noise) * "SigmaHalf", pt(noise, "indep", 0.5)); add!(n, "robustEta" * _noise(noise) * "Flat", pt(noise, "flat", 0.175))
        end
        sh = r[r.routing .== "HadamardShield", :]
        add!(n, "propSixRows", nrow(sh); d = 0); add!(n, "propSixViolations", count(.!sh.bound_pass); d = 0)
    end
    # Exp 7b: the two-stage protocol, shield, budget 20000: MSE ratio to the oracle at f = 0.1 and 0.2 over the cells
    # 18 Nov: the v0.5.1 rerun with the fixed seeds (run_exp7b_v051.jl) when it exists; the original exp7b_two_stage.csv is kept
    t = isfile(joinpath(dir, "exp7b_two_stage_v051.csv")) ? _read("exp7b_two_stage_v051.csv"; dir) : _read("exp7b_two_stage.csv"; dir)
    if t !== nothing
        hasproperty(t, :status) || (t.status = fill("ok", nrow(t)))                  # files written before the `status` column existed
        t = t[(t.routing .== "HadamardShield") .& (t.T .== 20_000) .& (coalesce.(t.status, "ok") .== "ok") .& isfinite.(t.mse_total), :]
        for (proto, tag) in (("two_stage", "Plan"), ("two_stage_isolated", "Isolated")), (f, fname) in ((0.1, "Tenth"), (0.2, "Fifth"))
            ratios = Float64[]
            for (fam, N) in unique(zip(t.family, t.N))
                c = t[(t.family .== fam) .& (t.N .== N), :]
                orc = mean(c[c.protocol .== "oracle", :mse_total])
                sub = c[(c.protocol .== proto) .& (c.f .== f), :]
                isempty(sub) || push!(ratios, mean(sub.mse_total) / orc)
            end
            isempty(ratios) || (add!(n, "twoStage" * tag * "Ratio" * fname * "Min", minimum(ratios); d = 2); add!(n, "twoStage" * tag * "Ratio" * fname * "Max", maximum(ratios); d = 1))
        end
        for (proto, tag) in (("two_stage", "Plan"), ("two_stage_isolated", "Isolated"))
            sub = t[t.protocol .== proto, :]
            isempty(sub) || add!(n, "twoStage" * tag * "BoundMarginMin", minimum(sub.bound_margin); d = 3)
        end
    end
    # Exp 9: the constants and the budget
    # 18 Nov: the constants come from the dense run of Fig. 5 (36 + 5 values of theta) when it exists; the 10-point exp9_constants.csv is kept
    c = isfile(joinpath(dir, "exp9_constants_dense.csv")) ? _read("exp9_constants_dense.csv"; dir) : _read("exp9_constants.csv"; dir)
    nz = _read("exp9_noise.csv"; dir)
    if c !== nothing
        add!(n, "pZeroMaxAbsZ", maximum(abs.(c.z))); add!(n, "pZeroInsideCi", count(c.in_ci); d = 0); add!(n, "pZeroPoints", nrow(c); d = 0)
        add!(n, "pZeroDistLowTheta", abs(c[(c.noise .== "BitFlip") .& (c.theta .== 0.001), :dist_pred][1]); d = 6)
    end
    if nz !== nothing
        for (fam, N) in (("star", 64), ("tree", 64))
            x = nz[(nz.family .== fam) .& (nz.N .== N) .& (nz.noise .== "BitFlip") .& (nz.theta_range .== "0.05-0.3"), :]
            isempty(x) || add!(n, "budgetPerChannel" * _camel(fam) * "Bitflip", x.M_req_abs_per_N[1]; d = 0)
        end
    end
    # Exp 10: MSE / CRB at the largest budget of the 64-channel cells, and the path cells
    b = _read("exp10_budget.csv"; dir)
    if b !== nothing
        b = b[(b.status .== "optimal") .& isfinite.(b.mse_over_crb), :]
        for (fam, N, nm) in (("tree", 64, "Tree"), ("random_sparse", 64, "RandomSparse"), ("random_dense", 64, "RandomDense"), ("path", 11, "PathEleven"), ("path", 15, "PathFifteen"), ("path", 23, "PathTwentyThree"))
            x = b[(b.family .== fam) .& (b.N .== N), :]; isempty(x) && continue
            M = maximum(x.M)
            add!(n, "msePerCrb" * nm * "AtLargestM", mean(x[x.M .== M, :mse_over_crb]); d = 2)
            add!(n, "boundaryFrac" * nm * "AtLargestM", mean(x[x.M .== M, :boundary_frac]); d = 3)
        end
    end
    # Exp 11: unicast over IE (global GHZ) under the three budgets, at N = 64 and the crossover N
    m = _read("exp11_multicast.csv"; dir)
    if m !== nothing
        a = combine(groupby(m, [:N, :theta_range, :protocol]), :A_state => mean => :s, :A_qubit => mean => :q, :A_use => mean => :u)
        ratio(rg, N, col) = (u = a[(a.N .== N) .& (a.theta_range .== rg) .& (a.protocol .== "unicast"), col]; c = a[(a.N .== N) .& (a.theta_range .== rg) .& (a.protocol .== "IE"), col]; u[1] / c[1])
        for (rg, tag) in (("0.05-0.3", "Std"), ("0.005-0.03", "Low"), ("0.0005-0.003", "Verylow")), (col, bn) in ((:s, "PerState"), (:q, "PerQubit"), (:u, "PerUse"))
            add!(n, "unicastOverIe" * bn * tag * "AtMaxN", ratio(rg, 64, col); d = 3)
            Ns = sort(unique(a.N)); rs = [ratio(rg, N, col) for N in Ns]
            i = findfirst(k -> (rs[k] - 1) * (rs[k+1] - 1) < 0, 1:length(rs)-1)
            i === nothing || add!(n, "crossoverN" * bn * tag, exp(log(Ns[i]) + (log(Ns[i+1]) - log(Ns[i])) * (1 - rs[i]) / (rs[i+1] - rs[i])); d = 1)
        end
    end
    # Numbers that used to be typed by hand in the paper (PLAN_paper1_v3 N3, 17 Nov night). Macros only; the paper text still has the
    # typed values until Noah replaces them.
    # (1) routing.tex: the bit-flip routing factor on the random graphs, mean over draws at each N, smallest and largest over N
    #     (results/diagnostics/exp6_pattern_table.csv is the same table)
    if e !== nothing && s !== nothing
        sa = s[(s.noise .== "BitFlip") .& (s.criterion .== "A") .& (s.status .∈ Ref(("closed_form", "optimal"))), :]
        j6 = innerjoin(e[e.status .== "optimal", :], sa; on = [:family, :N, :r], renamecols = "_e" => "_s")
        j6.gain = j6.value_e ./ j6.value_s
        means = [mean(g.gain) for ((fam, N), g) in pairs(groupby(j6[j6.family .∈ Ref(("random_sparse", "random_dense")), :], [:family, :N]))]
        isempty(means) || (add!(n, "shieldGainRandomGraphsMin", minimum(means); d = 1); add!(n, "shieldGainRandomGraphsMax", maximum(means); d = 1))
    end
    # (2) appendix_tables.tex, the Euler-routing sentence: mean efficiency per family from exp7_robustness.csv
    r7 = _read("exp7_robustness.csv"; dir)
    if r7 !== nothing
        r7 = r7[(r7.status .∈ Ref(("closed_form", "optimal", "optimal_inaccurate"))) .& isfinite.(r7.eta), :]
        fam_eta(noise, kind, par, fam) = mean(r7[(r7.noise .== noise) .& (r7.kind .== kind) .& (r7.param .== par) .& (r7.family .== fam), :eta])
        add!(n, "eulerEtaPathMinusHalf", fam_eta("Depolarizing", "common", -0.5, "path"))
        others = [fam_eta("Depolarizing", "common", -0.5, f) for f in ("star", "tree", "dumbbell", "random_sparse")]
        add!(n, "eulerEtaOthersMinusHalfMin", minimum(others)); add!(n, "eulerEtaOthersMinusHalfMax", maximum(others))
        for (f, nm) in (("tree", "Tree"), ("random_sparse", "RandomSparse"), ("path", "Path"))
            add!(n, "eulerEtaSigmaHalf" * nm, fam_eta("Depolarizing", "indep", 0.5, f))
            add!(n, "shieldEtaSigmaHalf" * nm, fam_eta("BitFlip", "indep", 0.5, f))
        end
    end
    # (3) bound_check.tex, the diagnosis of the 26 outliers of the FIRST run: results/diagnostics/outliers_spread.csv and the first-run
    #     exp5_gain.csv (always read from results/, not from `dir`: the rerun has no outliers)
    sp = joinpath(PN_RESULTS, "diagnostics", "outliers_spread.csv")
    g5 = _read("exp5_gain.csv"; dir = PN_RESULTS)
    if isfile(sp) && g5 !== nothing
        so = CSV.read(sp, DataFrame); so = so[so.group .== "outlier", :]
        add!(n, "outlierPairs", nrow(so); d = 0); add!(n, "outlierBadReps", sum(so.n_bad); d = 0); add!(n, "outlierReps", 30 * nrow(so); d = 0)
        add!(n, "outlierRatioAfterMedian", median(so.mse_over_bound_best_of_two)); add!(n, "outlierRatioAfterMax", maximum(so.mse_over_bound_best_of_two))
        cellkeys = Set{Tuple{String,Int,Int,String}}()
        for c in so.cell
            m = match(r"^(.*)_(\d+)_(\d+)_s(\d+)$", c)
            push!(cellkeys, (String(m.captures[1]), parse(Int, m.captures[2]), parse(Int, m.captures[3]), m.captures[4] == "10" ? "0.005-0.03" : "0.0005-0.003"))
        end
        o5 = g5[(g5.design .== "optimal") .& (g5.noise .== "Depolarizing") .& (g5.theta_range .!= "0.05-0.3"), :]
        out5 = o5[[(r.family, r.N, r.r, r.theta_range) in cellkeys for r in eachrow(o5)], :]
        add!(n, "outlierNoEdge", count(out5.boundary_frac .== 0); d = 0); add!(n, "outlierMaxEdgePercent", 100 * maximum(out5.boundary_frac); d = 1)
    end
    return n
end

# --- numbers.tex and the table bodies ----------------------------------------------------------------------------------------
function write_numbers_tex(path, items::Vector{Tuple{String,Float64,Int}})
    open(path, "w") do io
        println(io, "% Written by experiments/paper_numbers.jl from the result CSVs. Do not edit: rerun the script.")
        for (name, v, d) in items
            println(io, "\\newcommand{\\", name, "}{", fmt(v; d = d), "}")
        end
    end
end

function write_table(path, rows::Vector{<:AbstractString})
    open(path, "w") do io
        println(io, "% Table body written by experiments/paper_numbers.jl. Do not edit.")
        foreach(r -> println(io, r), rows)
    end
end

_fam_title(f) = Dict("star" => "Star", "dumbbell" => "Dumbbell", "random_sparse" => "Random sparse", "random_dense" => "Random dense",
                     "tree" => "Complete binary tree", "path" => "Path")[String(f)]

function table_bodies(dir::AbstractString, outdir::AbstractString)
    # Table of slopes and of the depolarizing / bit-flip ratio at the largest N (the paper's tab:exp12)
    cur = Dict(scaling_numbers(joinpath(dir, "scaling.csv")))
    r40 = routing_draws40(dir)
    r40 === nothing || merge!(cur, r40.nums)                          # ratio, noise and routing columns of tab:exp12 from the 40 draws
    d = CSV.read(joinpath(dir, "scaling.csv"), DataFrame)
    rows = String[]
    for f in PN_FAMILIES
        N = maximum(d[(d.family .== String(f)) .& (d.noise .== "BitFlip"), :N])
        dep = f == :path ? "exp." : fmt(cur["slopeADepol" * _camel(f)])
        push!(rows, @sprintf("%s & %d & %s & %s & %s & %s & %s \\\\", _fam_title(f), N, fmt(cur["slopeABitflip" * _camel(f)]), dep,
                             fmt(cur["ratioA" * _camel(f)]), fmt(cur["noiseFactor" * _camel(f)]), fmt(cur["routingFactor" * _camel(f)])))
    end
    write_table(joinpath(outdir, "table_exp12.tex"), rows)
    # Budget slopes (tab:exp4): M_crb, with M_emp from exp4_slopes.csv in parentheses. exp4_slopes.csv is written by plot_exp4; since
    # 18 Nov it is fed scaling.csv plus scaling_random_draws30.csv (plot_all.jl), so the random sparse and random dense rows of this table
    # use 30 draws and the other families 10.
    sl = joinpath(dir, "exp4_slopes.csv")
    if isfile(sl)
        s = CSV.read(sl, DataFrame)
        rows = String[]
        for f in PN_FAMILIES
            cells = String[]
            for noise in ("BitFlip", "Depolarizing")
                r = s[(s.family .== String(f)) .& (s.noise .== noise), :]
                push!(cells, isempty(r) ? "---" : (f == :path && noise == "Depolarizing" ? "exponential" : @sprintf("%.2f (%.2f)", r.slope_crb[1], r.slope_emp[1])))
            end
            N = d[d.family .== String(f), :N]
            push!(rows, @sprintf("%s & %d--%d & %s & %s \\\\", _fam_title(f), minimum(N), maximum(N), cells[1], cells[2]))
        end
        write_table(joinpath(outdir, "table_exp4.tex"), rows)
    end
    # Exp 9: the constants
    c = _read("exp9_constants.csv"; dir)
    if c !== nothing
        rows = String[]
        for r in eachrow(sort(c, [:noise, :theta]))
            push!(rows, @sprintf("%s & %g & %d & %.4f & %.4f & %.2f \\\\", r.noise == "BitFlip" ? "Bit flip" : "Depolarizing", r.theta, r.n_star, r.p0_pred, r.p0_hat, r.z))
        end
        write_table(joinpath(outdir, "table_exp9_constants.tex"), rows)
    end
    # Exp 6: the routing factor of bit flip (losing the shield) and of depolarizing, at the largest N and the mid N of each family
    e = _read("scaling_bitflip_euler.csv"; dir)
    if e !== nothing
        s = d[(d.noise .== "BitFlip") .& (d.criterion .== "A"), :]
        j = innerjoin(e[e.status .== "optimal", :], s; on = [:family, :N, :r], renamecols = "_e" => "_s")
        depol_euler = d[(d.noise .== "Depolarizing") .& (d.routing .== "EulerTrail") .& (d.criterion .== "A") .& (d.status .∈ Ref(("optimal", "closed_form"))), :]
        c_dep = fisher_scale(Depolarizing())
        rows = String[]
        for f in PN_FAMILIES
            jf = j[j.family .== String(f), :]; isempty(jf) && continue
            Ns = sort(unique(jf.N)); pick = unique([Ns[max(1, length(Ns) ÷ 2)], last(Ns)])
            for N in pick
                jn = jf[jf.N .== N, :]
                # depolarizing at the same (family, N): ratio of means of A_dep over A_free (the closed form at the depolarizing q)
                # over the draws whose Euler / A row has a good status; "--" and 0 when none solved
                dn = depol_euler[(depol_euler.family .== String(f)) .& (depol_euler.N .== N), :]
                dfree = [closed_form_design(shrink.(Ref(Depolarizing()), draw(f, N, r)[3]); criterion = :A).value / c_dep for r in dn.r]
                dfac = isempty(dn) ? "--" : fmt(mean(dn.value) / mean(dfree))
                push!(rows, @sprintf("%s & %d & %s & %d & %s & %d \\\\", _fam_title(f), N, fmt(mean(jn.value_e) / mean(jn.value_s)), nrow(jn), dfac, nrow(dn)))
            end
        end
        write_table(joinpath(outdir, "table_exp6.tex"), r40 === nothing ? rows : r40.table_exp6)
    end
end

# --- The routing study on 40 draws (18 Nov, Fig. 11) ------------------------------------------------------------------------------
# SPLIT OF THE SCALING STUDY BETWEEN 10 AND 40 DRAWS. When results/exp6_routing_draws40_{bitflip,depol}.csv exist, these numbers come from
# the 40 draws (r = 1-40, designs only): the routing factors (\routingFactor*), the noise factors (\noiseFactor*), the depolarizing / bit
# flip ratio (\ratioA*, which is their product on the same draws, so it moves with them), the bit-flip routing factors (\shieldGain*,
# \shieldGainRandomGraphsMin/Max), Table tab:exp6, and the ratio, noise and routing columns of Table tab:exp12. EVERY OTHER number of the
# scaling study (slopes, budgets, MSE / CRB, rounding, the slope columns of tab:exp12) stays on the original 10 draws of scaling.csv and
# their simulated MSEs. Statistic: ratio of means over the draws where both A values exist (good status), at the same N as before.
function routing_draws40(dir::AbstractString)
    pb, pd = joinpath(dir, "exp6_routing_draws40_bitflip.csv"), joinpath(dir, "exp6_routing_draws40_depol.csv")
    (isfile(pb) && isfile(pd)) || return nothing
    b = CSV.read(pb, DataFrame); d = CSV.read(pd, DataFrame)
    sh = b[(b.routing .== "HadamardShield") .& (b.status .∈ Ref(PN_OK)), [:family, :N, :r, :value]]
    eu = b[(b.routing .== "EulerTrail") .& (b.status .== "optimal"), [:family, :N, :r, :value]]
    dg = d[(d.status .∈ Ref(PN_OK)) .& isfinite.(d.value), [:family, :N, :r, :value, :A_free]]
    nums = Dict{String,Float64}()
    for f in PN_FAMILIES
        fs = sh[sh.family .== String(f), :]; isempty(fs) && continue
        N = maximum(fs.N)                                               # the largest N of the bit-flip A rows, as scaling_numbers
        j = innerjoin(rename(fs[fs.N .== N, [:r, :value]], :value => :vb), rename(dg[(dg.family .== String(f)) .& (dg.N .== N), [:r, :value, :A_free]], :value => :vd); on = :r)
        if !isempty(j)
            nums["ratioA" * _camel(f)] = mean(j.vd) / mean(j.vb)
            nums["noiseFactor" * _camel(f)] = mean(j.A_free) / mean(j.vb)
            nums["routingFactor" * _camel(f)] = mean(j.vd) / mean(j.A_free)
        end
        je = innerjoin(rename(eu[eu.family .== String(f), :], :value => :ve), rename(fs, :value => :vs); on = [:family, :N, :r])
        isempty(je) || (jn = je[je.N .== maximum(je.N), :]; nums["shieldGain" * _camel(f)] = mean(jn.ve) / mean(jn.vs))
    end
    je = innerjoin(rename(eu, :value => :ve), rename(sh, :value => :vs); on = [:family, :N, :r])
    jr = je[je.family .∈ Ref(("random_sparse", "random_dense")), :]
    rm = [mean(g.ve) / mean(g.vs) for (_, g) in pairs(groupby(jr, [:family, :N]))]
    isempty(rm) || (nums["shieldGainRandomGraphsMin"] = minimum(rm); nums["shieldGainRandomGraphsMax"] = maximum(rm))
    # Table tab:exp6 at the mid N and the largest N of the bit-flip Euler rows
    rows = String[]
    for f in PN_FAMILIES
        jf = je[je.family .== String(f), :]; isempty(jf) && continue
        Ns = sort(unique(jf.N)); pick = unique([Ns[max(1, length(Ns) ÷ 2)], last(Ns)])
        for N in pick
            jn = jf[jf.N .== N, :]
            dn = dg[(dg.family .== String(f)) .& (dg.N .== N), :]
            push!(rows, @sprintf("%s & %d & %s & %d & %s & %d \\\\", _fam_title(f), N, fmt(mean(jn.ve) / mean(jn.vs)), nrow(jn),
                                 isempty(dn) ? "--" : fmt(mean(dn.value) / mean(dn.A_free)), nrow(dn)))
        end
    end
    return (nums = nums, table_exp6 = rows)
end

# Fig. 10 / tab:exp4 on 30 draws for the random families (18 Nov): the \budgetSlope{Bitflip,Depol}{RandomSparse,RandomDense} macros are
# the M_crb slopes of tab:exp4, so they come from scaling.csv plus scaling_random_draws30.csv like the table (exp4_slopes.csv). Every other
# number of the random families (A and D slopes, ratios, MSE ranges) stays on the 10 draws of scaling.csv.
function budget_draws30(dir::AbstractString)
    p = joinpath(dir, "scaling_random_draws30.csv")
    isfile(p) || return nothing
    d = vcat(CSV.read(joinpath(dir, "scaling.csv"), DataFrame), CSV.read(p, DataFrame); cols = :union)
    keep = Set("budgetSlope" * nz * fam for nz in ("Bitflip", "Depol") for fam in ("RandomSparse", "RandomDense"))
    return (nums = Dict(k => v for (k, v) in scaling_numbers(d) if k in keep),)
end

# replace, in place, the values of the numbers that the 40 draws provide (the names and their order stay)
function apply_draws40!(n::Numbers, r40)
    r40 === nothing && return n
    for (k, (name, v, d)) in enumerate(n.items)
        haskey(r40.nums, name) && (n.items[k] = (name, r40.nums[name], d))
    end
    return n
end

"""
    changed_vs_v04(dir) -> DataFrame

Every number of `scaling_numbers` whose value at the paper's printed precision (3 significant digits) differs between
`results/v0.4/scaling.csv` and `dir/scaling.csv`, with both values.
"""
function changed_vs_v04(dir::AbstractString = PN_RESULTS)
    old = Dict(scaling_numbers(joinpath(dir, "v0.4", "scaling.csv")))
    new = scaling_numbers(joinpath(dir, "scaling.csv"))
    sig(x) = x == 0 ? 0.0 : round(x, sigdigits = 3)
    return DataFrame([(name = nm, v04 = old[nm], v05 = v, abs_change = v - old[nm], rel_change = (v - old[nm]) / abs(old[nm]),
                       changed = sig(v) != sig(old[nm])) for (nm, v) in new if haskey(old, nm)])
end

function paper_numbers(; dir::AbstractString = PN_RESULTS)
    outdir = joinpath(dir, "paper"); mkpath(outdir)
    n = Numbers()
    for (name, v) in scaling_numbers(joinpath(dir, "scaling.csv"))
        add!(n, name, v; d = occursin("Prefactor", name) || occursin("budgetPerChannel", name) ? 0 : occursin("roundingEff", name) ? 4 : 2)
    end
    append!(n.items, new_numbers(dir).items)
    apply_draws40!(n, routing_draws40(dir))                         # the routing study on 40 draws, see routing_draws40
    apply_draws40!(n, budget_draws30(dir))                          # the budget slopes of the random families on 30 draws
    write_numbers_tex(joinpath(outdir, "numbers.tex"), n.items)
    table_bodies(dir, outdir)
    ch = changed_vs_v04(dir)
    CSV.write(joinpath(outdir, "changed_vs_v04.csv"), ch)
    println("wrote ", length(n.items), " numbers and the table bodies to ", outdir, "; ", count(ch.changed), " of ", nrow(ch), " scaling numbers differ from v0.4 at 3 significant digits")
    return n, ch
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    paper_numbers()
end
