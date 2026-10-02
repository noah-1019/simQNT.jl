# Exp 1-4 figures, all drawn from the single `scaling.csv` written by run_scaling.jl.

using simQNT
using Statistics
using Printf
using CSV
using DataFrames
using CairoMakie
include("common.jl")

const FAMILY_TITLES = Dict(
    :star          => "star  (V = N+1)",
    :dumbbell      => "dumbbell  (V = N+1)",
    :random_sparse => "random sparse, nested  (⟨deg⟩ ≈ 3)",
    :random_dense  => "random dense, nested  (density ≈ ½)",
    :tree          => "tree  (V = N+1)",
    :path          => "path  (V = N+1)",
    :random_sparse_iid => "random sparse, independent per N",
    :random_dense_iid  => "random dense, independent per N",
)
const _GOOD_STATUS = ("optimal", "closed_form")
const _NOISE_STYLE = (("BitFlip", :dodgerblue), ("Depolarizing", :orangered))

function _savefig(fig::Figure, save_path::Union{Nothing,AbstractString})
    save_path === nothing && return
    mkpath(dirname(save_path))
    save(save_path, fig; px_per_unit = 2)
    pdf_path = splitext(save_path)[1] * ".pdf"
    save(pdf_path, fig)
    println("wrote ", save_path, " and ", pdf_path)
end

# Aggregate `ycol` over the r draws sharing an N: mean, std and the number n of good
# draws with a finite value, restricted to rows with a "good" design status (:optimal /
# :closed_form); rows with any other status are returned separately (un-aggregated) so
# the caller can draw them as hollow markers. `full` marks the N whose mean rests on at
# least half of the line's draw count (the largest n at any N of the line); sparse
# points are drawn hollow and without a band (v0.4: previously a 1-draw point looked
# like a 10-draw mean).
function _aggregate(df::DataFrame, ycol::Symbol)
    good = df[in.(df.status, Ref(_GOOD_STATUS)), :]
    good = good[isfinite.(coalesce.(good[!, ycol], NaN)), :]
    bad = df[.!in.(df.status, Ref(_GOOD_STATUS)), :]
    g = isempty(good) ? DataFrame(N = Int[], m = Float64[], s = Float64[], n = Int[]) :
        combine(groupby(good, :N), ycol => mean => :m, ycol => (v -> length(v) > 1 ? std(v) : 0.0) => :s,
                nrow => :n)
    sort!(g, :N)
    nmax = nrow(g) == 0 ? 0 : maximum(g.n)
    g.full = g.n .>= nmax / 2
    return g, bad
end

# Lower edge of a ±1 std band on a log axis: clipped at mean/10 so a band whose std
# exceeds its mean does not run to 1e-10 (v0.4; the dumbbell N = 3 artefact).
_band_lo(m, s) = max.(m .- s, m ./ 10)

# One family panel: mean ± 1 std band + line for `ycol` per noise (hollow markers for
# non-good statuses), plus, if `refcol !== nothing`, a thin dashed same-color line of
# `mean(refcol)` per N (e.g. the CRB a design's empirical MSE is compared against).
function _panel!(ax, dfam::DataFrame, ycol::Symbol, refcol::Union{Nothing,Symbol})
    drew_label = false
    for (noise_tag, color) in _NOISE_STYLE
        dn = dfam[dfam.noise .== noise_tag, :]
        isempty(dn) && continue
        g, bad = _aggregate(dn, ycol)
        if nrow(g) > 0
            f = g[g.full, :]
            nrow(f) > 0 && band!(ax, f.N, _band_lo(f.m, f.s), f.m .+ f.s; color = (color, 0.15))
            lines!(ax, g.N, g.m; color, linewidth = 2, label = noise_tag)
            scatter!(ax, f.N, f.m; color, markersize = 8)
            sp = g[.!g.full, :]
            nrow(sp) > 0 && scatter!(ax, sp.N, sp.m; color = :white, strokecolor = color, strokewidth = 1.5,
                                     markersize = 9)
            drew_label = true
        end
        if nrow(bad) > 0
            yb = bad[!, ycol]
            keep = isfinite.(yb) .& (yb .> 0)
            scatter!(ax, bad.N[keep], yb[keep]; color = :transparent, strokecolor = color,
                     strokewidth = 1.5, markersize = 9, marker = :circle)
        end
        if refcol !== nothing && !isempty(dn)
            gref, _ = _aggregate(dn, refcol)
            nrow(gref) > 0 && lines!(ax, gref.N, gref.m; color, linewidth = 1, linestyle = :dash)
        end
    end
    return drew_label
end

"""
    panel_grid(df, ycol; refcol, ylabel, xscale, save_path) -> Figure

Builds the shared 2×3 Exp 1-4 figure layout: one panel per family in `FAMILIES` order
(row-major: star, dumbbell, random_sparse / random_dense, tree, path), x = channel count
`N`, y = `ycol` (mean over the `r` draws at each `N`, ±1 std band), one line per noise
model (`BitFlip` dodgerblue, `Depolarizing` orangered), y always log-scaled. Rows whose
design `status` is not `:optimal`/`:closed_form` are excluded from the mean and drawn as
hollow markers instead. If `refcol` is given, its per-N mean is overlaid as a thin dashed
same-color line (e.g. a CRB reference for an empirical-MSE `ycol`).
"""
function panel_grid(df::DataFrame, ycol::Symbol; refcol::Union{Nothing,Symbol} = nothing,
                     ylabel::AbstractString = string(ycol), xscale::Symbol = :identity,
                     save_path::Union{Nothing,AbstractString} = nothing, families = FAMILIES)
    fig = Figure(size = (1300, 750))
    legend_drawn = false
    for (i, family) in enumerate(families)
        row, col = divrem(i - 1, 3) .+ (1, 1)
        ax = Axis(fig[row, col]; xlabel = "N", ylabel, yscale = log10,
                   xscale = (xscale == :log10 ? log10 : identity), title = FAMILY_TITLES[family])
        dfam = df[df.family .== String(family), :]
        drew_label = _panel!(ax, dfam, ycol, refcol)
        if !legend_drawn && drew_label
            axislegend(ax; position = :rb, framevisible = false, labelsize = 10)
            legend_drawn = true
        end
    end
    _savefig(fig, save_path)
    return fig
end

"""
    plot_exp1(df; save_path) -> Figure

Exp 1: `:A`-criterion rows, `y = value` (`tr F⁻¹` per probe, θ units) vs `N`, per family
and noise model.
"""
function plot_exp1(df::DataFrame; save_path::Union{Nothing,AbstractString} = joinpath(@__DIR__, "results", "exp1_a_optimality.png"))
    d = df[df.criterion .== "A", :]
    return panel_grid(d, :value; ylabel = "tr F⁻¹ per probe (θ units)", save_path)
end

"""
    plot_exp2(df; save_path) -> Figure

Exp 2: `:D`-criterion rows, `y = value` (`det(F⁻¹)^(1/N)` per probe, θ units) vs `N`.
"""
function plot_exp2(df::DataFrame; save_path::Union{Nothing,AbstractString} = joinpath(@__DIR__, "results", "exp2_d_optimality.png"))
    d = df[df.criterion .== "D", :]
    return panel_grid(d, :value; ylabel = "det(F⁻¹)^(1/N) per probe (θ units)", save_path)
end

"""
    plot_exp3(df; save_path_A, save_path_D) -> (Figure, Figure)

Exp 3: empirical MSE of the optimal designs from Exp 1/2 vs `N`. Figure A (`:A`-criterion
rows): solid = `mse_total`, thin dashed same-color = `crb_a`. Figure D (`:D`-criterion
rows): solid = `gen_var`, thin dashed same-color = `crb_d`.
"""
function plot_exp3(df::DataFrame; save_path_A::Union{Nothing,AbstractString} = joinpath(@__DIR__, "results", "exp3_mse_A.png"),
                    save_path_D::Union{Nothing,AbstractString} = joinpath(@__DIR__, "results", "exp3_mse_D.png"))
    dA = df[df.criterion .== "A", :]
    figA = panel_grid(dA, :mse_total; refcol = :crb_a, ylabel = "empirical MSE (solid) / CRB (dashed), θ units", save_path = save_path_A)
    dD = df[df.criterion .== "D", :]
    figD = panel_grid(dD, :gen_var; refcol = :crb_d, ylabel = "Wishart-corrected gen. variance (solid) / CRB (dashed)", save_path = save_path_D)
    return figA, figD
end

# Per-N mean of the per-draw ratio y_r / c_r with a 95% Monte-Carlo CI from the per-cell
# bootstrap standard errors: se(mean) = sqrt(Σ_r se_r²) / n. For :A, y = mse_total and
# se_r = mse_total_se / crb_a; for :D the ratio is taken in logs (log gen_var - log crb_d,
# se_r = logvar_se) and exponentiated. Draws are independent, so the CI is for the
# simulation noise of the plotted mean -- not the draw-to-draw spread of Exp 3's bands.
function _ratio_table(d::DataFrame, crit::String)
    d = d[(d.criterion .== crit) .& in.(d.status, Ref(_GOOD_STATUS)), :]
    if crit == "A"
        d = d[isfinite.(d.mse_total) .& isfinite.(d.mse_total_se), :]
        d = transform(d, [:mse_total, :crb_a] => ByRow(/) => :ratio,
                         [:mse_total_se, :crb_a] => ByRow(/) => :se)
        g = combine(groupby(d, :N), :ratio => mean => :m, :se => (v -> sqrt(sum(v .^ 2)) / length(v)) => :se, nrow => :n)
        g.lo = g.m .- 1.96 .* g.se
        g.hi = g.m .+ 1.96 .* g.se
    else
        d = d[isfinite.(d.gen_var) .& isfinite.(d.logvar_se), :]
        d = transform(d, [:gen_var, :crb_d] => ByRow((y, c) -> log(y / c)) => :lr)
        g = combine(groupby(d, :N), :lr => mean => :lm, :logvar_se => (v -> sqrt(sum(v .^ 2)) / length(v)) => :se, nrow => :n)
        g.m = exp.(g.lm)
        g.lo = exp.(g.lm .- 1.96 .* g.se)
        g.hi = exp.(g.lm .+ 1.96 .* g.se)
    end
    return sort(g, :N)
end

"""
    plot_exp3_ratio(df; save_path_A, save_path_D) -> (Figure, Figure)

Exp 3 ratios (v0.4): per family, the mean over draws of empirical/CRB -- `mse_total/crb_a`
for A-designs, Wishart-corrected `gen_var/crb_d` for D-designs (geometric mean) -- with a
95% Monte-Carlo CI from the per-cell bootstrap (`_ratio_table`). A CI that excludes 1
is a real departure from the CRB, not repetition noise.
"""
function plot_exp3_ratio(df::DataFrame;
                          save_path_A::Union{Nothing,AbstractString} = joinpath(@__DIR__, "results", "exp3_ratio_A.png"),
                          save_path_D::Union{Nothing,AbstractString} = joinpath(@__DIR__, "results", "exp3_ratio_D.png"),
                          families = FAMILIES)
    figs = Figure[]
    for (crit, path, ylab) in (("A", save_path_A, "mean MSE / CRB  (95% MC CI)"),
                                ("D", save_path_D, "geo-mean gen. var. / CRB  (95% MC CI)"))
        fig = Figure(size = (1300, 750))
        for (i, family) in enumerate(families)
            row, col = divrem(i - 1, 3) .+ (1, 1)
            ax = Axis(fig[row, col]; xlabel = "N", ylabel = ylab, title = FAMILY_TITLES[family])
            hlines!(ax, [1.0]; color = (:gray, 0.7), linestyle = :dash)
            dfam = df[df.family .== String(family), :]
            for (k, (noise_tag, color)) in enumerate(_NOISE_STYLE)
                g = _ratio_table(dfam[dfam.noise .== noise_tag, :], crit)
                nrow(g) == 0 && continue
                x = g.N .* (k == 1 ? 0.98 : 1.02)          # small dodge so the two CIs do not overlap
                errorbars!(ax, x, g.m, g.m .- g.lo, g.hi .- g.m; color, whiskerwidth = 6)
                scatterlines!(ax, x, g.m; color, label = noise_tag, markersize = 7)
            end
            i == 1 && axislegend(ax; position = :lt, framevisible = false, labelsize = 10)
        end
        _savefig(fig, path)
        push!(figs, fig)
    end
    return figs[1], figs[2]
end

"""
    plot_random_ensemble(df; ε, save_path) -> Figure

v0.4 ensemble figure: the two random families drawn nested in N (solid) against the
pre-v0.4 independent-per-N draws (dashed), per noise model. Top row: Exp 1's A value;
bottom row: Exp 4's CRB-predicted budget M_crb (log-log). Nesting removes graph-to-graph
variation along a line; the independent draws show the ensemble spread at each N.
"""
function plot_random_ensemble(df::DataFrame; ε::Real = 0.01,
                               save_path::Union{Nothing,AbstractString} = joinpath(@__DIR__, "results", "exp_random_ensemble.png"))
    fig = Figure(size = (1000, 750))
    d = df[(df.criterion .== "A") .& in.(df.status, Ref(_GOOD_STATUS)), :]
    d = transform(d, [:value, :N] => ByRow((v, N) -> v / (N * ε^2)) => :M_crb)
    for (col, (nested, iid)) in enumerate(((:random_sparse, :random_sparse_iid), (:random_dense, :random_dense_iid)))
        for (row, (ycol, ylab, xs)) in enumerate(((:value, "tr F⁻¹ per probe (θ units)", identity),
                                                   (:M_crb, "M required, CRB (ε = $ε)", log10)))
            ax = Axis(fig[row, col]; xlabel = "N", ylabel = ylab, yscale = log10, xscale = xs,
                       title = row == 1 ? replace(FAMILY_TITLES[nested], ", nested" => "") : "")
            for (fam, ls, tag) in ((nested, :solid, "nested"), (iid, :dash, "independent"))
                for (noise_tag, color) in _NOISE_STYLE
                    dn = d[(d.family .== String(fam)) .& (d.noise .== noise_tag), :]
                    isempty(dn) && continue
                    g, _ = _aggregate(dn, ycol)
                    f = g[g.full, :]
                    nrow(f) > 0 && band!(ax, f.N, _band_lo(f.m, f.s), f.m .+ f.s; color = (color, ls == :solid ? 0.15 : 0.07))
                    lines!(ax, g.N, g.m; color, linestyle = ls, linewidth = 2, label = "$noise_tag, $tag")
                end
            end
            row == 1 && col == 1 && axislegend(ax; position = :rb, framevisible = false, labelsize = 9)
        end
    end
    _savefig(fig, save_path)
    return fig
end

function _loglog_slope(N::AbstractVector{<:Real}, y::AbstractVector{<:Real})
    good = isfinite.(y) .& (y .> 0) .& (N .> 0)
    (sum(good) < 2 || length(unique(N[good])) < 2) && return NaN
    x, yy = log.(N[good]), log.(y[good])
    xbar, ybar = mean(x), mean(yy)
    denom = sum((x .- xbar) .^ 2)
    return denom == 0 ? NaN : sum((x .- xbar) .* (yy .- ybar)) / denom
end

# The three-cell check figure from run_exp4_check's CSV: mse_mean vs M, log-log, with a
# slope -1 reference line, one panel per (family, N) cell.
function _plot_exp4_check(checkdf::DataFrame)
    cells = unique(zip(checkdf.family, checkdf.N))
    fig = Figure(size = (450 * length(cells), 380))
    for (i, (family, N)) in enumerate(cells)
        ax = Axis(fig[1, i]; xscale = log10, yscale = log10, xlabel = "M", ylabel = "mse_mean",
                   title = "$family  N=$N")
        dfam = checkdf[(checkdf.family .== family) .& (checkdf.N .== N), :]
        drew = false
        for (noise_tag, color) in _NOISE_STYLE
            dn = sort(dfam[dfam.noise .== noise_tag, :], :M)
            isempty(dn) && continue
            keep = isfinite.(dn.mse_mean) .& (dn.mse_mean .> 0)
            any(keep) || continue
            scatterlines!(ax, dn.M[keep], dn.mse_mean[keep]; color, label = noise_tag)
            m0, y0 = dn.M[keep][1], dn.mse_mean[keep][1]
            ref = y0 .* (dn.M[keep] ./ m0) .^ (-1)
            lines!(ax, dn.M[keep], ref; color = (:gray, 0.6), linestyle = :dot)
            drew = true
        end
        drew && axislegend(ax; position = :lb, framevisible = false, labelsize = 10)
    end
    return fig
end

"""
    plot_exp4(df; ε, save_path, check_path, slopes_path) -> Figure

Exp 4: probes required to hit mean per-edge MSE ≤ `ε²`, vs `N` (log-log). `:A`-criterion,
good-status rows only. `M_crb = value / (N ε²)` is the CRB-predicted budget (available for
every cell); `M_emp = M * mse_mean / ε²` extrapolates from the run's measured `mse_mean` at
its own `M` via the asymptotic `MSE ∝ 1/M` law (solid line = mean `M_crb`, markers + error
bars = mean `M_emp`, both per noise). Two thin grey reference lines (`∝ N`, `∝ N²`) pass
through the first (smallest-N) bit-flip point. Per-panel, per-noise least-squares slopes of
`log M_crb` vs `log N` (and, in parentheses, of `log M_emp`) are shown in the legend and
written to `slopes_path`. If `check_path` (from `run_exp4_check`) exists, appends its
three-cell `mse_mean` vs `M` check figure as a second saved file; otherwise warns and skips
it.
"""
function plot_exp4(df::DataFrame; ε::Real = 0.01,
                    save_path::Union{Nothing,AbstractString} = joinpath(@__DIR__, "results", "exp4_probes_required.png"),
                    check_path::AbstractString = joinpath(@__DIR__, "results", "exp4_mse_vs_M_check.csv"),
                    slopes_path::AbstractString = joinpath(@__DIR__, "results", "exp4_slopes.csv"))
    d = df[(df.criterion .== "A") .& in.(df.status, Ref(_GOOD_STATUS)), :]
    d = transform(d, [:value, :N] => ByRow((v, N) -> v / (N * ε^2)) => :M_crb,
                     [:M, :mse_mean] => ByRow((M, mm) -> M * mm / ε^2) => :M_emp)

    fig = Figure(size = (1300, 750))
    slope_rows = NamedTuple[]
    for (i, family) in enumerate(FAMILIES)
        row, col = divrem(i - 1, 3) .+ (1, 1)
        ax = Axis(fig[row, col]; xscale = log10, yscale = log10, xlabel = "N",
                   ylabel = "M required (ε = $ε)", title = FAMILY_TITLES[family])
        dfam = d[d.family .== String(family), :]
        anchor = nothing
        drew = false
        for (noise_tag, color) in _NOISE_STYLE
            dn = dfam[dfam.noise .== noise_tag, :]
            isempty(dn) && continue
            dn = dn[isfinite.(dn.M_emp), :]
            g = sort(combine(groupby(dn, :N),
                              :M_crb => mean => :crb_m,
                              :M_emp => mean => :emp_m, :M_emp => (v -> length(v) > 1 ? std(v) : 0.0) => :emp_s,
                              :boundary_frac => (b -> (v = filter(isfinite, collect(skipmissing(b))); isempty(v) ? 0.0 : mean(v))) => :bfrac,
                              nrow => :n), :N)
            nrow(g) == 0 && continue
            # M_emp extrapolates MSE ∝ 1/M, which holds only in the MLE's asymptotic regime.
            # Where more than 1% of estimates sit on the parameter box (the CRB exceeds
            # what the bounded estimator can show), M_emp is drawn hollow and excluded from
            # the empirical slope; the CRB line is unaffected.
            asym = g.bfrac .<= 0.01
            slope_crb = _loglog_slope(g.N, g.crb_m)
            slope_emp = _loglog_slope(g.N[asym], g.emp_m[asym])
            push!(slope_rows, (family = String(family), noise = noise_tag, slope_crb = slope_crb,
                                slope_emp = slope_emp, N_min = minimum(g.N), N_max = maximum(g.N), n_points = nrow(g),
                                n_points_emp = sum(asym)))
            label = @sprintf("%s  slope %.2f (%.2f)", noise_tag, slope_crb, slope_emp)
            lines!(ax, g.N, g.crb_m; color, linewidth = 2, label)
            err = replace(g.emp_s, NaN => 0.0)
            lo_err = g.emp_m .- _band_lo(g.emp_m, err)   # keep y - lo_err > 0 under the log-y axis
            errorbars!(ax, g.N, g.emp_m, lo_err, err; color)
            full = (g.n .>= maximum(g.n) / 2) .& asym
            scatter!(ax, g.N[full], g.emp_m[full]; color, markersize = 8)
            any(.!full) && scatter!(ax, g.N[.!full], g.emp_m[.!full]; color = :white, strokecolor = color,
                                    strokewidth = 1.5, markersize = 9)
            noise_tag == "BitFlip" && (anchor = (g.N[1], g.crb_m[1]))
            drew = true
        end
        if anchor !== nothing
            n0, y0 = anchor
            ns = sort(unique(dfam.N))
            length(ns) > 1 && begin
                lines!(ax, ns, y0 .* (ns ./ n0); color = (:gray, 0.7), linestyle = :dot)
                lines!(ax, ns, y0 .* (ns ./ n0) .^ 2; color = (:gray, 0.7), linestyle = :dashdot)
            end
        end
        drew && axislegend(ax; position = :lt, framevisible = false, labelsize = 9)
    end
    _savefig(fig, save_path)

    slopes_df = DataFrame(slope_rows)
    mkpath(dirname(slopes_path))
    CSV.write(slopes_path, slopes_df)
    println("wrote ", slopes_path)

    if isfile(check_path)
        checkdf = CSV.read(check_path, DataFrame)
        checkfig = _plot_exp4_check(checkdf)
        _savefig(checkfig, joinpath(dirname(check_path), "exp4_mse_vs_M_check.png"))
    else
        @warn "exp4_mse_vs_M_check.csv not found at $check_path; skipping the check figure"
    end

    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    df = CSV.read(joinpath(@__DIR__, "results", "scaling.csv"), DataFrame)
    plot_exp1(df)
    plot_exp2(df)
    plot_exp3(df)
    plot_exp3_ratio(df)
    plot_exp4(df)
    plot_random_ensemble(df)
end
