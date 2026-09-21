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
    :random_sparse => "random sparse  (⟨deg⟩ ≈ 3)",
    :random_dense  => "random dense  (density ≈ ½)",
    :tree          => "tree  (V = N+1)",
    :path          => "path  (V = N+1)",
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

# Aggregate `ycol` over the r draws sharing an N, mean ± std, restricted to rows with a
# "good" design status (:optimal / :closed_form); rows with any other status are returned
# separately (un-aggregated) so the caller can draw them as hollow markers.
function _aggregate(df::DataFrame, ycol::Symbol)
    good = df[in.(df.status, Ref(_GOOD_STATUS)), :]
    bad = df[.!in.(df.status, Ref(_GOOD_STATUS)), :]
    g = isempty(good) ? DataFrame(N = Int[], m = Float64[], s = Float64[]) :
        combine(groupby(good, :N), ycol => mean => :m, ycol => (v -> std(v)) => :s)
    sort!(g, :N)
    return g, bad
end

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
            lo = max.(g.m .- g.s, g.m .* 1e-6)
            hi = g.m .+ g.s
            band!(ax, g.N, lo, hi; color = (color, 0.15))
            lines!(ax, g.N, g.m; color, linewidth = 2, label = noise_tag)
            scatter!(ax, g.N, g.m; color, markersize = 8)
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
                     save_path::Union{Nothing,AbstractString} = nothing)
    fig = Figure(size = (1300, 750))
    legend_drawn = false
    for (i, family) in enumerate(FAMILIES)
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
    figD = panel_grid(dD, :gen_var; refcol = :crb_d, ylabel = "empirical gen. variance (solid) / CRB (dashed), θ units", save_path = save_path_D)
    return figA, figD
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
            g = sort(combine(groupby(dn, :N),
                              :M_crb => mean => :crb_m,
                              :M_emp => mean => :emp_m, :M_emp => std => :emp_s), :N)
            nrow(g) == 0 && continue
            slope_crb = _loglog_slope(g.N, g.crb_m)
            slope_emp = _loglog_slope(g.N, g.emp_m)
            push!(slope_rows, (family = String(family), noise = noise_tag, slope_crb = slope_crb,
                                slope_emp = slope_emp, N_min = minimum(g.N), N_max = maximum(g.N), n_points = nrow(g)))
            label = @sprintf("%s  slope %.2f (%.2f)", noise_tag, slope_crb, slope_emp)
            lines!(ax, g.N, g.crb_m; color, linewidth = 2, label)
            err = replace(g.emp_s, NaN => 0.0)
            lo_err = min.(err, g.emp_m .* (1 - 1e-9))   # keep y - lo_err > 0 under the log-y axis
            errorbars!(ax, g.N, g.emp_m, lo_err, err; color)
            scatter!(ax, g.N, g.emp_m; color, markersize = 8)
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
    plot_exp4(df)
end
