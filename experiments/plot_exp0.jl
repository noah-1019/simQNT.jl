# Exp 0 figure: does the relaxed CRB predict the empirical MSE / generalized variance?

using simQNT
using Statistics
using Printf
using CSV
using DataFrames
using CairoMakie
include("common.jl")

const _NOISE_ORDER = ("BitFlip", "Depolarizing")

# Fixed styling per design family -- see OUTLINE_v3.md §3.3's "Column A" spec.
const _STAR_COLOR = :crimson
const _DIAMOND_COLOR = :navy
const _UNIFORM_COLOR = :seagreen
const _SEED_COLOR = :darkorange
const _MIX_COLOR = :purple
const _RANDOM_COLOR = (:gray40, 0.5)

function _exp0_panel!(ax, df, xcol::Symbol, ycol::Symbol)
    x = df[!, xcol]
    y = df[!, ycol]
    good = isfinite.(x) .& isfinite.(y) .& (x .> 0) .& (y .> 0)
    x, y = x[good], y[good]
    dsub = df[good, :]
    isempty(x) && return dsub   # e.g. gen_var is all-NaN whenever R_mse <= N (see `mse` in common.jl)

    lo, hi = extrema(vcat(x, y))
    lines!(ax, [lo, hi], [lo, hi]; color = (:gray, 0.6), linestyle = :dash, linewidth = 1, label = "y = x")

    # v0.4: 95% bootstrap CI of every empirical point (over its R repetitions)
    locol, hicol = ycol == :mse_total ? (:mse_total_lo, :mse_total_hi) : (:gen_var_lo, :gen_var_hi)
    if hasproperty(dsub, locol)
        ylo, yhi = dsub[!, locol], dsub[!, hicol]
        ok = isfinite.(ylo) .& isfinite.(yhi)
        errorbars!(ax, x[ok], y[ok], y[ok] .- ylo[ok], yhi[ok] .- y[ok]; color = (:gray30, 0.35), whiskerwidth = 3)
    end

    is(label) = dsub.design .== label
    starts_with(prefix) = startswith.(dsub.design, prefix)

    randmask = starts_with("random_")
    scatter!(ax, x[randmask], y[randmask]; color = _RANDOM_COLOR, markersize = 5, label = "random")

    mixmask = starts_with("mix_")
    if any(mixmask)
        ord = sortperm(dsub.λ[mixmask])
        xm, ym = x[mixmask][ord], y[mixmask][ord]
        lines!(ax, xm, ym; color = _MIX_COLOR, linewidth = 1.5)
        scatter!(ax, xm, ym; color = _MIX_COLOR, markersize = 6, label = "mix (A_opt → uniform)")
    end

    for (label, color) in (("uniform", _UNIFORM_COLOR), ("seed_uniform", _SEED_COLOR))
        m = is(label)
        any(m) && scatter!(ax, x[m], y[m]; color, marker = :rect, markersize = 12, label = label)
    end

    m = is("D_opt")
    any(m) && scatter!(ax, x[m], y[m]; color = _DIAMOND_COLOR, marker = :diamond, markersize = 18, label = "D_opt")
    m = is("A_opt")
    any(m) && scatter!(ax, x[m], y[m]; color = _STAR_COLOR, marker = :star5, markersize = 20, label = "A_opt")

    return dsub
end

_ratio_at(dsub, label, xcol, ycol) = begin
    m = findfirst(==(label), dsub.design)
    m === nothing ? NaN : dsub[m, ycol] / dsub[m, xcol]
end

"""
    plot_exp0(df; save_path) -> Figure

2×2 figure from `run_exp0`'s output: rows = noise model, columns = {A-criterion
(`crb_a` vs `mse_total`), D-criterion (`crb_d` vs `gen_var`)}, both log-log with a
`y = x` reference line. `:A_opt`/`:D_opt` are drawn as a star/diamond, `:uniform` and
`:seed_uniform` as labelled squares, `:mix_λ` as a connected line, `:random_k` as small
grey dots; grey whiskers are 95% bootstrap CIs over the R repetitions (v0.4). Each panel
title reports the Pearson correlation of `log y` vs `log x` and the `y/x` ratio at that
column's optimal design (both should sit near 1). `gen_var` is Wishart-corrected (v0.4).
"""
function plot_exp0(df::DataFrame; save_path::Union{Nothing,AbstractString} = joinpath(@__DIR__, "results", "exp0_mse_vs_criterion.png"))
    fig = Figure(size = (1000, 850))
    legend_drawn = false
    for (row, noise) in enumerate(_NOISE_ORDER)
        dfn = df[df.noise .== noise, :]
        for (col, (xcol, ycol, optlabel, title)) in enumerate((
            (:crb_a, :mse_total, "A_opt", "$noise — A: CRB vs empirical MSE"),
            (:crb_d, :gen_var, "D_opt", "$noise — D: CRB vs empirical generalized variance"),
        ))
            ax = Axis(fig[row, col]; xscale = log10, yscale = log10,
                      xlabel = string(xcol), ylabel = string(ycol))
            dsub = _exp0_panel!(ax, dfn, xcol, ycol)
            ρ = nrow(dsub) >= 2 ? cor(log.(dsub[!, ycol]), log.(dsub[!, xcol])) : NaN
            ratio = _ratio_at(dsub, optlabel, xcol, ycol)
            ax.title = @sprintf("%s\nρ(log) = %.3f, %s/%s @ %s = %.3f", title, ρ, ycol, xcol, optlabel, ratio)
            if !legend_drawn && !isempty(dsub)
                axislegend(ax; position = :lt, framevisible = false, labelsize = 10)
                legend_drawn = true
            end
        end
    end

    if save_path !== nothing
        mkpath(dirname(save_path))
        save(save_path, fig; px_per_unit = 2)
        pdf_path = splitext(save_path)[1] * ".pdf"
        save(pdf_path, fig)
        println("wrote ", save_path, " and ", pdf_path)
    end
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    df = CSV.read(joinpath(@__DIR__, "results", "exp0_mse_vs_criterion.csv"), DataFrame)
    plot_exp0(df)
end
