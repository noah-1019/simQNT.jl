# Exp 0 figure: does the relaxed CRB predict the empirical MSE / generalized variance?

using simQNT
using Statistics
using Printf
using CSV
using DataFrames
using CairoMakie
include("common.jl")
include("plot_style.jl")

const _NOISE_ORDER = ("BitFlip", "Depolarizing")
const _NOISE_LABELS = ("Bit flip", "Depolarizing")

# Fixed styling per design family. Only the three designs that matter get a hue; the
# baselines and random designs stay neutral and are told apart by shape.
const _STAR_COLOR = COLOR_BITFLIP
const _DIAMOND_COLOR = COLOR_DEPOL
const _MIX_COLOR = COLOR_AQUA
const _BASELINE_COLOR = "#0b0b0b"
const _RANDOM_COLOR = (COLOR_REF, 0.55)

function _exp0_panel!(ax, df, xcol::Symbol, ycol::Symbol)
    x = df[!, xcol]
    y = df[!, ycol]
    good = isfinite.(x) .& isfinite.(y) .& (x .> 0) .& (y .> 0)
    x, y = x[good], y[good]
    dsub = df[good, :]
    isempty(x) && return dsub   # e.g. gen_var is all-NaN whenever R_mse <= N (see `mse` in common.jl)

    lo, hi = extrema(vcat(x, y))
    lines!(ax, [lo, hi], [lo, hi]; color = COLOR_REF, linestyle = :dash, linewidth = 0.8)

    # 95% Monte-Carlo interval of every empirical point (over its R repetitions)
    locol, hicol = ycol == :mse_total ? (:mse_total_lo, :mse_total_hi) : (:gen_var_lo, :gen_var_hi)
    allvals = vcat(x, y)
    if hasproperty(dsub, locol)
        ylo, yhi = dsub[!, locol], dsub[!, hicol]
        ok = isfinite.(ylo) .& isfinite.(yhi)
        errorbars!(ax, x[ok], y[ok], y[ok] .- ylo[ok], yhi[ok] .- y[ok]; color = (COLOR_REF, 0.45), whiskerwidth = 1.5, linewidth = 0.5)
        append!(allvals, ylo[ok], yhi[ok])
    end

    is(label) = dsub.design .== label
    starts_with(prefix) = startswith.(dsub.design, prefix)

    randmask = starts_with("random_")
    scatter!(ax, x[randmask], y[randmask]; color = _RANDOM_COLOR, markersize = 3)

    mixmask = starts_with("mix_")
    if any(mixmask)
        ord = sortperm(dsub.λ[mixmask])
        xm, ym = x[mixmask][ord], y[mixmask][ord]
        lines!(ax, xm, ym; color = _MIX_COLOR, linewidth = 0.9)
        scatter!(ax, xm, ym; color = _MIX_COLOR, markersize = 3.5)
    end

    m = is("uniform")
    any(m) && scatter!(ax, x[m], y[m]; color = _BASELINE_COLOR, marker = :rect, markersize = 5.5)
    m = is("seed_uniform")
    any(m) && scatter!(ax, x[m], y[m]; color = :white, strokecolor = _BASELINE_COLOR, strokewidth = 0.9, marker = :rect, markersize = 5.5)

    m = is("D_opt")
    any(m) && scatter!(ax, x[m], y[m]; color = _DIAMOND_COLOR, marker = :diamond, markersize = 8.5)
    m = is("A_opt")
    any(m) && scatter!(ax, x[m], y[m]; color = _STAR_COLOR, marker = :star5, markersize = 10)

    ax.xticks = log_ticks(x)
    ax.yticks = log_ticks(allvals)
    return dsub
end

"""
    plot_exp0(df; save_path) -> Figure

2×2 figure from `run_exp0`'s output: rows = noise model, columns = {A-criterion
(`crb_a` vs `mse_total`), D-criterion (`crb_d` vs `gen_var`)}, both log-log with a
`y = x` reference line. `:A_opt`/`:D_opt` are drawn as a star/diamond, `:uniform` and
`:seed_uniform` as filled/hollow squares, `:mix_λ` as a connected line, `:random_k` as small
grey dots; grey whiskers are 95% Monte-Carlo intervals over the R repetitions. The Pearson
correlation of `log y` vs `log x` and the `y/x` ratio at the optimal design are reported in
the paper's table. `gen_var` is Wishart-corrected.
"""
function plot_exp0(df::DataFrame; save_path::Union{Nothing,AbstractString} = joinpath(@__DIR__, "results", "exp0_mse_vs_criterion.png"))
    fig = Figure(size = (PAPER_WIDTH, 420))
    panels = ((:crb_a, :mse_total, "A-optimality", L"Predicted $\mathrm{tr}(\mathcal{F}^{\mathrm{total}})^{-1}$", "Total MSE"),
              (:crb_d, :gen_var, "D-optimality", L"Predicted $\det((\mathcal{F}^{\mathrm{total}})^{-1})^{1/N}$", L"Generalized variance $\hat{g}$"))
    for (row, (noise, noise_label)) in enumerate(zip(_NOISE_ORDER, _NOISE_LABELS))
        dfn = df[df.noise .== noise, :]
        for (col, (xcol, ycol, crit, xlab, ylab)) in enumerate(panels)
            ax = Axis(fig[row, col]; xscale = log10, yscale = log10, xlabel = xlab, ylabel = ylab,
                      title = "$noise_label, $crit")
            row == 2 || (ax.xlabelvisible = false)
            _exp0_panel!(ax, dfn, xcol, ycol)
        end
    end
    entries = [[MarkerElement(color = _STAR_COLOR, marker = :star5, markersize = 9)],
               [MarkerElement(color = _DIAMOND_COLOR, marker = :diamond, markersize = 7.5)],
               [MarkerElement(color = _BASELINE_COLOR, marker = :rect, markersize = 5.5)],
               [MarkerElement(color = :white, strokecolor = _BASELINE_COLOR, strokewidth = 0.9, marker = :rect, markersize = 5.5)],
               [LineElement(color = _MIX_COLOR, linewidth = 0.9), MarkerElement(color = _MIX_COLOR, marker = :circle, markersize = 3.5)],
               [MarkerElement(color = _RANDOM_COLOR, marker = :circle, markersize = 3.5)],
               [LineElement(color = COLOR_REF, linewidth = 0.8, linestyle = :dash)]]
    labels = ["A-optimal", "D-optimal", "Uniform", "Out-and-back", "Mixtures", "Random", L"y = x"]
    Legend(fig[3, 1:2], entries, labels; orientation = :horizontal, tellwidth = false, tellheight = true)
    rowgap!(fig.layout, 2, 4)
    save_paper_figure(fig, save_path)
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    df = CSV.read(joinpath(@__DIR__, "results", "exp0_mse_vs_criterion.csv"), DataFrame)
    plot_exp0(df)
end
