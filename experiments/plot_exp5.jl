# Exp 5 figures, from exp5_gain.csv (never solves anything):
#   exp5_gain.pdf          MSE ratio (naive / optimal) versus N, standard theta range, one panel per family
#   exp5_gain_lowtheta.pdf bound ratio (naive / optimal) of single_pass versus N for the three theta ranges (A2)
#   exp5_gain_vs_theta.pdf bound ratio of single_pass versus the mean theta, at N = 16, with the 0.162 / theta law

using Statistics
using CSV
using DataFrames
using CairoMakie
include("plot_scaling.jl")      # common.jl, plot_style.jl, FAMILY_TITLES, _xaxis, _GRID_SIZE

const NAIVE_LABELS = (("seed_uniform", "Out-and-back, uniform", :solid, :circle),
                      ("single_pass", "Single pass, uniform", :dash, :rect),
                      ("fixed_n2", L"$n_i = 2$, uniform", :dot, :utriangle),
                      ("opt_support_uniform", "Optimal routes, uniform weights", :dashdot, :diamond))
const THETA_RANGE_TAGS = (("0.05-0.3", L"\theta \in [0.05, 0.3]", COLOR_BITFLIP),
                          ("0.005-0.03", L"\theta \in [0.005, 0.03]", COLOR_AQUA),
                          ("0.0005-0.003", L"\theta \in [0.0005, 0.003]", COLOR_DEPOL))

_good5(d) = d[(d.status .∈ Ref(("optimal", "closed_form", "manual"))) .& isfinite.(d.crb_a), :]

# Per (family, N, noise, range, design): the ratio of means over the draws in which BOTH the design and the optimum
# solved, for `col` (mse_total or crb_a).
function exp5_ratios(df::DataFrame, col::Symbol)
    g = _good5(df)
    opt = g[g.design .== "optimal", [:family, :N, :r, :noise, :theta_range, col, :theta_mean]]
    rename!(opt, col => :opt)
    nv = g[g.design .!= "optimal", [:family, :N, :r, :noise, :theta_range, :design, col]]
    j = innerjoin(nv, opt; on = [:family, :N, :r, :noise, :theta_range])
    return combine(groupby(j, [:family, :N, :noise, :theta_range, :design]),
                   [col, :opt] => ((a, b) -> mean(a) / mean(b)) => :ratio, :theta_mean => mean => :theta_mean, nrow => :n)
end

function plot_exp5(df::DataFrame; range_tag = "0.05-0.3", save_path::Union{Nothing,AbstractString} = nothing)
    rt = exp5_ratios(df[df.theta_range .== range_tag, :], :mse_total)
    fig = Figure(size = _GRID_SIZE)
    for (i, family) in enumerate(FAMILIES)
        row, col = divrem(i - 1, 3) .+ (1, 1)
        d = rt[rt.family .== String(family), :]
        ax = Axis(fig[row, col]; xlabel = L"N", ylabel = "MSE, naive / optimal", yscale = log10,
                  title = FAMILY_TITLES[family], _xaxis(family, isempty(d) ? [2, 64] : d.N)...)
        outer_labels!(ax, row, col, 2)
        hlines!(ax, [1.0]; color = COLOR_REF, linestyle = :dash, linewidth = 0.8)
        plotted = [1.0]
        for (noise_tag, _, color, _) in NOISE_STYLE, (design, _, ls, marker) in NAIVE_LABELS
            s = sort(d[(d.noise .== noise_tag) .& (d.design .== design), :], :N)
            isempty(s) && continue
            lines!(ax, s.N, s.ratio; color, linestyle = ls)
            scatter!(ax, s.N, s.ratio; color, marker, markersize = 3.5)
            append!(plotted, s.ratio)
        end
        ax.yticks = log_ticks(plotted)
    end
    Legend(fig[3, 1:3], vcat([noise_legend_entry(c, m) for (_, _, c, m) in NOISE_STYLE],
                             [[LineElement(color = COLOR_REF, linestyle = ls), MarkerElement(color = COLOR_REF, marker = m, markersize = 3.5)]
                              for (_, _, ls, m) in NAIVE_LABELS]),
           Any[l for (_, l, _, _) in NOISE_STYLE]  |> x -> vcat(x, Any[l for (_, l, _, _) in NAIVE_LABELS]);
           orientation = :horizontal, nbanks = 2, tellheight = true, tellwidth = false)
    save_paper_figure(fig, save_path)
    return fig
end

# Bound ratio of one design versus N for the three theta ranges; solid = bit flip (shield), dashed = depolarizing (Euler).
function plot_exp5_lowtheta(df::DataFrame; design = "single_pass", save_path::Union{Nothing,AbstractString} = nothing)
    rt = exp5_ratios(df[df.design .∈ Ref((design, "optimal")), :], :crb_a)
    fig = Figure(size = _GRID_SIZE)
    for (i, family) in enumerate(FAMILIES)
        row, col = divrem(i - 1, 3) .+ (1, 1)
        d = rt[rt.family .== String(family), :]
        ax = Axis(fig[row, col]; xlabel = L"N", ylabel = "Bound, single pass / optimal", yscale = log10,
                  title = FAMILY_TITLES[family], _xaxis(family, isempty(d) ? [2, 64] : d.N)...)
        outer_labels!(ax, row, col, 2)
        plotted = [1.0]
        for (tag, _, color) in THETA_RANGE_TAGS, (noise_tag, ls) in (("BitFlip", :solid), ("Depolarizing", :dash))
            s = sort(d[(d.theta_range .== tag) .& (d.noise .== noise_tag), :], :N)
            isempty(s) && continue
            lines!(ax, s.N, s.ratio; color, linestyle = ls)
            scatter!(ax, s.N, s.ratio; color, marker = ls == :solid ? :circle : :rect, markersize = 3.5)
            append!(plotted, s.ratio)
        end
        ax.yticks = log_ticks(plotted)
    end
    Legend(fig[3, 1:3], vcat([[LineElement(color = c, linewidth = 1.2)] for (_, _, c) in THETA_RANGE_TAGS],
                             [LineElement(color = COLOR_REF, linestyle = :solid), LineElement(color = COLOR_REF, linestyle = :dash)]),
           Any[l for (_, l, _) in THETA_RANGE_TAGS] |> x -> vcat(x, Any["Bit flip (Hadamard shielding)", "Depolarizing (Euler routing)"]);
           orientation = :horizontal, nbanks = 2, tellheight = true, tellwidth = false)
    save_paper_figure(fig, save_path)
    return fig
end

# Bound ratio of single pass versus the mean theta of the draws, at the grid point nearest N = 16, bit flip.
function plot_exp5_vs_theta(df::DataFrame; save_path::Union{Nothing,AbstractString} = nothing)
    rt = exp5_ratios(df[df.noise .== "BitFlip", :], :crb_a)
    rt = rt[rt.design .== "single_pass", :]
    fig = Figure(size = (PAPER_WIDTH * 0.62, 250))
    ax = Axis(fig[1, 1]; xlabel = L"\bar\theta", ylabel = "Bound, single pass / optimal", xscale = log10, yscale = log10)
    θs = 10 .^ range(-3.4, -0.4, length = 50)
    lines!(ax, θs, 0.162 ./ θs; color = COLOR_REF, linestyle = :dash, linewidth = 1.0)
    # every family at the grid point nearest N = 16 lies on the same curve, so one color and a two-entry legend
    for family in FAMILIES
        d = rt[rt.family .== String(family), :]
        isempty(d) && continue
        N16 = d.N[argmin(abs.(d.N .- 16))]
        s = sort(d[d.N .== N16, :], :theta_mean)
        lines!(ax, s.theta_mean, s.ratio; color = COLOR_BITFLIP, linewidth = 0.8)
        scatter!(ax, s.theta_mean, s.ratio; color = COLOR_BITFLIP, markersize = 4.0)
    end
    entries = Any[[LineElement(color = COLOR_BITFLIP), MarkerElement(color = COLOR_BITFLIP, marker = :circle, markersize = 4.0)],
                  LineElement(color = COLOR_REF, linestyle = :dash)]
    labels = Any["Single pass / optimal (all six families, N near 16)", L"0.162 / \bar\theta"]
    ax.xticks = log_ticks(θs[[1, end]]); ax.yticks = log_ticks([1.0, 1e3])
    Legend(fig[2, 1], entries, labels; orientation = :vertical, tellheight = true, tellwidth = false)
    save_paper_figure(fig, save_path)
    return fig
end
