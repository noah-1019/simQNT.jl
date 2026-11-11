# Exp 6 figure: the cost of losing the Hadamard shield, bit flip, A-optimality.
# Reads scaling.csv (shield rows) and scaling_bitflip_euler.csv (Euler rows); never solves anything.

using Statistics
using CSV
using DataFrames
using CairoMakie
include("plot_scaling.jl")      # common.jl, plot_style.jl, FAMILY_TITLES, _xaxis, _aggregate, _GRID_SIZE

# Rows of one line paired by draw: the Euler value over the shield value, and the same for the simulated
# MSE where neither estimate sits on the box (boundary_frac <= `max_boundary`; an MLE stuck on the box has an
# MSE that says nothing about the design).
function exp6_pairs(euler::DataFrame, shield::DataFrame; max_boundary::Real = 0.05)
    s = shield[(shield.noise .== "BitFlip") .& (shield.criterion .== "A"), :]
    j = innerjoin(euler, s; on = [:family, :N, :r], renamecols = "_e" => "_s")
    j = j[in.(j.status_e, Ref(_GOOD_STATUS)) .& in.(j.status_s, Ref(_GOOD_STATUS)), :]
    j.gain = j.value_e ./ j.value_s
    j.mse_gain = ifelse.((j.boundary_frac_e .<= max_boundary) .& (j.boundary_frac_s .<= max_boundary),
                         j.mse_total_e ./ j.mse_total_s, NaN)
    return j
end

"""
    plot_exp6(euler, shield; save_path) -> Figure

2×3 grid, one panel per family: mean over draws of (Euler A value) / (shield A value) versus `N`
(log scale; ±1 std band; hollow markers where fewer than half the draws solved), with the simulated
MSE ratio as a dashed line where the MLE is off the box. Lines stop where the solver hit its time limit.
"""
function plot_exp6(euler::DataFrame, shield::DataFrame; save_path::Union{Nothing,AbstractString} = nothing)
    j = exp6_pairs(euler, shield)
    fig = Figure(size = _GRID_SIZE)
    for (i, family) in enumerate(FAMILIES)
        row, col = divrem(i - 1, 3) .+ (1, 1)
        d = j[j.family .== String(family), :]
        ax = Axis(fig[row, col]; xlabel = L"N", ylabel = "Euler / shield", yscale = log10,
                  title = FAMILY_TITLES[family], _xaxis(family, isempty(d) ? [2, 64] : d.N)...)
        outer_labels!(ax, row, col, 2)
        hlines!(ax, [1.0]; color = COLOR_REF, linestyle = :dash, linewidth = 0.8)
        plotted = [1.0]
        if !isempty(d)
            g = combine(groupby(d, :N), :gain => mean => :m, :gain => (v -> length(v) > 1 ? std(v) : 0.0) => :s, nrow => :n)
            sort!(g, :N)
            full = g.n .>= maximum(g.n) / 2
            f = g[full, :]
            lo, hi = _band_lo(f.m, f.s), f.m .+ f.s
            nrow(f) > 0 && band!(ax, f.N, lo, hi; color = (COLOR_BITFLIP, 0.15))
            lines!(ax, g.N, g.m; color = COLOR_BITFLIP)
            scatter!(ax, f.N, f.m; color = COLOR_BITFLIP, marker = :circle)
            nrow(g[.!full, :]) > 0 && scatter!(ax, g.N[.!full], g.m[.!full]; color = :white, strokecolor = COLOR_BITFLIP,
                                                strokewidth = 0.8, marker = :circle)
            append!(plotted, lo, hi, g.m)
            dm = d[isfinite.(d.mse_gain), :]
            if !isempty(dm)
                gm = sort!(combine(groupby(dm, :N), :mse_gain => mean => :m), :N)
                lines!(ax, gm.N, gm.m; color = COLOR_AQUA, linestyle = :dash, linewidth = 1.0)
                scatter!(ax, gm.N, gm.m; color = COLOR_AQUA, marker = :utriangle)
                append!(plotted, gm.m)
            end
        end
        # a narrow range (the star: 1.0 to 1.2) gets plain decimal ticks, not scientific notation
        lo, hi = extrema(plotted)
        if hi / lo < 1.6
            t = collect(range(ceil(lo * 10) / 10, floor(hi * 10) / 10; step = 0.1))
            ax.yticks = (t, [string(round(x, digits = 1)) for x in t])
        else
            ax.yticks = log_ticks(plotted)
        end
    end
    Legend(fig[3, 1:3],
           [noise_legend_entry(COLOR_BITFLIP, :circle),
            [LineElement(color = COLOR_AQUA, linestyle = :dash, linewidth = 1.0), MarkerElement(color = COLOR_AQUA, marker = :utriangle, markersize = 4.5)],
            LineElement(color = COLOR_REF, linestyle = :dash, linewidth = 0.8)],
           Any["A value, Euler / shield", "Simulated MSE, Euler / shield (MLE off the box)", "Ratio of 1"];
           orientation = :horizontal, tellheight = true, tellwidth = false)
    save_paper_figure(fig, save_path)
    return fig
end
