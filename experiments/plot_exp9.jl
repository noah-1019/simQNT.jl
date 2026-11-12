# Exp 9 figure from exp9_constants.csv: the optimal single-channel probe's P0 against theta, with the exact integer-n*
# prediction (1 + q^n)/2 (lines through the integer n* values; the markers are the simulation) and the universal 0.7254 of the continuous optimum. Never simulates anything.

using CSV
using DataFrames
using CairoMakie
include("plot_style.jl")

const P0_UNIVERSAL = (1 + exp(-1.5936242600400400 / 2)) / 2

function plot_exp9(d::DataFrame; save_path::Union{Nothing,AbstractString} = nothing)
    fig = Figure(size = (PAPER_WIDTH * 0.62, 250))
    ax = Axis(fig[1, 1]; xlabel = L"\theta", ylabel = L"P_0", xscale = log10, xticks = ([0.001, 0.01, 0.1], [L"10^{-3}", L"10^{-2}", L"10^{-1}"]),
              yticks = 0.5:0.1:0.8)
    hlines!(ax, [P0_UNIVERSAL]; color = COLOR_REF, linestyle = :dash, linewidth = 1.0)
    for (noise_tag, _, color, marker) in NOISE_STYLE
        s = sort(d[d.noise .== noise_tag, :], :theta)
        lines!(ax, s.theta, s.p0_pred; color, linewidth = 0.9)                            # exact prediction at the integer n*
        errorbars!(ax, s.theta, s.p0_hat, s.p0_hat .- s.p0_lo, s.p0_hi .- s.p0_hat; color)  # 95% Wilson interval (smaller than the marker)
        scatter!(ax, s.theta, s.p0_hat; color, marker, markersize = 4.5)
    end
    ylims!(ax, 0.5, 0.78)
    Legend(fig[2, 1],
           vcat([noise_legend_entry(c, m) for (_, _, c, m) in NOISE_STYLE], [LineElement(color = COLOR_REF, linestyle = :dash)]),
           Any["Bit flip", "Depolarizing", L"0.7254 = (1 + Q^\star)/2"];
           orientation = :vertical, tellheight = true, tellwidth = false)
    save_paper_figure(fig, save_path)
    return fig
end
