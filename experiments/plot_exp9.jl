# Exp 9 figure (Fig. 5) from exp9_constants_dense.csv (18 Nov; exp9_constants.csv is the older 10-point run): the optimal single-channel
# probe's frequency of 0 against theta. Markers: the simulation (2e6 runs per point) with its 95% Wilson interval. Thin lines: the exact
# prediction (1 + q^{n*})/2 at the integer optimum n* = simQNT.best_length(q) that the designs use, drawn on a dense theta grid (a
# formula, not a simulation); at high theta n* is a small integer, so the prediction moves away from 0.7254 in steps. Dashed: the
# universal 0.7254 = (1 + Q*)/2 of the continuous optimum. Never simulates anything.

using CSV
using DataFrames
using CairoMakie
using simQNT
include("plot_style.jl")

const P0_UNIVERSAL = (1 + exp(-1.5936242600400400 / 2)) / 2

# the prediction at the integer optimum, on a dense grid up to the largest simulated theta of each noise model
function exp9_prediction(noise, θmax_plot; n = 3000)
    θs = exp.(range(log(1e-3), log(θmax_plot), length = n))
    ns = [simQNT.best_length(simQNT.shrink(noise, θ)) for θ in θs]
    p = [(1 + simQNT.shrink(noise, θ)^k) / 2 for (θ, k) in zip(θs, ns)]
    # break the line where n* jumps, so each integer n* is its own segment (no vertical connectors)
    xs, ys = Float64[], Float64[]
    for i in eachindex(θs)
        i > 1 && ns[i] != ns[i-1] && (push!(xs, NaN); push!(ys, NaN))
        push!(xs, θs[i]); push!(ys, p[i])
    end
    return xs, ys
end

function plot_exp9(d::DataFrame; save_path::Union{Nothing,AbstractString} = nothing)
    fig = Figure(size = (PAPER_WIDTH * 0.62, 250))
    ax = Axis(fig[1, 1]; xlabel = L"\theta", ylabel = L"P_0", xscale = log10, yticks = 0.5:0.1:0.8)
    hlines!(ax, [P0_UNIVERSAL]; color = COLOR_REF, linestyle = :dash, linewidth = 1.0)
    for (noise_tag, _, color, marker) in NOISE_STYLE
        s = sort(d[d.noise .== noise_tag, :], :theta)
        isempty(s) && continue
        θs, p = exp9_prediction(noise_tag == "BitFlip" ? BitFlip() : Depolarizing(), maximum(s.theta))
        lines!(ax, θs, p; color = (color, 0.6), linewidth = 0.6)                                          # exact prediction at the integer n*
        errorbars!(ax, s.theta, s.p0_hat, s.p0_hat .- s.p0_lo, s.p0_hi .- s.p0_hat; color, whiskerwidth = 2)  # 95% Wilson interval
        scatter!(ax, s.theta, s.p0_hat; color, marker, markersize = 3.5)
    end
    ax.xticks = ([0.001, 0.01, 0.1], ["0.001", "0.01", "0.1"])
    ylims!(ax, 0.5, 0.86)
    Legend(fig[2, 1],
           vcat([noise_legend_entry(c, m) for (_, _, c, m) in NOISE_STYLE],
                [LineElement(color = COLOR_REF, linewidth = 0.7), LineElement(color = COLOR_REF, linestyle = :dash)]),
           Any["Bit flip (simulated)", "Depolarizing (simulated)", L"Predicted, $(1+q^{n^\star})/2$ at the integer $n^\star$", L"0.7254 = (1 + Q^\star)/2"];
           orientation = :vertical, nbanks = 2, tellheight = true, tellwidth = false)
    save_paper_figure(fig, save_path)
    return fig
end
