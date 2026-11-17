# Exp 10 figure from exp10_budget.csv: MSE / CRB versus the number of runs M (left) and the fraction of estimates on the
# edge of the parameter range (right), one line per network, mean over the draws with a +-1 std band. Never solves or simulates anything.

using Statistics
using CSV
using DataFrames
using CairoMakie
include("plot_scaling.jl")      # common.jl, plot_style.jl, FAMILY_TITLES

const EXP10_LABELS = Dict((:tree, 64) => "Tree, N = 64", (:random_sparse, 64) => "Random sparse, N = 64",
                          (:random_dense, 64) => "Random dense, N = 64", (:path, 11) => "Path, N = 11",
                          (:path, 15) => "Path, N = 15", (:path, 23) => "Path, N = 23")
const EXP10_COLORS = Dict((:tree, 64) => COLOR_BITFLIP, (:random_sparse, 64) => COLOR_AQUA, (:random_dense, 64) => COLOR_DEPOL,
                          (:path, 11) => "#8a5fd1", (:path, 15) => "#b08a1f", (:path, 23) => COLOR_REF)

function plot_exp10(df::DataFrame; save_path::Union{Nothing,AbstractString} = nothing)
    d = df[(df.status .∈ Ref(("optimal", "optimal_inaccurate", "closed_form"))) .& isfinite.(df.mse_over_crb), :]
    fig = Figure(size = (PAPER_WIDTH, 250))
    ax1 = Axis(fig[1, 1]; xlabel = L"M", ylabel = "MSE / CRB", xscale = log10, yscale = log10, title = "Empirical error over the bound")
    ax2 = Axis(fig[1, 2]; xlabel = L"M", ylabel = "Fraction of estimates on the edge", xscale = log10, title = "Estimates on the edge of the range")
    hlines!(ax1, [1.0]; color = COLOR_REF, linestyle = :dash, linewidth = 0.8)
    plotted = [1.0]
    entries, labels = Any[], Any[]
    for ((family, N), color) in sort(collect(EXP10_COLORS); by = x -> (String(x[1][1]), x[1][2]))
        s = d[(d.family .== String(family)) .& (d.N .== N), :]
        isempty(s) && continue
        g = sort(combine(groupby(s, :M), :mse_over_crb => mean => :m, :mse_over_crb => (v -> length(v) > 1 ? std(v) : 0.0) => :s,
                         :boundary_frac => mean => :b, nrow => :n), :M)
        lo, hi = max.(g.m .- g.s, g.m ./ 10), g.m .+ g.s
        band!(ax1, g.M, lo, hi; color = (color, 0.12))
        lines!(ax1, g.M, g.m; color); scatter!(ax1, g.M, g.m; color, markersize = 3.5)
        lines!(ax2, g.M, g.b; color); scatter!(ax2, g.M, g.b; color, markersize = 3.5)
        append!(plotted, lo, hi)
        push!(entries, [LineElement(color = color), MarkerElement(color = color, marker = :circle, markersize = 3.5)])
        push!(labels, EXP10_LABELS[(family, N)])
    end
    ax1.yticks = log_ticks(plotted)
    ax1.xticks = log_ticks(unique(d.M)); ax2.xticks = log_ticks(unique(d.M))
    ylims!(ax2, -0.02, 1.02)
    Legend(fig[2, 1:2], entries, labels; orientation = :horizontal, nbanks = 2, tellheight = true, tellwidth = false)
    save_paper_figure(fig, save_path)
    return fig
end
