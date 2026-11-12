# Exp 11 figure from exp11_multicast.csv: the ratio  tr F^-1 (unicast, n* crossings) / tr F^-1 (multicast)  versus N under the
# three ways of counting the budget. Below 1 unicast is better. One panel per theta range; solid = IE with a global GHZ
# measurement (the best case of the multicast protocols), dashed = RI with the A-optimal root allocation (local measurements
# only). Never computes a bound itself.

using Statistics
using CSV
using DataFrames
using CairoMakie
include("plot_style.jl")

const EXP11_RANGES = (("0.05-0.3", L"\theta \in [0.05, 0.3]"), ("0.005-0.03", L"\theta \in [0.005, 0.03]"), ("0.0005-0.003", L"\theta \in [0.0005, 0.003]"))
const EXP11_BUDGETS = ((:A_state, "Per state", COLOR_BITFLIP), (:A_qubit, "Per qubit", COLOR_AQUA), (:A_use, "Per channel use", COLOR_DEPOL))

function plot_exp11(df::DataFrame; save_path::Union{Nothing,AbstractString} = nothing)
    m = combine(groupby(df, [:N, :theta_range, :protocol]), :A_state => mean => :A_state, :A_qubit => mean => :A_qubit, :A_use => mean => :A_use)
    fig = Figure(size = (PAPER_WIDTH, 215))
    for (i, (rg, title)) in enumerate(EXP11_RANGES)
        ax = Axis(fig[1, i]; xlabel = L"N", ylabel = "Unicast / multicast", xscale = log10, yscale = log10, title,
                  xticks = ([3, 8, 16, 64], ["3", "8", "16", "64"]))
        i > 1 && (ax.ylabelvisible = false)
        hlines!(ax, [1.0]; color = COLOR_REF, linestyle = :dash, linewidth = 0.8)
        plotted = [1.0]
        for (col, _, color) in EXP11_BUDGETS, (mc, ls, marker) in (("IE", :solid, :circle), ("RI_Aopt", :dash, :rect))
            pts = Tuple{Int,Float64}[]
            for N in sort(unique(m.N))
                u = m[(m.N .== N) .& (m.theta_range .== rg) .& (m.protocol .== "unicast"), col]
                c = m[(m.N .== N) .& (m.theta_range .== rg) .& (m.protocol .== mc), col]
                (isempty(u) || isempty(c)) || push!(pts, (N, u[1] / c[1]))
            end
            lines!(ax, first.(pts), last.(pts); color, linestyle = ls)
            scatter!(ax, first.(pts), last.(pts); color, marker, markersize = 3.2)
            append!(plotted, last.(pts))
        end
        ax.yticks = log_ticks(plotted)
    end
    Legend(fig[2, 1:3],
           vcat([[LineElement(color = c)] for (_, _, c) in EXP11_BUDGETS],
                [LineElement(color = COLOR_REF, linestyle = :solid), LineElement(color = COLOR_REF, linestyle = :dash)]),
           Any[l for (_, l, _) in EXP11_BUDGETS] |> x -> vcat(x, Any["Global GHZ measurement (IE)", "Local measurements only (RI)"]);
           orientation = :horizontal, nbanks = 2, tellheight = true, tellwidth = false)
    save_paper_figure(fig, save_path)
    return fig
end
