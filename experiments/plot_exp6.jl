# Exp 6 figure: the routing factor, the A value under Euler routing divided by the A value if every probe were feasible, versus N.
# Reads scaling.csv (Hadamard-shielding rows), scaling_bitflip_euler.csv (bit flip under Euler routing) and
# QNT_paper/verification/outputs/routing_factor_depol_by_N.csv (depolarizing, written by routing_decomposition.jl); never solves anything.

using Statistics
using CSV
using DataFrames
using CairoMakie
include("plot_scaling.jl")      # common.jl, plot_style.jl, FAMILY_TITLES, _xaxis, _aggregate, _GRID_SIZE

# Bit flip: rows of one line paired by draw, the Euler value over the Hadamard-shielding value. With bit flip, Hadamard shielding
# makes every probe feasible, so this is also the Euler value over the unconstrained one.
function exp6_pairs(euler::DataFrame, shield::DataFrame)
    s = shield[(shield.noise .== "BitFlip") .& (shield.criterion .== "A"), :]
    j = innerjoin(euler, s; on = [:family, :N, :r], renamecols = "_e" => "_s")
    j = j[in.(j.status_e, Ref(_GOOD_STATUS)) .& in.(j.status_s, Ref(_GOOD_STATUS)), :]
    j.gain = j.value_e ./ j.value_s
    return j
end

# Depolarizing: the routing factor A_dep / A_free per draw, from routing_factor_depol_by_N.csv (rows without a solution have NaN).
function exp6_depol(depol::DataFrame)
    d = depol[in.(depol.status, Ref(_GOOD_STATUS)) .& isfinite.(depol.ratio), :]
    return rename(d, :ratio => :gain)
end

function _exp6_line!(ax, d::DataFrame, color, marker)
    isempty(d) && return Float64[]
    g = combine(groupby(d, :N), :gain => mean => :m, :gain => (v -> length(v) > 1 ? std(v) : 0.0) => :s, nrow => :n)
    sort!(g, :N)
    full = g.n .>= maximum(g.n) / 2
    f = g[full, :]
    lo, hi = _band_lo(f.m, f.s), f.m .+ f.s
    nrow(f) > 0 && band!(ax, f.N, lo, hi; color = (color, 0.15))
    lines!(ax, g.N, g.m; color)
    scatter!(ax, f.N, f.m; color, marker)
    nrow(g[.!full, :]) > 0 && scatter!(ax, g.N[.!full], g.m[.!full]; color = :white, strokecolor = color, strokewidth = 0.8, marker)
    return vcat(lo, hi, g.m)
end

"""
    plot_exp6(euler, shield, depol; save_path) -> Figure

2×3 grid, one panel per family: the routing factor versus `N` (log scale), mean over draws with a ±1 standard deviation band
(hollow markers where fewer than half the draws solved). Bit flip (blue): Euler A value over Hadamard-shielding A value, from
`euler` and `shield`. Depolarizing (orange): A value over the closed form at the depolarizing q, from `depol`
(`routing_factor_depol_by_N.csv`; pass `nothing` to plot bit flip only). Dashed line at 1.
"""
function plot_exp6(euler::DataFrame, shield::DataFrame, depol::Union{Nothing,DataFrame} = nothing;
                   save_path::Union{Nothing,AbstractString} = nothing)
    lines_ = Tuple{DataFrame,Any,Any}[(exp6_pairs(euler, shield), NOISE_STYLE[1][3], NOISE_STYLE[1][4])]
    depol === nothing || push!(lines_, (exp6_depol(depol), NOISE_STYLE[2][3], NOISE_STYLE[2][4]))
    fig = Figure(size = _GRID_SIZE)
    for (i, family) in enumerate(FAMILIES)
        row, col = divrem(i - 1, 3) .+ (1, 1)
        subs = [(l[1][l[1].family .== String(family), :], l[2], l[3]) for l in lines_]
        Ns = reduce(vcat, [d.N for (d, _, _) in subs]; init = Int[])
        ax = Axis(fig[row, col]; xlabel = L"N", ylabel = "Routing factor", yscale = log10,
                  title = FAMILY_TITLES[family], _xaxis(family, isempty(Ns) ? [2, 64] : Ns)...)
        outer_labels!(ax, row, col, 2)
        hlines!(ax, [1.0]; color = COLOR_REF, linestyle = :dash, linewidth = 0.8)
        plotted = [1.0]
        for (d, color, marker) in subs
            append!(plotted, _exp6_line!(ax, d, color, marker))
        end
        # a narrow range (the star: 1.0 to 1.2) gets plain decimal ticks, not scientific notation
        lo, hi = extrema(plotted)
        if hi / lo < 1.6
            t = collect(range(ceil(lo * 10) / 10, floor(hi * 10) / 10; step = 0.1))
            ax.yticks = (t, [string(round(x, digits = 1)) for x in t])
        else
            ax.yticks = log_ticks(plotted; plain = true)
        end
    end
    Legend(fig[3, 1:3],
           vcat([noise_legend_entry(c, m) for (_, _, c, m) in NOISE_STYLE[1:length(lines_)]], [LineElement(color = COLOR_REF, linestyle = :dash, linewidth = 0.8)]),
           vcat(Any[l for (_, l, _, _) in NOISE_STYLE[1:length(lines_)]], Any["Ratio of 1"]);
           orientation = :horizontal, tellheight = true, tellwidth = false)
    save_paper_figure(fig, save_path)
    return fig
end
