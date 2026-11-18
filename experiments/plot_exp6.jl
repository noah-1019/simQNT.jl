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

# ---------------------------------------------------------------------------------------------------------------------------------
# Fig. 11 on 40 draws (18 Nov): exp6_routing_draws40_{bitflip,depol}.csv. The point is the routing factor as the RATIO OF MEANS over the
# draws (the statistic of the \routingFactor* and \shieldGain* macros); the band is a 95% bootstrap interval of that ratio over draws
# (2000 resamples, seeded from the family, N and noise names), i.e. how well the mean is known, not how much networks differ.
using Random

function _boot_ratio(num::AbstractVector, den::AbstractVector, seed_key; B::Integer = 2000)
    rng = Xoshiro(hash(seed_key) % UInt32)
    n = length(num)
    v = Vector{Float64}(undef, B)
    for b in 1:B
        idx = rand(rng, 1:n, n)
        v[b] = sum(@view num[idx]) / sum(@view den[idx])
    end
    sort!(v)
    return v[max(1, round(Int, 0.025B))], v[min(B, round(Int, 0.975B))]
end

# one row per (family, N): ratio of means, its 95% bootstrap interval, the number of draws, and the share of draws that solved
function exp6_draws40_points(bit::DataFrame, dep::DataFrame)
    good = ("optimal", "closed_form", "optimal_inaccurate")
    sh = bit[(bit.routing .== "HadamardShield") .& (bit.status .∈ Ref(good)), [:family, :N, :r, :value]]
    eu = bit[(bit.routing .== "EulerTrail"), [:family, :N, :r, :value, :status]]
    jb = innerjoin(rename(eu, :value => :num), rename(sh, :value => :den); on = [:family, :N, :r])
    jb.ok = jb.status .== "optimal"
    dg = select(dep, :family, :N, :r, :value => :num, :A_free => :den, :status)
    dg.ok = (dg.status .∈ Ref(good)) .& isfinite.(dg.num)
    rows = NamedTuple[]
    for (noise, j) in (("BitFlip", jb), ("Depolarizing", dg)), ((fam, N), g) in pairs(groupby(j, [:family, :N]))
        o = g[g.ok, :]
        isempty(o) && continue
        lo, hi = _boot_ratio(o.num, o.den, (fam, N, noise, :boot40))
        push!(rows, (family = fam, N = N, noise = noise, ratio = sum(o.num) / sum(o.den), lo = lo, hi = hi, n = nrow(o), share = nrow(o) / nrow(g)))
    end
    return sort!(DataFrame(rows), [:noise, :family, :N])
end

function plot_exp6_draws40(bit::DataFrame, dep::DataFrame; save_path::Union{Nothing,AbstractString} = nothing)
    pts = exp6_draws40_points(bit, dep)
    fig = Figure(size = _GRID_SIZE)
    for (i, family) in enumerate(FAMILIES)
        row, col = divrem(i - 1, 3) .+ (1, 1)
        d = pts[pts.family .== String(family), :]
        ax = Axis(fig[row, col]; xlabel = L"N", ylabel = "Routing factor", yscale = log10,
                  title = FAMILY_TITLES[family], _xaxis(family, isempty(d) ? [2, 64] : d.N)...)
        outer_labels!(ax, row, col, 2)
        hlines!(ax, [1.0]; color = COLOR_REF, linestyle = :dash, linewidth = 0.8)
        plotted = [1.0]
        for (noise_tag, _, color, marker) in NOISE_STYLE
            s = sort(d[d.noise .== noise_tag, :], :N)
            isempty(s) && continue
            full = s.share .>= 0.5
            band!(ax, s.N, s.lo, s.hi; color = (color, 0.2))
            lines!(ax, s.N, s.ratio; color)
            scatter!(ax, s.N[full], s.ratio[full]; color, marker)
            any(.!full) && scatter!(ax, s.N[.!full], s.ratio[.!full]; color = :white, strokecolor = color, strokewidth = 0.8, marker)
            append!(plotted, s.lo, s.hi, s.ratio)
        end
        lo, hi = extrema(plotted)
        if hi / lo < 1.6
            t = collect(range(ceil(lo * 10) / 10, floor(hi * 10) / 10; step = 0.1))
            length(t) < 2 && (t = collect(range(ceil(lo * 20) / 20, floor(hi * 20) / 20; step = 0.05)))
            ax.yticks = (t, [string(round(x, digits = 2)) for x in t])
        else
            ax.yticks = log_ticks(plotted; plain = true)
        end
    end
    Legend(fig[3, 1:3],
           vcat([noise_legend_entry(c, m) for (_, _, c, m) in NOISE_STYLE], [PolyElement(color = (COLOR_REF, 0.25)), LineElement(color = COLOR_REF, linestyle = :dash, linewidth = 0.8)]),
           vcat(Any[l for (_, l, _, _) in NOISE_STYLE], Any["95% interval of the mean (40 draws)", "Ratio of 1"]);
           orientation = :horizontal, tellheight = true, tellwidth = false)
    save_paper_figure(fig, save_path)
    return fig
end
