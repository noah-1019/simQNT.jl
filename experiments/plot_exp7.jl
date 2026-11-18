# Exp 7 and 7b figures, from exp7_robustness.csv and exp7b_two_stage.csv (never solves anything):
#   exp7_robustness.pdf           single-column, two panels: efficiency of a design made at a wrong theta, averaged over all networks
#                                 and draws, versus (a) the common error delta and (b) the independent error sigma; one line per noise
#                                 model, band = lowest to highest of the per-network means, dotted = 1 / Proposition 6's bound (bit
#                                 flip, Hadamard shielding). The plotted points are the `\robustEta*` macros of paper_numbers.jl.
#   exp7_robustness_by_family.pdf the same data one panel per family (not in the paper; kept to check the per-family claims in the text)
#   exp7b_two_stage.pdf           MSE of the two-stage protocol relative to the oracle versus the first-stage fraction f; the point at
#                                 f = 1 (the whole budget on the first stage, no second stage) is plotted for both first stages;
#                                 one row per noise model; aqua = the isolated first stage (bit flip, Hadamard shielding)

using Statistics
using CSV
using DataFrames
using CairoMakie
include("plot_scaling.jl")      # common.jl, plot_style.jl, FAMILY_TITLES, _GRID_SIZE

const EXP7_FAMILIES = (:star, :tree, :dumbbell, :random_sparse, :path)
const _OK7 = ("closed_form", "optimal", "optimal_inaccurate")
_ok7(d) = d[(d.status .∈ Ref(_OK7)) .& isfinite.(d.eta), :]

function plot_exp7_by_family(df::DataFrame; save_path::Union{Nothing,AbstractString} = nothing)
    d = _ok7(df)
    fig = Figure(size = (PAPER_WIDTH, 330))
    for (i, family) in enumerate(EXP7_FAMILIES)
        row, col = divrem(i - 1, 3) .+ (1, 1)
        ax = Axis(fig[row, col]; xlabel = L"\delta", ylabel = "Efficiency", title = FAMILY_TITLES[family], xticks = [-0.5, 0, 0.5])
        outer_labels!(ax, row, col, 2)
        c = d[(d.family .== String(family)) .& (d.kind .== "common"), :]
        Ns = sort(unique(c.N))
        for (noise_tag, _, color, marker) in NOISE_STYLE, (j, N) in enumerate(Ns)
            s = sort(combine(groupby(c[(c.noise .== noise_tag) .& (c.N .== N), :], :param), :eta => mean => :eta), :param)
            isempty(s) && continue
            lines!(ax, s.param, s.eta; color, linestyle = j == 1 ? :solid : :dash)
            scatter!(ax, s.param, s.eta; color, marker, markersize = 3.5)
            if noise_tag == "BitFlip" && j == length(Ns)          # the proposition's guarantee, largest N
                b = sort(combine(groupby(c[(c.noise .== "BitFlip") .& (c.N .== N) .& .!isnan.(c.bound), :], :param), :bound => (x -> mean(1 ./ x)) => :g), :param)
                isempty(b) || lines!(ax, b.param, b.g; color = COLOR_BITFLIP, linestyle = :dot, linewidth = 1.0)
            end
        end
        ylims!(ax, 0, 1.03)
    end
    ax = Axis(fig[2, 3]; xlabel = L"\sigma", ylabel = "Efficiency", title = "Independent error", xticks = [0.1, 0.25, 0.5])
    outer_labels!(ax, 2, 3, 2)
    ind = d[d.kind .== "indep", :]
    for (noise_tag, _, color, marker) in NOISE_STYLE
        s = sort(combine(groupby(ind[ind.noise .== noise_tag, :], :param), :eta => mean => :eta), :param)
        isempty(s) && continue
        lines!(ax, s.param, s.eta; color); scatter!(ax, s.param, s.eta; color, marker, markersize = 3.5)
    end
    ylims!(ax, 0, 1.03)
    Legend(fig[3, 1:3], vcat([noise_legend_entry(c, m) for (_, _, c, m) in NOISE_STYLE],
                             [LineElement(color = COLOR_REF, linestyle = :solid), LineElement(color = COLOR_REF, linestyle = :dash),
                              LineElement(color = COLOR_BITFLIP, linestyle = :dot)]),
           Any["Bit flip", "Depolarizing", "Smaller N", "Larger N", "Proposition 6 guarantee"];
           orientation = :horizontal, nbanks = 1, tellheight = true, tellwidth = false)
    save_paper_figure(fig, save_path)
    return fig
end

# One line per (noise, kind): at each design point the mean of `eta` over every row (the `pt` of paper_numbers.jl), the lowest and
# highest of the per-network means (a network = family and N), and the mean of 1 / bound on the bit-flip shielded rows.
function exp7_points(d::DataFrame, kind::AbstractString)
    k = d[d.kind .== kind, :]
    out = Dict{String,NamedTuple}()
    for (noise_tag, _, _, _) in NOISE_STYLE
        s = k[k.noise .== noise_tag, :]
        isempty(s) && continue
        mean_all = sort(combine(groupby(s, :param), :eta => mean => :eta), :param)
        per_net = combine(groupby(s, [:param, :family, :N]), :eta => mean => :eta)
        rng = sort(combine(groupby(per_net, :param), :eta => minimum => :lo, :eta => maximum => :hi), :param)
        g = s[(s.routing .== "HadamardShield") .& .!isnan.(s.bound), :]
        guar = noise_tag == "BitFlip" && !isempty(g) ?
               sort(combine(groupby(g, :param), :bound => (x -> mean(1 ./ x)) => :g), :param) : nothing
        out[noise_tag] = (x = mean_all.param, y = mean_all.eta, lo = rng.lo, hi = rng.hi, guar = guar)
    end
    return out
end

function plot_exp7(df::DataFrame; save_path::Union{Nothing,AbstractString} = nothing)
    d = _ok7(df)
    fig = Figure(size = (COLUMN_WIDTH, 175))
    panels = (("common", L"\delta", "(a) Common error", [-0.5, 0, 0.5]), ("indep", L"\sigma", "(b) Independent error", [0.1, 0.25, 0.5]))
    for (col, (kind, xlabel, title, xticks)) in enumerate(panels)
        ax = Axis(fig[1, col]; xlabel, ylabel = col == 1 ? "Efficiency" : "", title, xticks)
        col == 2 && hideydecorations!(ax; grid = false)
        pts = exp7_points(d, kind)
        for (noise_tag, _, color, marker) in NOISE_STYLE
            haskey(pts, noise_tag) || continue
            p = pts[noise_tag]
            band!(ax, p.x, p.lo, p.hi; color = (color, 0.15))
            lines!(ax, p.x, p.y; color); scatter!(ax, p.x, p.y; color, marker, markersize = 3.5)
            p.guar === nothing || lines!(ax, p.guar.param, p.guar.g; color = COLOR_BITFLIP, linestyle = :dot, linewidth = 1.0)
        end
        ylims!(ax, 0, 1.03)
    end
    linkyaxes!(fig.content[1], fig.content[2])
    Legend(fig[2, 1:2], vcat([noise_legend_entry(c, m) for (_, _, c, m) in NOISE_STYLE],
                             [LineElement(color = COLOR_BITFLIP, linestyle = :dot),
                              PolyElement(color = (COLOR_REF, 0.25))]),
           Any["Bit flip", "Depolarizing", "Proposition 6 guarantee", "Range over networks"];
           orientation = :horizontal, nbanks = 2, tellheight = true, tellwidth = false, colgap = 6)
    save_paper_figure(fig, save_path)
    return fig
end

# MSE and its standard error (over repetitions and draws) of one protocol; the ratio to the oracle by the delta method.
function _mse_stats(d)
    m = mean(d.mse_total); se = std(d.mse_total) / sqrt(nrow(d))
    return (m = m, se = se)
end

function plot_exp7b(df::DataFrame; T = 20_000, save_path::Union{Nothing,AbstractString} = nothing)
    d = df[(df.T .== T) .& isfinite.(df.mse_total), :]
    fig = Figure(size = (PAPER_WIDTH, 300))
    for (row, (noise_tag, noise_label, color, marker)) in enumerate(NOISE_STYLE), (col, family) in enumerate(EXP7_FAMILIES)
        ax = Axis(fig[row, col]; xlabel = L"f", ylabel = "MSE / oracle MSE", xscale = log10, yscale = log10,
                  title = row == 1 ? FAMILY_TITLES[family] : "", xticks = ([0.02, 0.1, 1.0], ["0.02", "0.1", "1"]))
        outer_labels!(ax, row, col, 2)
        c = d[(d.family .== String(family)) .& (d.noise .== noise_tag), :]
        plotted = [1.0]
        for (j, N) in enumerate(sort(unique(c.N)))
            cn = c[c.N .== N, :]
            orc = _mse_stats(cn[cn.protocol .== "oracle", :])
            ratio(s) = (s.m / orc.m, s.m / orc.m * sqrt((s.se / s.m)^2 + (orc.se / orc.m)^2))
            xs, ys, es = Float64[], Float64[], Float64[]
            for f in sort(unique(cn[cn.protocol .== "two_stage", :f]))
                r, e = ratio(_mse_stats(cn[(cn.protocol .== "two_stage") .& (cn.f .== f), :]))
                push!(xs, f); push!(ys, r); push!(es, e)
            end
            r, e = ratio(_mse_stats(cn[cn.protocol .== "uninformed", :])); push!(xs, 1.0); push!(ys, r); push!(es, e)
            ls = j == 1 ? :solid : :dash
            lines!(ax, xs, ys; color, linestyle = ls); scatter!(ax, xs, ys; color, marker, markersize = 3.5)
            errorbars!(ax, xs, ys, min.(es, 0.9 .* ys), es; color)             # lower end kept positive on the log axis
            # the shield-aware first stage (bit flip only): same axes, aqua
            iso = cn[cn.protocol .== "two_stage_isolated", :]
            if !isempty(iso)
                fi = sort(unique(iso.f)); xi, yi, ei = Float64[], Float64[], Float64[]
                for f in fi
                    r2, e2 = ratio(_mse_stats(iso[iso.f .== f, :])); push!(xi, f); push!(yi, r2); push!(ei, e2)
                end
                u1 = cn[cn.protocol .== "uninformed_isolated", :]                      # f = 1: the whole budget on the isolated first stage
                if !isempty(u1)
                    r2, e2 = ratio(_mse_stats(u1)); push!(xi, 1.0); push!(yi, r2); push!(ei, e2)
                end
                lines!(ax, xi, yi; color = COLOR_AQUA, linestyle = ls); scatter!(ax, xi, yi; color = COLOR_AQUA, marker = :utriangle, markersize = 3.5)
                errorbars!(ax, xi, yi, min.(ei, 0.9 .* yi), ei; color = COLOR_AQUA)
                append!(plotted, yi)
            end
            nom, _ = ratio(_mse_stats(cn[cn.protocol .== "nominal", :]))
            hlines!(ax, [nom]; color = COLOR_REF, linestyle = :dot, linewidth = 0.8)
            append!(plotted, ys, [nom])
        end
        hlines!(ax, [1.0]; color = COLOR_REF, linestyle = :dash, linewidth = 0.8)
        ax.yticks = log_ticks(plotted; plain = true)
    end
    Legend(fig[3, 1:5], [noise_legend_entry(c, m) for (_, _, c, m) in NOISE_STYLE] ∪ [[LineElement(color = COLOR_AQUA), MarkerElement(color = COLOR_AQUA, marker = :utriangle, markersize = 3.5)],
                                                                                            LineElement(color = COLOR_REF, linestyle = :dash), LineElement(color = COLOR_REF, linestyle = :dot)],
           Any["Bit flip, out-and-back first stage", "Depolarizing", "Bit flip, isolated first stage", "Oracle (= 1)", "Flat guess (θ = 0.175)"]; orientation = :horizontal, nbanks = 2, tellheight = true, tellwidth = false)
    save_paper_figure(fig, save_path)
    return fig
end
