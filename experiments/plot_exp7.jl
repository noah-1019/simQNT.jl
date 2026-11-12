# Exp 7 and 7b figures, from exp7_robustness.csv and exp7b_two_stage.csv (never solves anything):
#   exp7_robustness.pdf  efficiency of a design made at a wrong theta, versus the common error delta (5 families) and versus
#                        the independent error sigma (6th panel); small N solid, large N dashed; dotted = 1 / Proposition 6's
#                        bound, the efficiency the proposition guarantees (bit flip, shield)
#   exp7b_two_stage.pdf  MSE of the two-stage protocol relative to the oracle versus the first-stage fraction f; the point at
#                        f = 1 is the uninformed protocol; one row per noise model; aqua = the shield-aware first stage

using Statistics
using CSV
using DataFrames
using CairoMakie
include("plot_scaling.jl")      # common.jl, plot_style.jl, FAMILY_TITLES, _GRID_SIZE

const EXP7_FAMILIES = (:star, :tree, :dumbbell, :random_sparse, :path)
const _OK7 = ("closed_form", "optimal", "optimal_inaccurate")
_ok7(d) = d[(d.status .∈ Ref(_OK7)) .& isfinite.(d.eta), :]

function plot_exp7(df::DataFrame; save_path::Union{Nothing,AbstractString} = nothing)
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
                lines!(ax, xi, yi; color = COLOR_AQUA, linestyle = ls); scatter!(ax, xi, yi; color = COLOR_AQUA, marker = :utriangle, markersize = 3.5)
                errorbars!(ax, xi, yi, min.(ei, 0.9 .* yi), ei; color = COLOR_AQUA)
                append!(plotted, yi)
            end
            nom, _ = ratio(_mse_stats(cn[cn.protocol .== "nominal", :]))
            hlines!(ax, [nom]; color = COLOR_REF, linestyle = :dot, linewidth = 0.8)
            append!(plotted, ys, [nom])
        end
        hlines!(ax, [1.0]; color = COLOR_REF, linestyle = :dash, linewidth = 0.8)
        ax.yticks = log_ticks(plotted)
    end
    Legend(fig[3, 1:5], [noise_legend_entry(c, m) for (_, _, c, m) in NOISE_STYLE] ∪ [[LineElement(color = COLOR_AQUA), MarkerElement(color = COLOR_AQUA, marker = :utriangle, markersize = 3.5)],
                                                                                            LineElement(color = COLOR_REF, linestyle = :dash), LineElement(color = COLOR_REF, linestyle = :dot)],
           Any["Bit flip, out-and-back first stage", "Depolarizing", "Bit flip, isolated first stage", "Oracle (= 1)", "Nominal design (θ = 0.175)"]; orientation = :horizontal, nbanks = 2, tellheight = true, tellwidth = false)
    save_paper_figure(fig, save_path)
    return fig
end
