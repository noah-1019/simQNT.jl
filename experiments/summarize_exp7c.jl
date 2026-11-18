# Read-only summary of Exp 7c (the two-stage protocol at low noise), PLAN_paper1_v3.md Phase 4.5. Reads
# results/exp7c_two_stage_lowtheta.csv and results/exp7b_two_stage.csv (T = 20,000, Hadamard shielding), writes
# results/exp7c_summary.csv, prints the answer table. Never solves or simulates anything.
#
#   julia --project=experiments experiments/summarize_exp7c.jl
#
# One row per (family, N, range, protocol, f): the MSE of the protocol over the MSE of the oracle on the same draws, with its
# standard error (the aggregation of `_mse_stats` in plot_exp7.jl: mean and standard error of the per-repetition squared error
# over all draws and repetitions, ratio by the delta method), and the fraction of first-stage channel estimates that were clipped
# (clip_events / N, averaged over the rows; 0 for protocols without a second stage). Standard-range rows come from Exp 7b.

using CSV, DataFrames, Statistics, Printf

const RESULTS = joinpath(@__DIR__, "results")

mse_stats(d) = (m = mean(d.mse_total), se = std(d.mse_total) / sqrt(nrow(d)))

function summarize(df::DataFrame, range_tag::AbstractString; protocols)
    rows = NamedTuple[]
    for (fam, c) in pairs(groupby(df, [:family, :N]))
        orc = mse_stats(c[c.protocol .== "oracle", :])
        for protocol in protocols
            sub = c[c.protocol .== protocol, :]
            isempty(sub) && continue
            for (f, s) in pairs(groupby(sub, :f))
                st = mse_stats(s)
                ratio = st.m / orc.m
                se = ratio * sqrt((st.se / st.m)^2 + (orc.se / orc.m)^2)
                clip = startswith(protocol, "two_stage") ? mean(s.clip_events) / fam_N(c) : 0.0
                push!(rows, (family = fam.family, N = fam.N, theta_range = range_tag, protocol = protocol, f = f.f, mse_over_oracle = ratio, se = se,
                             clip_fraction = clip, n_rows = nrow(s)))
            end
        end
    end
    return DataFrame(rows)
end
fam_N(c) = c.N[1]

function main()
    c = CSV.read(joinpath(RESULTS, "exp7c_two_stage_lowtheta.csv"), DataFrame)
    c = c[(c.T .== 20_000) .& isfinite.(c.mse_total) .& (coalesce.(c.status, "ok") .== "ok"), :]
    b = CSV.read(joinpath(RESULTS, "exp7b_two_stage.csv"), DataFrame)
    b = b[(b.T .== 20_000) .& (b.routing .== "HadamardShield") .& (b.noise .== "BitFlip") .& isfinite.(b.mse_total) .&
          (coalesce.(b.status, "ok") .== "ok"), :]
    protos = ("two_stage_isolated", "two_stage_isolated_long", "nominal", "uninformed_isolated", "uninformed_isolated_long")
    parts = DataFrame[summarize(b, "0.05-0.3"; protocols = ("two_stage_isolated", "nominal", "uninformed_isolated"))]
    for (sc, tag) in ((10, "0.005-0.03"), (100, "0.0005-0.003"))
        push!(parts, summarize(c[c.scale .== sc, :], tag; protocols = protos))
    end
    out = vcat(parts...)
    sort!(out, [:theta_range, :family, :N, :protocol, :f])
    path = joinpath(RESULTS, "exp7c_summary.csv")
    isfile(path) && error("$path exists; results are never overwritten")
    CSV.write(path, out); println("wrote ", path, " (", nrow(out), " rows)")

    # --- the answer: at f = 0.1, per range and variant, over the networks (family, N) ----------------------------------
    println("\nAt f = 0.1 (budget 20,000): MSE / oracle MSE over the 10 networks, min to max (and median)")
    rng(v) = @sprintf("%.2f to %.2f (median %.2f)", minimum(v), maximum(v), median(v))
    for tag in ("0.05-0.3", "0.005-0.03", "0.0005-0.003")
        r = out[out.theta_range .== tag, :]
        flat = r[(r.protocol .== "nominal"), :]                              # f = 0 rows
        println("range ", tag, ":")
        println("   flat guess                                   ", rng(flat.mse_over_oracle))
        u = r[r.protocol .== "uninformed_isolated", :]
        println("   uninformed isolated first stage (f = 1)      ", rng(u.mse_over_oracle))
        ul = r[r.protocol .== "uninformed_isolated_long", :]
        isempty(ul) || println("   uninformed long isolated (f = 1)             ", rng(ul.mse_over_oracle))
        for proto in ("two_stage_isolated", "two_stage_isolated_long")
            t = r[(r.protocol .== proto) .& (r.f .== 0.1), :]
            isempty(t) && continue
            j = innerjoin(t, flat[:, [:family, :N, :mse_over_oracle]]; on = [:family, :N], renamecols = "" => "_flat")
            gain = j.mse_over_oracle_flat ./ j.mse_over_oracle
            @printf("   two-stage %-26s %s;  flat guess / two-stage: %s;  two-stage beats the flat guess on %d of %d networks;  clipped channels: %.1f%% (mean)\n",
                    proto, rng(t.mse_over_oracle), rng(gain), count(gain .> 1), length(gain), 100 * mean(t.clip_fraction))
        end
    end
    println("\nClipped first-stage channels (fraction of channels, mean over networks), by f")
    for tag in ("0.05-0.3", "0.005-0.03", "0.0005-0.003"), proto in ("two_stage_isolated", "two_stage_isolated_long")
        r = out[(out.theta_range .== tag) .& (out.protocol .== proto), :]
        isempty(r) && continue
        g = sort(combine(groupby(r, :f), :clip_fraction => mean => :clip, :clip_fraction => maximum => :max), :f)
        println(rpad(tag, 14), rpad(proto, 26), join([@sprintf("f=%.2f: %.1f%% (max %.1f%%)", x.f, 100x.clip, 100x.max) for x in eachrow(g)], "   "))
    end
    println("\nPer family at f = 0.1 (two-stage / oracle MSE; first the n = 2 variant, then the long variant; flat guess in brackets)")
    for tag in ("0.05-0.3", "0.005-0.03", "0.0005-0.003")
        r = out[out.theta_range .== tag, :]
        for (fam, g) in pairs(groupby(r, [:family, :N]))
            v(p; f = 0.1) = (x = g[(g.protocol .== p) .& (g.f .== f), :]; isempty(x) ? NaN : x.mse_over_oracle[1])
            @printf("   %-12s %-14s N=%2d   n=2: %6.2f   long: %6.2f   [flat %.2f]   f=1 n=2: %.2f  f=1 long: %.2f   clip(n=2) %.0f%%\n", tag, fam.family, fam.N,
                    v("two_stage_isolated"), v("two_stage_isolated_long"), v("nominal"; f = 0.0), v("uninformed_isolated"; f = 0.0), v("uninformed_isolated_long"; f = 0.0),
                    100 * (x = g[(g.protocol .== "two_stage_isolated") .& (g.f .== 0.1), :]; isempty(x) ? NaN : x.clip_fraction[1]))
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && main()
