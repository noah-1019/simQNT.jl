# Read-only summary of Exp 7b (the two-stage protocol): the numbers of Section IX-B and Appendix verify that are typed by hand in the
# paper (unknown.tex, appendix_verify.tex). Never solves or simulates anything.
#
#   julia --project=experiments experiments/summarize_exp7b.jl [file]     # default: results/exp7b_two_stage_v051.csv if present
#
# Statistic: per cell (family, N) the ratio of mean MSEs to the oracle's on the same draws and repetitions, at the budget T = 20,000;
# its standard error by the delta method (as plot_exp7.jl and summarize_exp7c.jl). "Median efficiency" in Section IX-B is the median of
# the per-run `eta` column (the second-stage design's A-efficiency at the true theta) over the Euler runs at T = 20,000.

using CSV, DataFrames, Statistics, Printf

const R7B = joinpath(@__DIR__, "results")

function cell_ratios(t::DataFrame)
    rows = NamedTuple[]
    for ((fam, N, routing), c) in pairs(groupby(t, [:family, :N, :routing]))
        o = c[c.protocol .== "oracle", :mse_total]
        mo, so = mean(o), std(o) / sqrt(length(o))
        for ((proto, f), s) in pairs(groupby(c, [:protocol, :f]))
            proto == "oracle" && continue
            m, se = mean(s.mse_total), std(s.mse_total) / sqrt(nrow(s))
            r = m / mo
            push!(rows, (family = fam, N = N, routing = routing, protocol = proto, f = f, ratio = r,
                         se = r * sqrt((se / m)^2 + (so / mo)^2), n = nrow(s)))
        end
    end
    return sort!(DataFrame(rows), [:routing, :family, :N, :protocol, :f])
end

function main(path)
    raw = CSV.read(path, DataFrame)
    hasproperty(raw, :status) || (raw.status = fill("ok", nrow(raw)))
    st = coalesce.(raw.status, "ok")
    eu_all = raw[(raw.routing .== "EulerTrail") .& (raw.protocol .== "two_stage"), :]
    failed = count(coalesce.(eu_all.status, "ok") .!= "ok")
    t = raw[(raw.T .== 20_000) .& (st .== "ok") .& isfinite.(raw.mse_total), :]
    r = cell_ratios(t)
    println("file: ", path)
    println("draws x reps: ", join(["$(k.routing) $(maximum(g.r))x$(maximum(g.rep))" for (k, g) in pairs(groupby(raw, :routing))], ", "))
    rng(v; d = 2) = isempty(v) ? "--" : string(round(minimum(v), digits = d), " to ", round(maximum(v), digits = d))
    sh = r[r.routing .== "HadamardShield", :]
    eu = r[r.routing .== "EulerTrail", :]
    sel(d, p, f) = d[(d.protocol .== p) .& (d.f .== f), :]

    println("\n--- shielded (bit flip), T = 20000 ---")
    for p in ("two_stage_isolated", "two_stage"), f in (0.02, 0.05, 0.1, 0.2)
        s = sel(sh, p, f); println(rpad("$p f=$f", 32), rng(s.ratio), "   (N>=64: ", rng(s[s.N .>= 64, :ratio]), ")")
    end
    println(rpad("uninformed_isolated (f=1)", 32), rng(sel(sh, "uninformed_isolated", 0.0).ratio))
    println(rpad("nominal (flat guess)", 32), rng(sel(sh, "nominal", 0.0).ratio))
    u = sel(sh, "uninformed", 0.0)
    println(rpad("uninformed out-and-back (f=1)", 32), "non-path ", rng(u[u.family .!= "path", :ratio]; d = 1), "; path ", rng(u[u.family .== "path", :ratio]; d = 0))
    for f in (0.1, 0.2)
        j = innerjoin(sel(sh, "two_stage_isolated", f)[:, [:family, :N, :ratio]], sel(sh, "nominal", 0.0)[:, [:family, :N, :ratio]];
                      on = [:family, :N], renamecols = "" => "_flat")
        g = j.ratio_flat ./ j.ratio
        @printf("flat guess / isolated two-stage at f=%.1f: %s (beats flat on %d of %d)\n", f, rng(g), count(g .> 1), length(g))
    end

    println("\n--- Euler (depolarizing), T = 20000 ---")
    for f in (0.02, 0.05, 0.1, 0.2)
        s = sel(eu, "two_stage", f)
        isempty(s) && continue
        e = t[(t.routing .== "EulerTrail") .& (t.protocol .== "two_stage") .& (t.f .== f), :eta]
        @printf("two_stage f=%.2f: median efficiency eta over runs %.2f (the paper's statistic); median of oracle/protocol MSE over cells %.2f; ratio %s\n",
                f, median(filter(isfinite, collect(skipmissing(e)))), median(1 ./ s.ratio), rng(s.ratio))
        for x in eachrow(s)
            @printf("    %-14s N=%2d  ratio %.2f +- %.2f  %s\n", x.family, x.N, x.ratio, x.se, abs(x.ratio - 1) <= 2x.se ? "(within 2 s.e.)" : "")
        end
    end
    println("flat guess: ", rng(sel(eu, "nominal", 0.0).ratio), ";  out-and-back f=1: ", rng(sel(eu, "uninformed", 0.0).ratio))
    ds = filter(isfinite, collect(skipmissing(raw[(raw.routing .== "EulerTrail") .& (raw.protocol .== "two_stage"), :design_seconds])))
    @printf("second-stage designs (all budgets): %d, not computed: %d; design time max %.0f s, median %.1f s\n", nrow(eu_all), failed,
            isempty(ds) ? NaN : maximum(ds), isempty(ds) ? NaN : median(ds))
    return r
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    p = !isempty(ARGS) ? ARGS[1] : (isfile(joinpath(R7B, "exp7b_two_stage_v051.csv")) ? joinpath(R7B, "exp7b_two_stage_v051.csv") :
                                    joinpath(R7B, "exp7b_two_stage.csv"))
    main(p)
end
