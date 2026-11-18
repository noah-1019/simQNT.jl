# Compares the audit runs of run_remse_audit.jl (v0.5.1, two-start estimator) with the original CSVs (v0.5.0), row by row on the key.
# Read-only. Writes results/remse_audit_summary.csv and prints the table.
#
#   julia --project=experiments experiments/compare_remse_audit.jl
#
# For each experiment: rows compared; rows whose design was not reproduced (crb_a differs by more than 1e-8 relative: then the MSE
# cannot be compared, column generation with optimal_inaccurate may not be deterministic); rows whose MSE changed; the median and
# the largest relative change; how many original rows had MSE > 5 x the bound and how many have it now.

using CSV, DataFrames, Statistics, Printf

const R = joinpath(@__DIR__, "results")
const H = joinpath(R, "hpc")

function read_parts(prefix)
    parts = sort(filter(f -> startswith(f, prefix) && endswith(f, ".csv"), readdir(H)))
    isempty(parts) && return nothing
    return vcat([CSV.read(joinpath(H, f), DataFrame) for f in parts]...; cols = :union)
end

function compare(name, old_path, prefix, key; mse_cols = [:mse_total], crb_col = :crb_a, extra_note = "")
    new = read_parts(prefix)
    new === nothing && return (experiment = name, status = "not run", n_old = missing, n_new = 0, compared = 0, design_not_reproduced = 0,
                               mse_changed = 0, median_rel = NaN, max_rel = NaN, over5_old = 0, over5_new = 0)
    old = CSV.read(old_path, DataFrame)
    j = innerjoin(old, new; on = key, makeunique = true, renamecols = identity => (n -> n))   # new columns get the suffix _1
    hasproperty(j, Symbol(string(crb_col), "_1")) || (j[!, Symbol(string(crb_col), "_1")] = j[!, crb_col])
    good = [isfinite(x) && isfinite(y) for (x, y) in zip(j[!, mse_cols[1]], j[!, Symbol(string(mse_cols[1]), "_1")])]
    same_design = [!(isfinite(a) && isfinite(b)) || isapprox(a, b; rtol = 1e-8) for (a, b) in zip(j[!, crb_col], j[!, Symbol(string(crb_col), "_1")])]
    cmp = j[good .& same_design, :]
    rel = Float64[]; changed = falses(nrow(cmp))
    for c in mse_cols
        o, n = cmp[!, c], cmp[!, Symbol(string(c), "_1")]
        for (k, (x, y)) in enumerate(zip(o, n))
            (isfinite(x) && isfinite(y)) || continue
            x == y && continue
            changed[k] = true
            push!(rel, abs(y - x) / max(abs(x), 1e-300))
        end
    end
    ratio(d, c) = d[!, c] ./ d[!, crb_col]
    over_old = count(>(5), filter(isfinite, ratio(cmp, mse_cols[1])))
    over_new = count(>(5), filter(isfinite, cmp[!, Symbol(string(mse_cols[1]), "_1")] ./ cmp[!, crb_col]))
    return (experiment = name, status = nrow(new) < nrow(old) ? "partial" : "complete", n_old = nrow(old), n_new = nrow(new), compared = nrow(cmp),
            design_not_reproduced = count(good .& .!same_design), mse_changed = count(changed),
            median_rel = isempty(rel) ? 0.0 : median(rel), max_rel = isempty(rel) ? 0.0 : maximum(rel), over5_old = over_old, over5_new = over_new)
end

rows = [
    compare("Exps 1-4 (scaling.csv), A and D", joinpath(R, "scaling.csv"), "audit_scaling_", [:family, :N, :r, :noise, :routing, :criterion]; mse_cols = [:mse_total, :gen_var]),
    compare("Exp 6 (bit flip, Euler)", joinpath(R, "scaling_bitflip_euler.csv"), "audit_euler_", [:family, :N, :r, :noise, :routing, :criterion]; mse_cols = [:mse_total]),
    compare("Exp 5, other arms", joinpath(R, "exp5_gain.csv"), "audit_exp5_", [:family, :N, :r, :noise, :theta_range, :design]),
    compare("Exp 7 (robustness)", joinpath(R, "exp7_robustness.csv"), "audit_exp7_", [:family, :N, :noise, :r, :kind, :param]),
    compare("Exp 10 (budget)", joinpath(R, "exp10_budget.csv"), "audit_exp10_", [:family, :N, :r, :noise, :M]),
    compare("Exp 0", joinpath(R, "exp0_mse_vs_criterion.csv"), "audit_exp0", [:noise, :design]; mse_cols = [:mse_total, :gen_var]),
]
df = DataFrame(rows)
path = joinpath(R, "remse_audit_summary.csv")
isfile(path) && error("$path exists; results are never overwritten")
CSV.write(path, df)
show(stdout, MIME("text/plain"), df; allrows = true, allcols = true); println()
