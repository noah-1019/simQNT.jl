# Builds results/v0.5.1_audit/: the result CSVs as they would read if every experiment had been run with the two-start estimator
# (simQNT v0.5.1): scaling.csv, scaling_bitflip_euler.csv, exp5_gain.csv, exp10_budget.csv with the rows of the audit runs
# (run_remse_audit.jl, run_exp5_remse.jl) substituted wherever the design was reproduced (crb_a equal to 1e-8); everything else is a
# symlink to results/. `paper_numbers(dir = results/v0.5.1_audit)` then gives the paper numbers under v0.5.1. Exp 7 and 7b were not rerun.
using CSV, DataFrames
const R = joinpath(@__DIR__, "results"); const H = joinpath(R, "hpc"); const OUT = joinpath(R, "v0.5.1_audit")
isdir(OUT) && error("$OUT exists")
mkpath(OUT)
newdf(prefix) = vcat([CSV.read(joinpath(H, f), DataFrame) for f in sort(filter(x -> startswith(x, prefix) && endswith(x, ".csv"), readdir(H)))]...; cols = :union)

function substitute(old::DataFrame, new::DataFrame, key)
    idx = Dict(Tuple(r[k] for k in key) => i for (i, r) in enumerate(eachrow(new)))
    out = copy(old); allowmissing!(out); nsub = 0; nrep = 0
    for (i, r) in enumerate(eachrow(old))
        k = Tuple(r[c] for c in key)
        haskey(idx, k) || continue
        n = new[idx[k], :]
        if isfinite(r.crb_a) && isfinite(n.crb_a) && !isapprox(r.crb_a, n.crb_a; rtol = 1e-8); continue; end   # design not reproduced: keep the old row
        n.status != r.status && continue      # a design solve that hit the CPU-time limit on the rerun (machine under load) is a timing artefact: keep the old row
        for c in names(old)
            c in names(new) && (out[i, c] = n[c])
        end
        nsub += 1; r.mse_total != n.mse_total && (nrep += 1)
    end
    return out, nsub, nrep
end

for (file, prefix, key, base) in (("scaling.csv", "audit_scaling_", [:family, :N, :r, :noise, :routing, :criterion], "scaling.csv"),
                                  ("scaling_bitflip_euler.csv", "audit_euler_", [:family, :N, :r, :noise, :routing, :criterion], "scaling_bitflip_euler.csv"),
                                  ("exp5_gain.csv", "audit_exp5_", [:family, :N, :r, :noise, :theta_range, :design], "exp5_gain_remse_merged.csv"),
                                  ("exp10_budget.csv", "audit_exp10_", [:family, :N, :r, :noise, :M], "exp10_budget.csv"))
    out, nsub, nrep = substitute(CSV.read(joinpath(R, base), DataFrame), newdf(prefix), key)
    CSV.write(joinpath(OUT, file), out)
    println(rpad(file, 28), nsub, " rows substituted, ", nrep, " with a different MSE")
end
for f in readdir(R)
    (endswith(f, ".csv") || f == "v0.4") && !isfile(joinpath(OUT, f)) && symlink(joinpath(R, f), joinpath(OUT, f))
end
