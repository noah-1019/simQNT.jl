# Phase F of PLAN_paper1_v3: the MSE of every optimal and naive design in the two lower depolarizing ranges of Exp 5, again, with the
# estimator of v0.5.1 (multistart), on the same designs and seeds. exp5_gain.csv is kept; this writes a new CSV.
#
#   julia --project=experiments experiments/run_exp5_remse.jl family scale      # one line -> results/hpc/exp5remse_<family>_<scale>.csv
#   julia --project=experiments experiments/run_exp5_remse.jl --merge           # -> results/exp5_gain_remse.csv
#
# For every depolarizing optimal row of exp5_gain.csv with a design (status optimal or optimal_inaccurate) the design is rebuilt exactly
# as `_exp5_cell` does (same draw, same `_solve`, same naive designs, same rounding), `crb_a` is compared with the old row (a mismatch
# is flagged in `crb_match`, never dropped: column generation with optimal_inaccurate may not be deterministic), and `mse` is rerun with
# the same `sim_rng` seed. One row per (family, N, r, theta_range, design); old and new values side by side.

include(joinpath(@__DIR__, "run_exp5.jl"))
include(joinpath(@__DIR__, "run_scaling.jl"))

const REMSE_PATH = joinpath(@__DIR__, "results", "exp5_gain_remse.csv")

function run_exp5_remse(family::Symbol, scale::Integer; old_path = EXP5_PATH, path::AbstractString, M::Integer = 20_000, R_mse::Integer = 30,
                        verbose::Bool = true)
    LinearAlgebra.BLAS.set_num_threads(1)
    noise = Depolarizing(); tag = theta_range_tag(scale); nt = String(_noise_tag(noise))
    old = CSV.read(old_path, DataFrame)
    old = old[(old.family .== String(family)) .& (old.noise .== nt) .& (old.theta_range .== tag), :]
    opt = old[(old.design .== "optimal") .& (old.status .∈ Ref(("optimal", "optimal_inaccurate"))), :]
    sort!(opt, [:N, :r])
    withcsv(path; key = (:family, :N, :r, :noise, :theta_range, :design)) do push_row!, done
        for o in eachrow(opt)
            done((String(family), o.N, o.r, nt, tag, "optimal")) && continue
            edges, terminals, θ0 = draw(family, o.N, o.r; grid = N_GRID[family])
            θ = θ0 ./ scale
            net = network(edges, terminals, θ, noise)
            t0 = time()
            design, _, _ = _solve(net, :A)
            for (label, d) in vcat([("optimal", design)], naive_designs(net, design))
                orow = old[(old.N .== o.N) .& (old.r .== o.r) .& (old.design .== label), :]
                pruned = prune(d)
                X, counts = protocol_matrix(pruned, M)
                crb_new = a_crb(net, X, counts)
                m = mse(net, X, counts, θ; R = R_mse, rng = sim_rng(family, o.N, o.r, noise, Symbol(label)))
                has = nrow(orow) == 1
                push_row!((family = String(family), N = o.N, r = o.r, noise = nt, theta_range = tag, design = label,
                           status_old = has ? orow.status[1] : "missing", status_new = label == "optimal" ? String(design.status) : "manual",
                           support_size_old = has ? orow.support_size[1] : missing, support_size_new = length(pruned.support),
                           crb_a_old = has ? orow.crb_a[1] : NaN, crb_a_new = crb_new,
                           crb_match = has && isapprox(crb_new, orow.crb_a[1]; rtol = 1e-8),
                           mse_total_old = has ? orow.mse_total[1] : NaN, mse_total_new = m.mse_total, mse_total_se_new = m.mse_total_se,
                           boundary_frac_old = has ? orow.boundary_frac[1] : NaN, boundary_frac_new = m.boundary_frac,
                           ratio_old = has ? orow.mse_total[1] / orow.crb_a[1] : NaN, ratio_new = m.mse_total / crb_new))
            end
            verbose && println(family, " N=", o.N, " r=", o.r, " ", tag, " done (", round(time() - t0; digits = 1), " s)")
        end
    end
    return nothing
end

function merge_exp5_remse(; dir = joinpath(@__DIR__, "results", "hpc"), path = REMSE_PATH)
    parts = sort(filter(f -> startswith(f, "exp5remse_") && endswith(f, ".csv"), readdir(dir)))
    isempty(parts) && error("no exp5remse_*.csv in $dir")
    isfile(path) && error("$path exists; results are never overwritten")
    df = vcat([CSV.read(joinpath(dir, f), DataFrame) for f in parts]...; cols = :union)
    CSV.write(path, df)
    println("merged ", length(parts), " files, ", nrow(df), " rows -> ", path)
    return df
end

if abspath(PROGRAM_FILE) == (@__FILE__) && !isempty(ARGS)
    if ARGS[1] == "--merge"
        merge_exp5_remse()
    else
        fam, scale = Symbol(ARGS[1]), parse(Int, ARGS[2])
        scale in (10, 100) || error("scale must be 10 or 100")
        mkpath(joinpath(@__DIR__, "results", "hpc"))
        run_exp5_remse(fam, scale; path = joinpath(@__DIR__, "results", "hpc", "exp5remse_$(fam)_$(scale).csv"))
    end
end
