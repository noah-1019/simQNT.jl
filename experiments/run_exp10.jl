# Exp 10: does MSE / CRB approach 1 as the shot budget grows? Depolarizing, A-optimal designs, Euler routing.
#
#   julia --project=experiments experiments/run_exp10.jl [family N]      # -> results/exp10_budget.csv (one cell: results/hpc/exp10_<family>_<N>.csv)
#   julia --project=experiments experiments/run_exp10.jl --merge
#
# Cells: tree, random sparse, random dense at N = 64 and path at N = 11, 15, 23; r = 1..10 draws of v0.4;
# M in {2, 8, 32, 128} x 1e4 (and 5.12e6 on the path); R = 30 simulated repetitions per (cell, M). `mse` gives the MSE and its
# interval. The design is solved once per (cell, r), rounded to M shots for each M, scored by the bound of the ROUNDED
# protocol (`crb_a`, theta units) and by the simulation. `chan_sd_max` is the largest per-channel CRB standard deviation
# sqrt([F^-1]_ii / c) of the protocol, to compare with the width 0.25 of the theta range (experiments/CLAUDE.md: where on the path the
# bound becomes informative).

include(joinpath(@__DIR__, "run_scaling.jl"))     # common.jl, _solve, _cpu_seconds

const EXP10_PATH = joinpath(@__DIR__, "results", "exp10_budget.csv")
const EXP10_CELLS = ((:tree, 64), (:random_sparse, 64), (:random_dense, 64), (:path, 11), (:path, 15), (:path, 23))
const EXP10_M = (20_000, 80_000, 320_000, 1_280_000)
const EXP10_M_PATH_EXTRA = 5_120_000

function run_exp10(; cells = EXP10_CELLS, Ms = EXP10_M, M_path_extra = EXP10_M_PATH_EXTRA, R_θ::Integer = 10, R_mse::Integer = 30,
                     design_time_limit::Real = 600.0, path::AbstractString = EXP10_PATH, verbose::Bool = true)
    LinearAlgebra.BLAS.set_num_threads(1)
    noise = Depolarizing()
    withcsv(path; key = (:family, :N, :r, :M)) do push_row!, done
        for (family, N) in cells, r in 1:R_θ
            edges, terminals, θ = draw(family, N, r)
            net = network(edges, terminals, θ, noise)
            q = shrink.(Ref(noise), θ)
            budgets = family == :path && M_path_extra > 0 ? (Ms..., M_path_extra) : Ms
            all(done((String(family), N, r, M)) for M in budgets) && continue
            tc = 0.0; t = 0.0; design = nothing; status = :failed
            try
                c0 = _cpu_seconds()
                t = @elapsed design, _, _ = _solve(net, :A)
                tc = _cpu_seconds() - c0
                status = tc > design_time_limit ? :timeout : design.status
            catch
            end
            if status in (:timeout, :failed)
                push_row!((family = String(family), N = N, r = r, noise = "Depolarizing", M = first(budgets), status = String(status),
                           design_cpu_seconds = tc, support_size = missing, crb_a = NaN, chan_sd_max = NaN, mse_total = NaN, mse_total_se = NaN,
                           mse_total_lo = NaN, mse_total_hi = NaN, mse_over_crb = NaN, boundary_frac = NaN, n_fail = missing, mse_seconds = NaN))
                continue
            end
            pruned = prune(design)
            for M in budgets
                done((String(family), N, r, M)) && continue
                X, counts = protocol_matrix(pruned, M)
                crb = a_crb(net, X, counts)
                F = qfim(X, counts, q)
                chan_sd = sqrt(maximum(diag(inv(Symmetric(Matrix(F))))) / fisher_scale(noise))
                ms = @elapsed m = mse(net, X, counts, θ; R = R_mse, rng = sim_rng(family, N, r, noise, Symbol("exp10_$M")))
                push_row!((family = String(family), N = N, r = r, noise = "Depolarizing", M = M, status = String(status),
                           design_cpu_seconds = tc, support_size = length(pruned.support), crb_a = crb, chan_sd_max = chan_sd,
                           mse_total = m.mse_total, mse_total_se = m.mse_total_se, mse_total_lo = m.mse_total_lo, mse_total_hi = m.mse_total_hi,
                           mse_over_crb = m.mse_total / crb, boundary_frac = m.boundary_frac, n_fail = m.n_fail, mse_seconds = ms))
            end
            verbose && println(family, " N=", N, " r=", r, " status=", status, " design ", round(tc, digits = 1), " s")
        end
    end
    return CSV.read(path, DataFrame)
end

function merge_exp10(; dir = joinpath(@__DIR__, "results", "hpc"), path = EXP10_PATH)
    parts = sort(filter(f -> startswith(f, "exp10_") && endswith(f, ".csv"), readdir(dir)))
    isempty(parts) && error("no exp10_*.csv in $dir")
    df = vcat([CSV.read(joinpath(dir, f), DataFrame) for f in parts]...; cols = :union)
    CSV.write(path, df)
    println("merged ", length(parts), " files, ", nrow(df), " rows -> ", path)
    return df
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    if !isempty(ARGS) && ARGS[1] == "--merge"
        merge_exp10()
    elseif length(ARGS) >= 2
        fam, N = Symbol(ARGS[1]), parse(Int, ARGS[2])
        mkpath(joinpath(@__DIR__, "results", "hpc"))
        run_exp10(; cells = ((fam, N),), path = joinpath(@__DIR__, "results", "hpc", "exp10_$(fam)_$(N).csv"))
    else
        run_exp10()
    end
end
