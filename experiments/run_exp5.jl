# Exp 5: gain of the A-optimal design over the naive designs of naive_designs.jl, versus N, for each family, noise
# model and noise strength (A2: the standard theta range and two low-noise ranges that share its graphs and random
# variates, theta/10 and theta/100).
#
#   julia --project=experiments experiments/run_exp5.jl family noise scale   # one line -> results/hpc/exp5_<family>_<noise>_<scale>.csv
#   julia --project=experiments experiments/run_exp5.jl --merge              # results/hpc/exp5_*.csv -> results/exp5_gain.csv
#
# One line per process (CPU-time limit on the design solve, as in run_scaling). `scale` is 1, 10 or 100.

include(joinpath(@__DIR__, "run_scaling.jl"))     # common.jl, _solve, _cpu_seconds
include(joinpath(@__DIR__, "naive_designs.jl"))

const EXP5_PATH = joinpath(@__DIR__, "results", "exp5_gain.csv")
const THETA_SCALES = (1, 10, 100)
theta_range_tag(scale) = scale == 1 ? "0.05-0.3" : scale == 10 ? "0.005-0.03" : "0.0005-0.003"

# All designs of one (family, N, r, noise, scale) cell: the optimal one and the naive ones, as rows.
# Throws if a design is infeasible or does not span R^N (the test suite's property, checked on every real cell).
function _exp5_cell(family, N, r, noise, scale, net, θ; M, R_mse, design_time_limit)
    tag = theta_range_tag(scale)
    base = (family = String(family), N = N, r = r, noise = String(_noise_tag(noise)),
            routing = String(nameof(typeof(net.routing))), theta_range = tag, theta_mean = mean(θ))
    t = 0.0; tc = 0.0; design = nothing; rounds = 0; status = :failed; err = ""
    try
        c0 = _cpu_seconds()
        t = @elapsed design, rounds, _ = _solve(net, :A)
        tc = _cpu_seconds() - c0
        status = tc > design_time_limit ? :timeout : design.status
    catch e
        err = sprint(showerror, e)
    end
    if status in (:timeout, :failed)
        return [merge(base, (design = "optimal", status = String(status), design_seconds = t, design_cpu_seconds = tc,
                             rounds = rounds, support_size = missing, value = NaN, crb_a = NaN, crb_d = NaN,
                             crb_a_ratio = NaN, mse_total = NaN, mse_total_se = NaN, gen_var = NaN, boundary_frac = NaN,
                             mse_seconds = NaN, sensing_per_shot = NaN, hops_per_shot = NaN, max_hops = missing, err = err))]
    end
    rows = NamedTuple[]
    crb_opt = NaN
    for (label, d) in vcat([("optimal", design)], naive_designs(net, design))
        pruned = prune(d)
        sup = pruned.support
        all(feasible(net, pruned.X[k, :]) for k in sup) || error("$label: infeasible probe in the support")
        rank(Float64.(pruned.X[sup, :])) == N || error("$label: support does not span R^N")
        X, counts = protocol_matrix(pruned, M)
        crb_a_val = a_crb(net, X, counts); crb_d_val = d_crb(net, X, counts)
        label == "optimal" && (crb_opt = crb_a_val)
        cost = simQNT.protocol_cost(net, X, counts)
        ms = @elapsed m = mse(net, X, counts, θ; R = R_mse, rng = sim_rng(family, N, r, noise, Symbol(label)))
        push!(rows, merge(base, (design = label, status = label == "optimal" ? String(status) : "manual",
                                 design_seconds = label == "optimal" ? t : 0.0, design_cpu_seconds = label == "optimal" ? tc : 0.0,
                                 rounds = rounds, support_size = length(sup), value = a_value(d, noise),
                                 crb_a = crb_a_val, crb_d = crb_d_val, crb_a_ratio = crb_a_val / crb_opt,
                                 mse_total = m.mse_total, mse_total_se = m.mse_total_se, gen_var = m.gen_var,
                                 boundary_frac = m.boundary_frac, mse_seconds = ms,
                                 sensing_per_shot = cost.sensing_per_shot, hops_per_shot = cost.hops_per_shot,
                                 max_hops = cost.max_hops, err = "")))
    end
    return rows
end

"""
    run_exp5(; families, N_grid, noises, scales, R_θ, R_mse, M, design_time_limit, path, overwrite, verbose) -> DataFrame

Rows: optimal, seed_uniform, single_pass, fixed_n2 (shield only), opt_support_uniform. Resumable (key = family, N, r,
noise, theta_range, design); a line stops at the first N where a draw's optimal design times out or fails.
"""
function run_exp5(; families = FAMILIES, N_grid = N_GRID, noises = (BitFlip(), Depolarizing()), scales = THETA_SCALES,
                    R_θ::Integer = 10, R_mse::Integer = 30, M::Integer = 20_000, design_time_limit::Real = 300.0,
                    path::AbstractString = EXP5_PATH, overwrite::Bool = false, verbose::Bool = true)
    LinearAlgebra.BLAS.set_num_threads(1)
    dead = Set{Tuple{String,String,String}}()
    if !overwrite && isfile(path)
        for row in eachrow(CSV.read(path, DataFrame))
            row.design == "optimal" && row.status in ("timeout", "failed") && push!(dead, (row.family, row.noise, row.theta_range))
        end
    end
    withcsv(path; key = (:family, :N, :r, :noise, :theta_range, :design), overwrite) do push_row!, done
        for family in families, noise in noises, scale in scales
            noise_tag = String(_noise_tag(noise)); tag = theta_range_tag(scale)
            (String(family), noise_tag, tag) in dead && continue
            for N in sort(N_grid[family])
                bad = false
                for r in 1:R_θ
                    done((String(family), N, r, noise_tag, tag, "optimal")) && continue
                    edges, terminals, θ0 = draw(family, N, r; grid = N_grid[family])
                    θ = θ0 ./ scale
                    net = network(edges, terminals, θ, noise)
                    rows = _exp5_cell(family, N, r, noise, scale, net, θ; M, R_mse, design_time_limit)
                    foreach(push_row!, rows)
                    rows[1].status in ("timeout", "failed") && (bad = true)
                    verbose && println(family, " N=", N, " r=", r, " ", noise_tag, " ", tag, " status=", rows[1].status,
                                       " t=", round(rows[1].design_cpu_seconds, digits = 1), "s")
                end
                if bad
                    push!(dead, (String(family), noise_tag, tag))
                    break
                end
            end
        end
    end
    return CSV.read(path, DataFrame)
end

function merge_exp5(; dir = joinpath(@__DIR__, "results", "hpc"), path = EXP5_PATH)
    parts = sort(filter(f -> startswith(f, "exp5_") && endswith(f, ".csv"), readdir(dir)))
    isempty(parts) && error("no exp5_*.csv in $dir")
    df = vcat([CSV.read(joinpath(dir, f), DataFrame) for f in parts]...; cols = :union)
    CSV.write(path, df)
    println("merged ", length(parts), " files, ", nrow(df), " rows -> ", path)
    return df
end

if abspath(PROGRAM_FILE) == @__FILE__
    if isempty(ARGS)
        run_exp5()
    elseif ARGS[1] == "--merge"
        merge_exp5()
    else
        fam, noise_tag, scale = Symbol(ARGS[1]), ARGS[2], parse(Int, ARGS[3])
        fam in FAMILIES || error("unknown family $fam")
        noise = noise_tag == "BitFlip" ? BitFlip() : noise_tag == "Depolarizing" ? Depolarizing() : error("noise must be BitFlip or Depolarizing")
        mkpath(joinpath(@__DIR__, "results", "hpc"))
        run_exp5(; families = (fam,), noises = (noise,), scales = (scale,),
                   path = joinpath(@__DIR__, "results", "hpc", "exp5_$(fam)_$(noise_tag)_$(scale).csv"))
    end
end
