# Exp 7: robustness to the design point. Design the A-optimal protocol at a WRONG theta, score it at the TRUE theta.
#
#   julia --project=experiments experiments/run_exp7.jl family N noise    # one line -> results/hpc/exp7_<family>_<N>_<noise>.csv
#   julia --project=experiments experiments/run_exp7.jl --merge           # results/hpc/exp7_*.csv -> results/exp7_robustness.csv
#
# Design points per (family, N, noise, draw r): common error theta*(1+delta), delta in DELTAS (delta = 0 is the oracle
# and defines Phi*); independent error theta*exp(sigma z), sigma in SIGMAS; and `flat` (0.175 on every channel).
# Every design point is clipped to [1e-3, theta_max - 1e-3] and the clip events are counted.
# eta = Phi*(theta) / Phi(design; theta), at the TRUE theta (src/solvers/metrics.jl), on the pruned relaxed design;
# eta_protocol is the same on the rounded M-shot protocol. Under the shield with A-optimal weights the row carries
# Proposition 6's bound computed from the row's own rho and kappa, and `bound_pass = (1/eta <= bound)`.

include(joinpath(@__DIR__, "run_scaling.jl"))     # common.jl, _solve, _cpu_seconds
include(joinpath(@__DIR__, "two_stage.jl"))

const EXP7_PATH = joinpath(@__DIR__, "results", "exp7_robustness.csv")
const DELTAS = (-0.5, -0.25, -0.1, 0.0, 0.1, 0.25, 0.5)
const SIGMAS = (0.1, 0.25, 0.5)
const FLAT_θ = 0.175
const EXP7_CELLS = ((:star, 16), (:star, 64), (:tree, 16), (:tree, 64), (:dumbbell, 17), (:dumbbell, 65),
                    (:random_sparse, 16), (:random_sparse, 64), (:path, 7), (:path, 15))

# Proposition 6 on a shielded bit-flip cell: rho, kappa and the A bound, from the true and the (clipped) design theta.
# s_i is the information of the best probe on channel i at the true theta, s~_i the true information of the probe the
# design uses (n-hat crossings), s^_i what the design believes it is; all single-channel (Lemma 5).
function prop6_bound(θ::AbstractVector, θdesign::AbstractVector)
    info(n, q) = 4n^2 / (expm1(-2n * log(q)) * q^2)
    q, qh = 1 .- 2 .* θ, 1 .- 2 .* θdesign
    nt = [simQNT.best_length(x) for x in q]
    nh = [simQNT.best_length(x) for x in qh]
    s, sh, st = info.(nt, q), info.(nh, qh), info.(nh, q)
    ρ = minimum(st ./ s)
    κ = max(maximum(sh ./ s), maximum(s ./ sh))
    return (rho = ρ, kappa = κ, bound = (sqrt(κ) + 1 / sqrt(κ))^2 / (4ρ))
end

function design_points(θ::AbstractVector, noise, rng_seed)
    tmax = simQNT.θmax(noise)
    clip(x) = clamp.(x, 1e-3, tmax - 1e-3)
    pts = Tuple{String,Float64,Vector{Float64}}[]
    for δ in DELTAS
        push!(pts, ("common", δ, θ .* (1 + δ)))
    end
    for σ in SIGMAS
        push!(pts, ("indep", σ, θ .* exp.(σ .* randn(Xoshiro(hash((rng_seed, :indep, σ)) % UInt32), length(θ)))))
    end
    push!(pts, ("flat", FLAT_θ, fill(FLAT_θ, length(θ))))
    return [(kind, par, clip(raw), count(raw .!= clip(raw))) for (kind, par, raw) in pts]
end

function _exp7_cell(family, N, noise, r, net, θ; M, R_mse, design_time_limit)
    pts = design_points(θ, noise, (family, N, r))
    base = (family = String(family), N = N, noise = String(_noise_tag(noise)), routing = String(nameof(typeof(net.routing))), r = r)
    shield = net.routing isa HadamardShield
    q = shrink.(Ref(noise), θ)
    rows = NamedTuple[]
    reference = NaN                                                   # Phi* from the delta = 0 point, computed first
    order = vcat(findall(p -> p[1] == "common" && p[2] == 0.0, pts), findall(p -> !(p[1] == "common" && p[2] == 0.0), pts))
    for k in order
        kind, par, θd, nclip = pts[k]
        t = 0.0; tc = 0.0; design = nothing; rounds = 0; status = :failed; err = ""
        try
            c0 = _cpu_seconds()
            netd = Network(net.edges, net.terminals, θd; noise, routing = net.routing)   # a network only to reuse `_solve`
            t = @elapsed design, rounds, _ = _solve(netd, :A)
            tc = _cpu_seconds() - c0
            status = tc > design_time_limit ? :timeout : design.status
        catch e
            err = sprint(showerror, e)
        end
        if status in (:timeout, :failed)
            push!(rows, merge(base, (kind = kind, param = par, status = String(status), clip_events = nclip, design_seconds = t,
                                     design_cpu_seconds = tc, rounds = rounds, support_size = missing, eta = NaN, eta_protocol = NaN,
                                     regret = NaN, crb_a = NaN, mse_total = NaN, mse_total_se = NaN, boundary_frac = NaN,
                                     rho = NaN, kappa = NaN, bound = NaN, bound_pass = missing, err = err)))
            kind == "common" && par == 0.0 && break                  # no oracle, no efficiencies for this draw
            continue
        end
        pruned = prune(design)
        sup = pruned.support
        X, counts = protocol_matrix(pruned, M)
        kind == "common" && par == 0.0 && (reference = design_value(pruned.X[sup, :], pruned.p[sup], q))
        eta = design_efficiency(net, pruned.X[sup, :], pruned.p[sup]; reference)
        eta_proto = design_efficiency(net, X, counts; reference)
        reg = regret(net, pruned.X[sup, :], pruned.p[sup]; reference)
        m = mse(net, X, counts, θ; R = R_mse, rng = sim_rng(family, N, r, noise, Symbol("exp7_$(kind)_$(par)")))
        b = shield ? prop6_bound(θ, θd) : (rho = NaN, kappa = NaN, bound = NaN)
        push!(rows, merge(base, (kind = kind, param = par, status = String(status), clip_events = nclip, design_seconds = t,
                                 design_cpu_seconds = tc, rounds = rounds, support_size = length(sup), eta = eta,
                                 eta_protocol = eta_proto, regret = reg, crb_a = a_crb(net, X, counts), mse_total = m.mse_total,
                                 mse_total_se = m.mse_total_se, boundary_frac = m.boundary_frac, rho = b.rho, kappa = b.kappa,
                                 bound = b.bound, bound_pass = shield ? (1 / eta <= b.bound * (1 + 1e-9)) : missing, err = "")))
    end
    return rows
end

"""
    run_exp7(; cells, noises, R_θ, R_mse, M, design_time_limit, path, overwrite, verbose) -> DataFrame

Resumable (key = family, N, noise, r, kind, param). A-optimality only. Draws are `draw(family, N, r)` of v0.4.
"""
function run_exp7(; cells = EXP7_CELLS, noises = (BitFlip(), Depolarizing()), R_θ::Integer = 10, R_mse::Integer = 30,
                    M::Integer = 20_000, design_time_limit::Real = 300.0, path::AbstractString = EXP7_PATH,
                    overwrite::Bool = false, verbose::Bool = true)
    LinearAlgebra.BLAS.set_num_threads(1)
    withcsv(path; key = (:family, :N, :noise, :r, :kind, :param), overwrite) do push_row!, done
        for (family, N) in cells, noise in noises, r in 1:R_θ
            noise_tag = String(_noise_tag(noise))
            done((String(family), N, noise_tag, r, "common", 0.0)) && continue
            edges, terminals, θ = draw(family, N, r)
            net = network(edges, terminals, θ, noise)
            rows = _exp7_cell(family, N, noise, r, net, θ; M, R_mse, design_time_limit)
            foreach(push_row!, rows)
            verbose && println(family, " N=", N, " ", noise_tag, " r=", r, " rows=", length(rows), " statuses=",
                               join(sort(unique(getfield.(rows, :status))), "/"))
        end
    end
    return CSV.read(path, DataFrame)
end

function merge_exp7(; dir = joinpath(@__DIR__, "results", "hpc"), path = EXP7_PATH)
    parts = sort(filter(f -> startswith(f, "exp7_") && endswith(f, ".csv") && !startswith(f, "exp7b"), readdir(dir)))
    isempty(parts) && error("no exp7_*.csv in $dir")
    df = vcat([CSV.read(joinpath(dir, f), DataFrame) for f in parts]...; cols = :union)
    CSV.write(path, df)
    println("merged ", length(parts), " files, ", nrow(df), " rows -> ", path)
    return df
end

# ======================================================================
# Exp 7b: the two-stage protocol against oracle / nominal / uninformed, same draws and seeds (A4)
# ======================================================================
#
#   julia --project=experiments experiments/run_exp7.jl exp7b family N noise [r_max rep_max]
#   julia --project=experiments experiments/run_exp7.jl exp7b --merge
#
# CSV exp7b_two_stage.csv, one row per (cell, r, rep, T, protocol, f). `f` is 0 for the three baselines. `mse_total` is the
# squared error ||theta-hat - theta||^2 of THIS repetition (aggregate over `rep` for an MSE and its standard error; there is
# no per-row standard error). `eta` is the efficiency at the true theta of the pooled empirical design; `eta_design` that
# of the second-stage protocol alone. Under the shield, `bound` is Proposition 6's bound for the second-stage design point
# from this run's own rho and kappa, and `bound_margin = bound / (1 - T1/T) / (1/eta)` must be >= 1 up to rounding of the
# second stage (rounding efficiency >= 0.999, experiments/CLAUDE.md C1): `bound_pass = bound_margin >= 1 - 1e-3`.

const EXP7B_PATH = joinpath(@__DIR__, "results", "exp7b_two_stage.csv")
const TS_BUDGETS = (5_000, 20_000, 80_000)
const TS_FRACTIONS = (0.02, 0.05, 0.1, 0.2)

_boundary(θhat, tmax) = mean((θhat .<= 1e-9) .| (θhat .>= tmax - 1e-9))

# `baselines` emits the oracle and flat-guess ("nominal") rows; by default only for the plan's first stage (the isolated runs
# of Exp 7b read them from there). `θfloor` and `n_iso` are the Exp 7c keywords (clipping floor of the first-stage estimate, and
# crossings per channel of the isolated first stage); at their defaults the rows are those of Exp 7b bit for bit. The protocol
# suffix is "_isolated" for n_iso == 2 and "_isolated_long" otherwise, and the long variant's rng keys carry the tag :long.
function _exp7b_rep(family, N, noise, r, rep, net, θ, oracle, nominal, reference, warm; Ts, fs, first_stage::Symbol = :out_and_back,
                    baselines::Bool = first_stage != :isolated, θfloor::Real = 1e-3, n_iso::Integer = 2)
    tmax = simQNT.θmax(noise)
    base = (family = String(family), N = N, noise = String(_noise_tag(noise)), routing = String(nameof(typeof(net.routing))), r = r, rep = rep,
            status = "ok", err = "")
    shield = net.routing isa HadamardShield
    iso = first_stage == :isolated
    long = iso && n_iso != 2
    sfx = iso ? (long ? "_isolated_long" : "_isolated") : ""         # protocol names of the shield-aware variant
    # NOTE (17 Nov 2026): the key holds the noise MODEL'S NAME, not the `noise` object. `hash(BitFlip())` is the hash of a
    # singleton instance, which depends on how the package was compiled and changes whenever simQNT is rebuilt, so seeds built from
    # it are not reproducible. (exp7b_two_stage.csv was written with the object in the key; its seeds cannot be regenerated.)
    key(T, f, tag) = Xoshiro(hash((family, N, r, _noise_tag(noise), rep, T, f, long ? Symbol(tag, :long) : tag)) % UInt32)
    sq(θh) = sum(abs2, θh .- θ)
    rows = NamedTuple[]
    nan_extra = (eta_design = NaN, clip_events = 0, design_seconds = 0.0, bound = NaN, bound_margin = NaN, bound_pass = missing)
    for T in Ts
        # uninformed: all T on the seed; the same rng as the f = 1 two-stage run
        u = uninformed_run(net, T; rng = key(T, 1.0, :stage1), first_stage, n_iso)
        push!(rows, merge(base, (T = T, f = 0.0, protocol = "uninformed" * sfx, eta = efficiency_at_truth(net, u.X, u.shots; reference),
                                 mse_total = sq(u.θhat), boundary_frac = _boundary(u.θhat, tmax), n_probes_used = count(>(0), u.shots)), nan_extra))
        for (name, d) in (baselines ? (("oracle", oracle), ("nominal", nominal)) : ())      # Exp 7b: the isolated runs read these from the plan's rows
            X, c = protocol_matrix(d, T)
            res = simulate(net, X, c; rng = key(T, 0.0, Symbol(name)), backend = PauliFrameBackend())
            θh = estimate(net, X, res.shots, res.zeros)
            push!(rows, merge(base, (T = T, f = 0.0, protocol = name, eta = efficiency_at_truth(net, X, c; reference), mse_total = sq(θh),
                                     boundary_frac = _boundary(θh, tmax), n_probes_used = size(X, 1)), nan_extra))
        end
        for f in fs
            local s, t
            try
                t = @elapsed s = two_stage_run(net, T, f; rng1 = key(T, f, :stage1), rng2 = key(T, f, :stage2), warm, first_stage, n_iso, θfloor)
            catch e
                # the plug-in design could not be computed (e.g. an ill-conditioned information matrix on a clipped estimate:
                # per-channel information spanning 1e15): a failed run, recorded, not a crash of the whole line
                push!(rows, merge(base, (T = T, f = f, protocol = "two_stage" * sfx, status = "failed", err = first(sprint(showerror, e), 200),
                                         eta = NaN, mse_total = NaN, boundary_frac = NaN, n_probes_used = 0, eta_design = NaN, clip_events = 0,
                                         design_seconds = NaN, bound = NaN, bound_margin = NaN, bound_pass = missing)))
                continue
            end
            eta = efficiency_at_truth(net, s.X, s.shots; reference)
            eta_d = efficiency_at_truth(net, s.X2, s.counts2; reference)
            b = shield ? prop6_bound(θ, s.θdesign) : (rho = NaN, kappa = NaN, bound = NaN)
            margin = shield ? b.bound / (1 - s.T1 / T) * eta : NaN
            push!(rows, merge(base, (T = T, f = f, protocol = "two_stage" * sfx, eta = eta, mse_total = sq(s.θhat),
                                     boundary_frac = _boundary(s.θhat, tmax), n_probes_used = count(>(0), s.shots),
                                     eta_design = eta_d, clip_events = s.clip_events, design_seconds = t, bound = b.bound,
                                     bound_margin = margin, bound_pass = shield ? margin >= 1 - 1e-3 : missing)))
        end
    end
    return rows
end

function run_exp7b(; cells = EXP7_CELLS, noises = (BitFlip(), Depolarizing()), R_θ::Integer = 10, reps::Integer = 30,
                     Ts = TS_BUDGETS, fs = TS_FRACTIONS, path::AbstractString = EXP7B_PATH, verbose::Bool = true,
                     first_stage::Symbol = :out_and_back, rs = 1:R_θ)
    # `rs` (18 Nov) picks the draws, so one cell can be split over processes writing separate files (merge_exp7b drops duplicates;
    # every simulation is seeded from its row key, so the split does not change any number)
    LinearAlgebra.BLAS.set_num_threads(1)
    withcsv(path; key = (:family, :N, :noise, :r, :rep, :T, :f, :protocol)) do push_row!, done
        for (family, N) in cells, noise in noises, r in rs
            noise_tag = String(_noise_tag(noise))
            edges, terminals, θ = draw(family, N, r)
            net = network(edges, terminals, θ, noise)
            oracle = prune(design_at(net, θ))
            nominal = prune(design_at(net, fill(0.175, N); warm = oracle.X[oracle.support, :]))
            reference = design_value(oracle.X[oracle.support, :], oracle.p[oracle.support], shrink.(Ref(noise), θ))
            warm = oracle.X[oracle.support, :]
            for rep in 1:reps
                done((String(family), N, noise_tag, r, rep, last(Ts), last(fs), first_stage == :isolated ? "two_stage_isolated" : "two_stage")) && continue
                rows = _exp7b_rep(family, N, noise, r, rep, net, θ, oracle, nominal, reference, warm; Ts, fs, first_stage)
                foreach(push_row!, rows)
            end
            verbose && println(family, " N=", N, " ", noise_tag, " r=", r, " done (", reps, " reps)")
        end
    end
    return CSV.read(path, DataFrame)
end

# Merge the per-line files. Two things happen here, both printed: (1) rows are de-duplicated on the CSV key (a line that was
# accidentally run by two processes wrote some rows twice; the first copy is kept, and the copies are bit-identical because
# every simulation is seeded from the key); (2) the Euler (depolarizing) cells are cut to the reduced grid agreed for them,
# `euler_r_max` draws x `euler_rep_max` repetitions and to N <= `euler_max_N` (the N = 64 Euler cells are infeasible, see the commit
# message of Phase 5), so every draw of a cell has the same number of reps (a partial run of the
# full grid would leave early draws over-represented). The shielded cells keep the full grid (10 draws x 30 reps).
function merge_exp7b(; dir = joinpath(@__DIR__, "results", "hpc"), path = EXP7B_PATH, euler_r_max = 5, euler_rep_max = 10,
                     euler_max_N::Integer = 17, include_euler::Bool = true)
    parts = sort(filter(f -> startswith(f, "exp7b_") && endswith(f, ".csv"), readdir(dir)))
    isempty(parts) && error("no exp7b_*.csv in $dir")
    df = vcat([CSV.read(joinpath(dir, f), DataFrame) for f in parts]...; cols = :union)
    n0 = nrow(df)
    key = [:family, :N, :noise, :r, :rep, :T, :f, :protocol]
    df = unique(df, key)
    n1 = nrow(df)
    keep = (df.routing .== "HadamardShield") .| (include_euler .& (df.r .<= euler_r_max) .& (df.rep .<= euler_rep_max) .& (df.N .<= euler_max_N))
    df = df[keep, :]
    sort!(df, [:family, :N, :noise, :r, :rep, :T, :protocol, :f])
    CSV.write(path, df)
    println("merged ", length(parts), " files: ", n0, " rows, ", n0 - n1, " duplicates dropped, ", n1 - nrow(df),
            " Euler rows beyond the reduced grid dropped -> ", nrow(df), " rows in ", path)
    return df
end

# ======================================================================
# Exp 7c: the two-stage protocol at low noise (17 Nov 2026, paper 1 version 3, Part 2.2 of the prompt)
# ======================================================================
#
#   julia --project=experiments experiments/run_exp7.jl exp7c family N scale [r_max rep_max]   # -> results/hpc/exp7c_<family>_<N>_<scale>.csv
#   julia --project=experiments experiments/run_exp7.jl exp7c --merge                           # -> results/exp7c_two_stage_lowtheta.csv
#   julia --project=experiments experiments/run_exp7.jl exp7c --quick                           # one cell, one draw, 3 reps, both scales
#
# Exp 7b's cells, draws, seeds, budget (20,000) and fractions, bit flip with Hadamard shielding only, with theta = theta0 / scale
# (theta0 = `draw(family, N, r)`; scale 10 = range 0.005-0.03, scale 100 = range 0.0005-0.003). Three changes, all keywords with the
# Exp 7b value as default: the flat guess is FLAT_θ / scale (0.0175, 0.00175); the first-stage estimate is clipped to
# [1e-3 / scale, theta_max - 1e-3], the standard floor's fraction of the lower end of the range, so the standard run is scale = 1;
# and the isolated first stage runs in two variants on the same draws: `:isolated` (n_iso = 2, protocol names `*_isolated`) and
# `:isolated_long` (n_iso = 2 * scale, so the total log-shrinkage per probe matches the standard range; names `*_isolated_long`).
# The rng keys are those of Exp 7b without the scale (the three ranges share random numbers, as in Exp 5), and the long variant
# adds the tag :long. The oracle and the flat guess ("nominal") are run once per (cell, draw, rep), in the first variant's call.
# Extra columns: theta_range, scale, flat_theta, theta_floor, n_iso (0 for the oracle and the flat guess), simqnt_version (rows of the
# committed exp7c_two_stage_lowtheta.csv were all written with 0.5.1 but predate this column).

const EXP7C_PATH = joinpath(@__DIR__, "results", "exp7c_two_stage_lowtheta.csv")
const EXP7C_KEY = (:family, :N, :noise, :r, :rep, :T, :f, :protocol, :scale)

function run_exp7c(; cells = EXP7_CELLS, scales = (10, 100), variants = (:isolated, :isolated_long), R_θ::Integer = 10, reps::Integer = 30,
                     Ts = (20_000,), fs = TS_FRACTIONS, flat_θ::Real = FLAT_θ, path::AbstractString = EXP7C_PATH, verbose::Bool = true)
    LinearAlgebra.BLAS.set_num_threads(1)
    all(v -> v in (:isolated, :isolated_long), variants) || throw(ArgumentError("variants must be :isolated and/or :isolated_long"))
    all(>(1), scales) || throw(ArgumentError("scales must be > 1 (the standard range is Exp 7b)"))
    noise = BitFlip()
    lastproto = variants[end] == :isolated ? "two_stage_isolated" : "two_stage_isolated_long"
    withcsv(path; key = EXP7C_KEY) do push_row!, done
        for (family, N) in cells, scale in scales, r in 1:R_θ
            edges, terminals, θ0 = draw(family, N, r)
            θ = θ0 ./ scale
            net = network(edges, terminals, θ, noise)               # Hadamard shielding, the default of bit flip
            net.routing isa HadamardShield || error("Exp 7c is bit flip with Hadamard shielding only")
            oracle = prune(design_at(net, θ))
            flat = flat_θ / scale
            nominal = prune(design_at(net, fill(flat, N); warm = oracle.X[oracle.support, :]))
            reference = design_value(oracle.X[oracle.support, :], oracle.p[oracle.support], shrink.(Ref(noise), θ))
            warm = oracle.X[oracle.support, :]
            floor_ = 1e-3 / scale
            extra(n_iso) = (theta_range = theta_range_tag7(scale), scale = scale, flat_theta = flat, theta_floor = floor_, n_iso = n_iso,
                            simqnt_version = string(pkgversion(simQNT)))      # which estimator produced the row (0.5.1 = two starts)
            for rep in 1:reps
                done((String(family), N, "BitFlip", r, rep, last(Ts), last(fs), lastproto, scale)) && continue
                for (vi, variant) in enumerate(variants)
                    n_iso = variant == :isolated ? 2 : 2 * scale
                    rows = _exp7b_rep(family, N, noise, r, rep, net, θ, oracle, nominal, reference, warm; Ts, fs, first_stage = :isolated,
                                      baselines = vi == 1, θfloor = floor_, n_iso)
                    for row in rows
                        push_row!(merge(row, extra(startswith(row.protocol, "uninformed") || startswith(row.protocol, "two_stage") ? n_iso : 0)))
                    end
                end
            end
            verbose && println(family, " N=", N, " scale=", scale, " r=", r, " done (", reps, " reps)")
        end
    end
    return CSV.read(path, DataFrame)
end

theta_range_tag7(scale) = scale == 1 ? "0.05-0.3" : scale == 10 ? "0.005-0.03" : scale == 100 ? "0.0005-0.003" : string(0.05 / scale, "-", 0.3 / scale)

function merge_exp7c(; dir = joinpath(@__DIR__, "results", "hpc"), path = EXP7C_PATH)
    parts = sort(filter(f -> startswith(f, "exp7c_") && endswith(f, ".csv"), readdir(dir)))
    isempty(parts) && error("no exp7c_*.csv in $dir")
    isfile(path) && error("$path exists; results are never overwritten")
    df = vcat([CSV.read(joinpath(dir, f), DataFrame) for f in parts]...; cols = :union)
    n0 = nrow(df)
    df = unique(df, collect(EXP7C_KEY))
    sort!(df, [:family, :N, :scale, :r, :rep, :T, :protocol, :f])
    CSV.write(path, df)
    println("merged ", length(parts), " files: ", n0, " rows, ", n0 - nrow(df), " duplicates dropped -> ", nrow(df), " rows in ", path)
    return df
end

if abspath(PROGRAM_FILE) == (@__FILE__) && length(ARGS) >= 2 && ARGS[1] == "exp7c"
    if ARGS[2] == "--merge"
        merge_exp7c()
    elseif ARGS[2] == "--quick"
        run_exp7c(; cells = ((:star, 16),), R_θ = 1, reps = 3, path = joinpath(@__DIR__, "results", "diagnostics", "exp7c_quick.csv"))
    else
        fam, N, scale = Symbol(ARGS[2]), parse(Int, ARGS[3]), parse(Int, ARGS[4])
        r_max = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 10
        rep_max = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 30
        mkpath(joinpath(@__DIR__, "results", "hpc"))
        run_exp7c(; cells = ((fam, N),), scales = (scale,), R_θ = r_max, reps = rep_max,
                    path = joinpath(@__DIR__, "results", "hpc", "exp7c_$(fam)_$(N)_$(scale).csv"))
    end
elseif abspath(PROGRAM_FILE) == (@__FILE__) && length(ARGS) >= 2 && ARGS[1] == "exp7b"
    if ARGS[2] == "--merge"
        merge_exp7b(; include_euler = !("--shield-only" in ARGS))
    else
        fam, N, noise_tag = Symbol(ARGS[2]), parse(Int, ARGS[3]), ARGS[4]
        r_max = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 10
        rep_max = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 30
        first_stage = length(ARGS) >= 7 && ARGS[7] == "isolated" ? :isolated : :out_and_back
        tag = first_stage == :isolated ? "exp7b_isolated" : "exp7b"
        noise = noise_tag == "BitFlip" ? BitFlip() : noise_tag == "Depolarizing" ? Depolarizing() : error("noise must be BitFlip or Depolarizing")
        mkpath(joinpath(@__DIR__, "results", "hpc"))
        run_exp7b(; cells = ((fam, N),), noises = (noise,), R_θ = r_max, reps = rep_max,
                    first_stage, path = joinpath(@__DIR__, "results", "hpc", "$(tag)_$(fam)_$(N)_$(noise_tag).csv"))
    end
elseif abspath(PROGRAM_FILE) == (@__FILE__) && !isempty(ARGS) && ARGS[1] ∉ ("exp7b", "exp7c")
    if ARGS[1] == "--merge"
        merge_exp7()
    else
        fam, N, noise_tag = Symbol(ARGS[1]), parse(Int, ARGS[2]), ARGS[3]
        noise = noise_tag == "BitFlip" ? BitFlip() : noise_tag == "Depolarizing" ? Depolarizing() : error("noise must be BitFlip or Depolarizing")
        mkpath(joinpath(@__DIR__, "results", "hpc"))
        run_exp7(; cells = ((fam, N),), noises = (noise,), path = joinpath(@__DIR__, "results", "hpc", "exp7_$(fam)_$(N)_$(noise_tag).csv"))
    end
elseif abspath(PROGRAM_FILE) == (@__FILE__)
    run_exp7()
end
