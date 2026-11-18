# Feeds Exp 1-4: for every (family, noise) line, walk N upward, solving the A- and
# D-optimal design at each of R_θ random (graph, θ) draws, and record its relaxed CRBs
# and (optionally) its empirical MSE over R_mse simulated repetitions.

using simQNT
using Random
using Statistics
using LinearAlgebra
using CSV
using DataFrames
include("common.jl")

"""
    run_scaling(; families, N_grid, noises, routings, criteria, iid_criteria, R_θ, R_mse, R_mse_D_extra, M, θrange,
                  design_time_limit, path, overwrite, verbose) -> DataFrame

For each `family` in `families`, `noise` in `noises` and `routing` in `routings` (`nothing` = the noise model's
default routing; `EulerTrail()` on a bit-flip network is Exp 6), walks `N_grid[family]`
ascending; at each `N`, draws `R_θ` independent `(graph, θ)` pairs via `draw` (nested in
`N` for the random families, see `nested_random`), and for each solves the `:A`- and
`:D`-optimal design (`optimal_design`), prunes it, rounds it to an `M`-shot protocol, and
records its relaxed and rounded-protocol CRBs (`a_value`/`d_value`, `a_crb`/`d_crb`) plus
its empirical MSE / generalized variance over repeated simulate+estimate runs (`mse`):
`R_mse` repetitions for A rows and `max(R_mse, N + R_mse_D_extra)` for D rows (the
generalized variance needs R > N; with the exact Wishart correction, R - N ≥ 30 keeps
the sampling sd of log gen_var ≤ 0.025 up to N = 64). The `_iid` families only run
`iid_criteria` (default A: the ensemble figure uses A rows only).

The `R_θ` draws of one `N` run in parallel on `Threads.nthreads()` threads (each cell
has its own rng, so results do not depend on the thread count or schedule; BLAS is
pinned to one thread). With the register simulation backend threads were GC-bound
(~15 KB allocated per shot; 1.3x at 5 threads); `mse` now uses the Pauli-frame backend
(~36 B per shot). The v0.4 results were produced with one thread per process (hpc/). A design solve exceeding
`design_time_limit` seconds of CPU time (checked after it returns; wall time would also
count periods when the machine sleeps) is recorded with `status = :timeout`; an exception as `status = :failed`. If any draw of an `N` is not good, no
larger `N` is attempted for that `(family, noise)` line.

`rs` (default `1:R_θ`) picks the draws, e.g. `rs = 11:40` to add draws to an existing study (18 Nov). `R_mse = 0` skips the
MSE simulation (designs and bounds only; the MSE columns are NaN).

Resumable: appends to `path` (key = `(:family, :N, :r, :noise, :criterion)`), skipping
cells already present -- including, on restart, entire `(family, noise)` lines already
known (from earlier rows in the file) to have timed out or failed at some `N`. Returns
the full `DataFrame` read back from `path`.
"""
function run_scaling(; families = ALL_FAMILIES, N_grid = N_GRID, noises = (BitFlip(), Depolarizing()), routings = (nothing,),
                      criteria = (:A, :D), iid_criteria = (:A,), R_θ::Integer = 10, R_mse::Integer = 30, R_mse_D_extra::Integer = 30,
                      M::Integer = 20_000, θrange::Tuple{<:Real,<:Real} = (0.05, 0.3),
                      design_time_limit::Real = 300.0,
                      path::AbstractString = joinpath(@__DIR__, "results", "scaling.csv"),
                      overwrite::Bool = false, verbose::Bool = true, rs = 1:R_θ)
    LinearAlgebra.BLAS.set_num_threads(1)
    dead = Set{Tuple{String,String,String}}()   # (family, noise, routing) triples already known (from a prior run) to be stuck
    if !overwrite && isfile(path)
        existing = CSV.read(path, DataFrame)
        for row in eachrow(existing)
            row.status in ("timeout", "failed") && push!(dead, (row.family, row.noise, row.routing))
        end
    end
    printlk = ReentrantLock()

    withcsv(path; key = (:family, :N, :r, :noise, :routing, :criterion), overwrite) do push_row!, done
        for family in families, noise in noises, routing in routings
            noise_tag = String(_noise_tag(noise))
            routing_tag = String(nameof(typeof(isnothing(routing) ? simQNT.default_routing(noise) : routing)))
            (String(family), noise_tag, routing_tag) in dead && continue
            grid = sort(N_grid[family])
            for N in grid
                bad = Threads.Atomic{Bool}(false)
                Threads.@threads :dynamic for r in collect(rs)
                    edges, terminals, θ = draw(family, N, r; θrange, grid = N_grid[family])
                    net = network(edges, terminals, θ, noise, routing)
                    for criterion in (family in IID_FAMILIES ? iid_criteria : criteria)
                        key = (String(family), N, r, noise_tag, routing_tag, String(criterion))
                        done(key) && continue
                        row = _scaling_cell(family, N, r, noise, noise_tag, criterion, net, terminals, θ;
                                            M, R_mse = criterion == :D ? max(R_mse, N + R_mse_D_extra) : R_mse,
                                            design_time_limit)
                        push_row!(row)
                        row.status in ("timeout", "failed") && (bad[] = true)
                        verbose && lock(printlk) do
                            println(row.family, "  N=", N, "  r=", r, "  noise=", noise_tag, "  crit=", criterion,
                                    "  status=", row.status, "  t=", round(row.design_seconds, digits = 2), "s",
                                    "  mse_t=", round(row.mse_seconds, digits = 1), "s  [thread ", Threads.threadid(), "]")
                        end
                    end
                end
                if bad[]
                    push!(dead, (String(family), noise_tag, routing_tag))
                    break
                end
            end
        end
    end
    return CSV.read(path, DataFrame)
end

# Process CPU time in seconds (POSIX clock(), CLOCKS_PER_SEC = 1e6 on macOS and Linux).
# Unlike wall time it does not advance while the machine sleeps. With one Julia thread
# it is the CPU time of the current cell; with several it over-counts, so the v0.4
# results were produced single-threaded.
_cpu_seconds() = ccall(:clock, Culong, ()) / 1e6

# `optimal_design`, but keeping what it discards (C2): (design, column generation rounds, hit_cap).
# Under the shield the design is closed form: 0 rounds. `hit_cap` is true when column generation did NOT end
# with a pricing pass that found no route above the certificate bound (the round cap was reached, or an inner
# solve failed), i.e. the design is not certified over the candidates pricing can reach.
function _solve(net, criterion)
    net.routing isa HadamardShield && return optimal_design(net; criterion), 0, false
    q = shrink.(Ref(net.noise), net.θ)
    d, rounds, converged = column_generation(net, q, out_and_back_seed(net), criterion)
    return d, rounds, !converged
end

function _scaling_cell(family, N, r, noise, noise_tag, criterion, net, terminals, θ;
                       M, R_mse, design_time_limit)
    t = 0.0
    tc = 0.0
    design = nothing
    rounds, hit_cap = 0, false
    status = :failed
    err = ""
    try
        c0 = _cpu_seconds()
        t = @elapsed design, rounds, hit_cap = _solve(net, criterion)
        tc = _cpu_seconds() - c0
        # the limit is on CPU time: wall time also counts any period the machine sleeps
        status = tc > design_time_limit ? :timeout : design.status
    catch e
        err = sprint(showerror, e)
    end
    good = status ∉ (:timeout, :failed)

    support_size, cert_bound, value = missing, NaN, NaN
    cost = (sensing_per_shot = NaN, hops_per_shot = NaN, max_hops = missing)
    crb_a_val, crb_d_val = NaN, NaN
    m = mse_nan()
    mse_seconds = NaN
    mse_cpu = NaN
    if good
        pruned = prune(design)
        cert = certify(design)
        X, counts = protocol_matrix(pruned, M)
        value = criterion == :A ? a_value(design, noise) : d_value(design, noise)
        crb_a_val = a_crb(net, X, counts)
        crb_d_val = d_crb(net, X, counts)
        support_size = length(pruned.support)
        cost = simQNT.protocol_cost(net, X, counts)
        cert_bound = cert.efficiency_bound
        if R_mse > 0
            c0 = _cpu_seconds()
            mse_seconds = @elapsed m = mse(net, X, counts, θ; R = R_mse,
                                            rng = sim_rng(family, N, r, noise, criterion))
            mse_cpu = _cpu_seconds() - c0
        end
    end
    return (family = String(family), N = N, V = nnodes(net), n_terminals = length(terminals),
            r = r, noise = noise_tag, routing = String(nameof(typeof(net.routing))),
            criterion = String(criterion), status = String(status), design_seconds = t,
            support_size = support_size, certificate_bound = cert_bound, value = value,
            rounds = rounds, hit_cap = hit_cap,
            crb_a = crb_a_val, crb_d = crb_d_val, M = M, R_mse = R_mse,
            sensing_per_shot = cost.sensing_per_shot, hops_per_shot = cost.hops_per_shot, max_hops = cost.max_hops,
            mse_total = m.mse_total, mse_mean = m.mse_mean, mse_max = m.mse_max,
            gen_var = m.gen_var, gen_var_raw = m.gen_var_raw, bias_max = m.bias_max, n_fail = m.n_fail,
            mse_total_se = m.mse_total_se, mse_total_lo = m.mse_total_lo, mse_total_hi = m.mse_total_hi,
            logvar_se = m.logvar_se, gen_var_lo = m.gen_var_lo, gen_var_hi = m.gen_var_hi,
            boundary_frac = m.boundary_frac, mse_seconds = mse_seconds, err = err,
            design_cpu_seconds = tc, mse_cpu_seconds = mse_cpu)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_scaling()
end
