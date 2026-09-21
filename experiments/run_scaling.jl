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
    run_scaling(; families, N_grid, noises, criteria, R_θ, R_mse, M, θrange,
                  design_time_limit, path, overwrite, verbose) -> DataFrame

For each `family` in `families` and `noise` in `noises`, walks `N_grid[family]`
ascending; at each `N`, draws `R_θ` independent `(graph, θ)` pairs via `draw`, and for
each solves the `:A`- and `:D`-optimal design (`optimal_design`), prunes it, rounds it to
an `M`-shot protocol, and records its relaxed and rounded-protocol CRBs
(`a_value`/`d_value`, `a_crb`/`d_crb`) plus (when `R_mse > 0`) its empirical MSE /
generalized variance over `R_mse` simulate+estimate repetitions (`mse`).

A design solve exceeding `design_time_limit` seconds (checked after it returns, not by
interrupting it) is recorded with `status = :timeout`; an exception is recorded as
`status = :failed`. The very first such cell for a `(family, noise)` pair stops that
line: no larger `N` is attempted for it, matching the outline's "walk up until it breaks"
rule (bit-flip lines are closed-form and essentially never hit this).

Resumable: appends to `path` (key = `(:family, :N, :r, :noise, :criterion)`), skipping
cells already present -- including, on restart, entire `(family, noise)` lines already
known (from earlier rows in the file) to have timed out or failed at some `N`. Returns
the full `DataFrame` read back from `path`.
"""
function run_scaling(; families = FAMILIES, N_grid = N_GRID, noises = (BitFlip(), Depolarizing()),
                      criteria = (:A, :D), R_θ::Integer = 10, R_mse::Integer = 30, M::Integer = 20_000,
                      θrange::Tuple{<:Real,<:Real} = (0.05, 0.3), design_time_limit::Real = 300.0,
                      path::AbstractString = joinpath(@__DIR__, "results", "scaling.csv"),
                      overwrite::Bool = false, verbose::Bool = true)
    dead = Set{Tuple{String,String}}()   # (family, noise) pairs already known (from a prior run) to be stuck
    if !overwrite && isfile(path)
        existing = CSV.read(path, DataFrame)
        for row in eachrow(existing)
            row.status in ("timeout", "failed") && push!(dead, (row.family, row.noise))
        end
    end

    withcsv(path; key = (:family, :N, :r, :noise, :criterion), overwrite) do push_row!, done
        for family in families, noise in noises
            noise_tag = String(_noise_tag(noise))
            (String(family), noise_tag) in dead && continue

            grid = sort(N_grid[family])
            stopped = false
            for N in grid
                stopped && break
                for r in 1:R_θ
                    stopped && break
                    edges, terminals, θ = draw(family, N, r; θrange)
                    net = network(edges, terminals, θ, noise)

                    for criterion in criteria
                        key = (String(family), N, r, noise_tag, String(criterion))
                        done(key) && continue

                        t = 0.0
                        design = nothing
                        status = :failed
                        err = ""
                        try
                            t = @elapsed design = optimal_design(net; criterion)
                            status = t > design_time_limit ? :timeout : design.status
                        catch e
                            err = sprint(showerror, e)
                        end
                        good = status ∉ (:timeout, :failed)

                        support_size, cert_bound, value = missing, NaN, NaN
                        crb_a_val, crb_d_val = NaN, NaN
                        m = (mse_total = NaN, mse_mean = NaN, mse_max = NaN, gen_var = NaN, bias_max = NaN, n_fail = 0)
                        mse_seconds = NaN

                        if good
                            pruned = prune(design)
                            cert = certify(design)
                            X, counts = protocol_matrix(pruned, M)
                            value = criterion == :A ? a_value(design, noise) : d_value(design, noise)
                            crb_a_val = a_crb(net, X, counts)
                            crb_d_val = d_crb(net, X, counts)
                            support_size = length(pruned.support)
                            cert_bound = cert.efficiency_bound
                            if R_mse > 0
                                mse_seconds = @elapsed m = mse(net, X, counts, θ; R = R_mse,
                                                                rng = sim_rng(family, N, r, noise, criterion))
                            end
                        end

                        row = (family = String(family), N = N, V = nnodes(net), n_terminals = length(terminals),
                               r = r, noise = noise_tag, routing = String(nameof(typeof(net.routing))),
                               criterion = String(criterion), status = String(status), design_seconds = t,
                               support_size = support_size, certificate_bound = cert_bound, value = value,
                               crb_a = crb_a_val, crb_d = crb_d_val, M = M, R_mse = R_mse,
                               mse_total = m.mse_total, mse_mean = m.mse_mean, mse_max = m.mse_max,
                               gen_var = m.gen_var, bias_max = m.bias_max, n_fail = m.n_fail,
                               mse_seconds = mse_seconds, err = err)
                        push_row!(row)
                        verbose && println(row.family, "  N=", N, "  r=", r, "  noise=", noise_tag,
                                            "  crit=", criterion, "  status=", status, "  t=", round(t, digits = 1), "s")

                        if !good
                            push!(dead, (String(family), noise_tag))
                            stopped = true
                            break
                        end
                    end
                end
            end
        end
    end
    return CSV.read(path, DataFrame)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_scaling()
end
