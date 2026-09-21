# Validates Exp 4's M_emp ∝ 1/M extrapolation: for a few fixed cells, actually measure
# mse_mean at M/4, M and 4M and check the fitted log-log slope is close to -1.

using simQNT
using Random
using Statistics
using CSV
using DataFrames
include("common.jl")

"""
    run_exp4_check(; cells, r, noises, M, factors, R_mse, θrange, path, overwrite) -> DataFrame

For each `(family, N)` in `cells`, at draw `r`, builds the A-optimal design once per
`noise` in `noises` and measures its empirical `mse_mean` (via `mse`) at `M .* factors`
(default `M/4, M, 4M`), `R_mse` repetitions each. This is the data behind Exp 4's
"`MSE ∝ 1/M`" extrapolation check: a fitted log-log slope of `mse_mean` vs `M` outside
`[-1.25, -0.75]` means the extrapolation is not trustworthy at that `M` (`plot_exp4` draws
a slope -1 reference line against these points).

Resumable: appends to `path` (key = `(:family, :N, :noise, :M)`), skipping rows already
present. Returns the full `DataFrame` read back from `path`.
"""
function run_exp4_check(; cells = ((:star, 8), (:dumbbell, 9), (:random_sparse, 12)), r::Integer = 1,
                         noises = (BitFlip(), Depolarizing()), M::Integer = 20_000,
                         factors = (1 / 4, 1, 4), R_mse::Integer = 30,
                         θrange::Tuple{<:Real,<:Real} = (0.05, 0.3),
                         path::AbstractString = joinpath(@__DIR__, "results", "exp4_mse_vs_M_check.csv"),
                         overwrite::Bool = false, verbose::Bool = true)
    withcsv(path; key = (:family, :N, :noise, :M), overwrite) do push_row!, done
        for (family, N) in cells, noise in noises
            noise_tag = String(_noise_tag(noise))
            edges, terminals, θ = draw(family, N, r; θrange)
            net = network(edges, terminals, θ, noise)
            design = optimal_design(net; criterion = :A)
            pruned = prune(design)

            for factor in factors
                Mk = round(Int, M * factor)
                key = (String(family), N, noise_tag, Mk)
                done(key) && continue

                X, counts = protocol_matrix(pruned, Mk)
                m = mse(net, X, counts, θ; R = R_mse, rng = sim_rng(family, N, r, noise, :exp4_check))
                row = (family = String(family), N = N, V = nnodes(net), noise = noise_tag, M = Mk,
                       mse_mean = m.mse_mean, mse_total = m.mse_total, n_fail = m.n_fail)
                push_row!(row)
                verbose && println(row.family, "  N=", N, "  noise=", noise_tag, "  M=", Mk,
                                    "  mse_mean=", m.mse_mean)
            end
        end
    end
    return CSV.read(path, DataFrame)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_exp4_check()
end
