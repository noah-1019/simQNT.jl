# Exp 0: does empirical MSE actually track the A-criterion, and empirical generalized
# variance the D-criterion? Builds a family of designs (optimal, uniform, naive
# out-and-back, mixtures, and random) on one fixed network, rounds each to an exact
# M-shot protocol, and compares its predicted CRB against its measured MSE.

using simQNT
using Random
using Statistics
using LinearAlgebra
using Printf
using CSV
using DataFrames
include("common.jl")

function _dedupe_rows(X::AbstractMatrix{<:Integer})
    N = size(X, 2)
    seen = Set{Vector{Int}}()
    rows = Vector{Int}[]
    for k in 1:size(X, 1)
        row = Int.(X[k, :])
        all(iszero, row) && continue
        row in seen && continue
        push!(seen, row)
        push!(rows, row)
    end
    return isempty(rows) ? zeros(Int, 0, N) : reduce(vcat, (permutedims(r) for r in rows))
end

# Candidate set: the shield/Euler optimal routes, the out-and-back seed, and a handful
# of single-edge routes per channel around its closed-form optimum n*_i -- see
# OUTLINE_v3.md §3.3 step 2. Under the shield the optimal design is just the N diagonal
# routes, so these extra rows are what give the design family (uniform, mixtures,
# random) any room to differ from the optimum.
function _candidate_set(net::Network, q::AbstractVector{<:Real})
    N = nchannels(net)
    dA = optimal_design(net; criterion = :A)
    dD = optimal_design(net; criterion = :D)
    seed = out_and_back_seed(net)

    nstar = n_star(q)
    single = Vector{Int}[]
    for i in 1:N
        for ni in unique((1, 2, ceil(Int, nstar[i] / 2), 2 * ceil(Int, nstar[i])))
            row = zeros(Int, N)
            row[i] = ni
            feasible(net, row) && push!(single, row)
        end
    end
    single_X = isempty(single) ? zeros(Int, 0, N) : reduce(vcat, (permutedims(r) for r in single))

    return _dedupe_rows(vcat(dA.X, dD.X, seed, single_X))
end

"""
    run_exp0(; family, N, noises, M, R_mse, n_random, λs, θ, path, overwrite, seed) -> DataFrame

Builds a fixed `(family, N)` network (default `dumbbell(3, 3)`, i.e. `N = 7`) at a fixed
`θ` (deterministic `range(0.05, 0.3, length = N)` unless `θ` is given), and for each noise
model in `noises` constructs a family of designs on a shared candidate set: the A- and
D-optimal designs (`:A_opt`, `:D_opt`), `:uniform`, the naive `:seed_uniform`
out-and-back baseline, `n_random(λs)` convex mixtures `:mix_λ` between `:A_opt` and
`:uniform`, and `n_random` random designs `:random_k` drawn `Dirichlet(1,…,1)`. Each
design is pruned, rounded to an exact `M`-shot protocol, and scored by its relaxed A/D
CRBs (`crb_a`, `crb_d`) and its empirical MSE / generalized variance over `R_mse` repeated
simulate+estimate runs.

Resumable: appends to `path` (key = `(:noise, :design)`), skipping rows already present.
Returns the full `DataFrame` read back from `path`.
"""
function run_exp0(; family::Symbol = :dumbbell, N::Integer = 7,
                   noises = (BitFlip(), Depolarizing()),
                   M::Integer = 20_000, R_mse::Integer = 60, n_random::Integer = 30,
                   λs = 0.1:0.1:0.9, θ = nothing,
                   path::AbstractString = joinpath(@__DIR__, "results", "exp0_mse_vs_criterion.csv"),
                   overwrite::Bool = false, seed::Integer = 0, verbose::Bool = true)
    rng0 = Xoshiro(seed)
    edges, terminals = topology(family, N; rng = rng0)
    θv = θ === nothing ? collect(range(0.05, 0.3, length = N)) : collect(Float64, θ)
    length(θv) == N || throw(ArgumentError("length(θ) must equal N=$N"))

    withcsv(path; key = (:noise, :design), overwrite) do push_row!, done
        for noise in noises
            noise_tag = String(_noise_tag(noise))
            net = network(edges, terminals, θv, noise)
            q = shrink.(Ref(noise), θv)
            Xc = _candidate_set(net, q)
            K = size(Xc, 1)

            dA = solve_design(Xc, q, :A)
            dD = solve_design(Xc, q, :D)
            seedrows = out_and_back_seed(net)
            p_seed = zeros(K)
            for k in 1:size(seedrows, 1)
                idx = findfirst(j -> Xc[j, :] == seedrows[k, :], 1:K)
                idx === nothing || (p_seed[idx] += 1)
            end
            sum(p_seed) > 0 || throw(ArgumentError("no out-and-back seed route survived into the candidate set"))

            designs = Tuple{String,Float64,Design}[]
            push!(designs, ("A_opt", NaN, dA))
            push!(designs, ("D_opt", NaN, dD))
            push!(designs, ("uniform", NaN, Design(fill(1.0, K), Xc, q, :A)))
            push!(designs, ("seed_uniform", NaN, Design(p_seed, Xc, q, :A)))
            for λ in λs
                p = (1 - λ) .* dA.p .+ λ .* fill(1 / K, K)
                push!(designs, (@sprintf("mix_%.2f", λ), λ, Design(p, Xc, q, :A)))
            end
            rrng = Xoshiro(hash((seed, :random)) % UInt32)
            for k in 1:n_random
                p = -log.(rand(rrng, K))
                push!(designs, ("random_$k", NaN, Design(p, Xc, q, :A)))
            end

            for (label, λ, d) in designs
                key = (noise_tag, label)
                if done(key)
                    verbose && println("skip (already computed): ", key)
                    continue
                end
                pruned = prune(d)
                X, counts = protocol_matrix(pruned, M)
                crb_a_val = a_crb(net, X, counts; θ = θv)
                crb_d_val = d_crb(net, X, counts; θ = θv)
                m = mse(net, X, counts, θv; R = R_mse, rng = sim_rng(family, N, seed, noise, :exp0))
                row = (noise = noise_tag, design = label, λ = λ, K = K,
                       support_size = length(pruned.support),
                       crb_a = crb_a_val, crb_d = crb_d_val,
                       mse_total = m.mse_total, mse_mean = m.mse_mean, gen_var = m.gen_var,
                       gen_var_raw = m.gen_var_raw, n_fail = m.n_fail,
                       mse_total_se = m.mse_total_se, mse_total_lo = m.mse_total_lo, mse_total_hi = m.mse_total_hi,
                       logvar_se = m.logvar_se, gen_var_lo = m.gen_var_lo, gen_var_hi = m.gen_var_hi,
                       boundary_frac = m.boundary_frac)
                push_row!(row)
                verbose && println(row.noise, "  ", row.design, "  crb_a=", crb_a_val,
                                    "  mse_total=", m.mse_total, "  crb_d=", crb_d_val, "  gen_var=", m.gen_var)
            end
        end
    end
    return CSV.read(path, DataFrame)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_exp0()
end
