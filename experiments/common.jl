# Shared by every run_*.jl and plot_*.jl in this directory (`include`d, never a module).
# See OUTLINE_v3.md §1 for the derivation of every formula below.

using simQNT
using Random
using Statistics
using LinearAlgebra
using CSV
using DataFrames

# ======================================================================
# 1.1 Topology by edge count
# ======================================================================

const FAMILIES = (:star, :dumbbell, :random_sparse, :random_dense, :tree, :path)

# Smallest V with V(V-1)/2 >= N (a simple graph on V nodes can hold N edges).
function _v_min(N::Integer)
    v = max(2, ceil(Int, (1 + sqrt(1 + 8N)) / 2))
    while v * (v - 1) ÷ 2 < N
        v += 1
    end
    while v > 2 && (v - 1) * (v - 2) ÷ 2 >= N
        v -= 1
    end
    return v
end

# topology(family, N; rng) -> (edges, terminals)   -- N = number of edges, exactly
function topology(family::Symbol, N::Integer; rng::AbstractRNG = Random.default_rng())
    edges, terminals = if family == :star
        N >= 2 || throw(ArgumentError("star needs N >= 2, got $N"))
        star(N)
    elseif family == :path
        N >= 2 || throw(ArgumentError("path needs N >= 2, got $N"))
        path(N + 1)
    elseif family == :dumbbell
        (N >= 3 && isodd(N)) || throw(ArgumentError("dumbbell needs odd N >= 3, got $N"))
        k = (N - 1) ÷ 2
        dumbbell(k, k)
    elseif family == :tree
        N >= 2 || throw(ArgumentError("tree needs N >= 2, got $N"))
        complete_tree(N; branching = 2)
    elseif family == :random_sparse
        N >= 6 || throw(ArgumentError("random_sparse needs N >= 6, got $N"))
        V = max(ceil(Int, 2N / 3), _v_min(N))
        m = max(2, V ÷ 4)
        random_graph(V, m; ne = N, rng)
    elseif family == :random_dense
        N >= 4 || throw(ArgumentError("random_dense needs N >= 4, got $N"))
        V = ceil(Int, (1 + sqrt(1 + 16N)) / 2)
        m = max(2, V ÷ 4)
        random_graph(V, m; ne = N, rng)
    else
        throw(ArgumentError("unknown family $family"))
    end
    @assert length(edges) == N "$family($N) built $(length(edges)) edges, not $N"
    return edges, terminals
end

# ======================================================================
# 1.2 Draws and seeds
# ======================================================================

# draw(family, N, r; θrange) -> (edges, terminals, θ)
#
# rng = Xoshiro(hash((family, N, r)) % UInt32); the graph is drawn first (only
# consumes the rng for random families), then θ. The two noise models
# therefore see the SAME graph and the SAME θ for a given (family, N, r).
function draw(family::Symbol, N::Integer, r::Integer; θrange::Tuple{<:Real,<:Real} = (0.05, 0.3))
    rng = Xoshiro(hash((family, N, r)) % UInt32)
    edges, terminals = topology(family, N; rng)
    θ = θrange[1] .+ (θrange[2] - θrange[1]) .* rand(rng, N)
    return edges, terminals, θ
end

_noise_tag(noise) = nameof(typeof(noise))

sim_rng(family::Symbol, N::Integer, r::Integer, noise, criterion::Symbol) =
    Xoshiro(hash((family, N, r, _noise_tag(noise), criterion, :sim)) % UInt32)

# ======================================================================
# 1.3 Metrics (θ-units)
# ======================================================================

network(edges, terminals, θ, noise) = Network(edges, terminals, θ; noise)   # default routing, i.e. Shield / Euler

a_value(design::Design, noise) = design.value / fisher_scale(noise)                          # tr F_θ⁻¹ per probe (A-designs only)
d_value(design::Design, noise) = exp(design.value / size(design.X, 2)) / fisher_scale(noise)  # det(F_θ⁻¹)^{1/N} per probe (D-designs only)

a_crb(net::Network, X::AbstractMatrix{<:Integer}, counts::AbstractVector{<:Integer};
      θ::AbstractVector{<:Real} = net.θ) = crb(net, X, counts; θ)                             # tr F_θ⁻¹ of the rounded M-probe protocol

function d_crb(net::Network, X::AbstractMatrix{<:Integer}, counts::AbstractVector{<:Integer};
                θ::AbstractVector{<:Real} = net.θ)
    q = shrink.(Ref(net.noise), θ)
    N = nchannels(net)
    return det(inv(qfim(X, counts, q)))^(1 / N) / fisher_scale(net.noise)
end

# mse(net, X, counts, θtrue; R, rng) -> (mse_total, mse_mean, mse_max, gen_var, bias_max, n_fail)
#
# Runs simulate(net, X, counts; rng) -> estimate(net, X, shots, zeros) R times,
# collects θ̂ in a matrix, and reports mse_total = Σ_i var_i + bias_i²,
# mse_mean = mse_total/N, mse_max = max_i (var_i + bias_i²), gen_var =
# det(cov(θ̂) + bias·biasᵀ)^{1/N} (empirical generalized MSE per parameter --
# the D counterpart; requires more surviving reps than N, else NaN), and
# bias_max = max_i |bias_i|. Repetitions where `estimate` throws are dropped;
# if more than half fail, every metric is NaN.
function mse(net::Network, X::AbstractMatrix{<:Integer}, counts::AbstractVector{<:Integer},
             θtrue::AbstractVector{<:Real}; R::Integer, rng::AbstractRNG)
    N = length(θtrue)
    rows = Vector{Float64}[]
    n_fail = 0
    for _ in 1:R
        try
            res = simulate(net, X, counts; rng)
            push!(rows, estimate(net, X, res.shots, res.zeros))
        catch
            n_fail += 1
        end
    end
    if isempty(rows) || n_fail > R / 2
        return (mse_total = NaN, mse_mean = NaN, mse_max = NaN, gen_var = NaN, bias_max = NaN, n_fail = n_fail)
    end
    Θ = reduce(vcat, (permutedims(row) for row in rows))     # (R - n_fail) × N
    bias = vec(mean(Θ, dims = 1)) .- θtrue
    varvec = vec(var(Θ, dims = 1))
    mse_total = sum(varvec) + sum(bias .^ 2)
    mse_max = maximum(varvec .+ bias .^ 2)
    bias_max = maximum(abs.(bias))
    gen_var = size(Θ, 1) > N ? det(Symmetric(cov(Θ) + bias * bias'))^(1 / N) : NaN
    return (mse_total = mse_total, mse_mean = mse_total / N, mse_max = mse_max,
            gen_var = gen_var, bias_max = bias_max, n_fail = n_fail)
end

# ======================================================================
# 1.4 Default grids (N values)
# ======================================================================

const N_GRID = Dict(
    :star          => [2, 4, 8, 16, 32, 64],
    :dumbbell      => [3, 5, 9, 17, 33, 65],           # 2k+1, k = 1, 2, 4, 8, 16, 32
    :tree          => [2, 4, 6, 8, 12, 16, 24, 32, 48, 64],   # any N; 6, 14, 30, 62 coincide with full_tree(g, 2)
    :path          => [2, 3, 5, 7, 11, 15, 23, 31],
    :random_sparse => [8, 12, 16, 24, 32, 48, 64],     # V = 6, 8, 11, 16, 22, 32, 43
    :random_dense  => [4, 6, 10, 16, 24, 32, 48, 64],  # V = 5, 6, 7, 9, 11, 12, 15, 17
)

# ======================================================================
# 1.5 Resumable CSV writing
# ======================================================================

# withcsv(f, path; key, overwrite) : loads existing rows (if any) into a Set of
# `key` tuples; calls `f(push_row!, done)`. `push_row!(row::NamedTuple)` skips
# (returns false, no-op) keys already present and otherwise appends the row to
# the file immediately. `done(key::Tuple)` lets the run loop skip the
# expensive computation itself (not just the CSV write) for a cell that was
# already written before a kill -- that is what makes "restarted with the
# same call and continues" actually skip re-solving, not just re-solve and
# discard. `overwrite = true` deletes the file first.
function withcsv(f, path::AbstractString; key::Tuple{Vararg{Symbol}}, overwrite::Bool = false)
    overwrite && isfile(path) && rm(path)
    mkpath(dirname(path))
    seen = Set{Tuple}()
    if isfile(path)
        existing = CSV.read(path, DataFrame)
        for row in eachrow(existing)
            push!(seen, Tuple(row[k] for k in key))
        end
    end
    push_row! = function (row::NamedTuple)
        k = Tuple(row[s] for s in key)
        k in seen && return false
        push!(seen, k)
        CSV.write(path, DataFrame([row]); append = isfile(path))
        return true
    end
    done(k::Tuple) = k in seen
    f(push_row!, done)
    return nothing
end
