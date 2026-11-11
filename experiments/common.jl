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

# The six families of the main Exp 1-4 figures. Since v0.4 the two random families are
# NESTED in N (one growing graph per draw r, see `nested_random`); the pre-v0.4
# independent-per-N draws are kept as the `_iid` families for the ensemble figure.
const FAMILIES = (:star, :dumbbell, :random_sparse, :random_dense, :tree, :path)
const IID_FAMILIES = (:random_sparse_iid, :random_dense_iid)
const ALL_FAMILIES = (FAMILIES..., IID_FAMILIES...)
const NESTED_FAMILIES = (:random_sparse, :random_dense)

_base_family(f::Symbol) = f == :random_sparse_iid ? :random_sparse : f == :random_dense_iid ? :random_dense : f

# Node count and terminal count of the random families as functions of N.
#   sparse: V = max(ceil(2N/3), V_min(N))     (mean degree ~ 3)
#   dense:  V = ceil((1 + sqrt(1 + 16N)) / 2)  (density ~ 1/2)
# Terminals (v0.4): sparse m = max(2, round(N/6)), dense m = max(2, round(sqrt(N)/2)) --
# both ~ V/4, the pre-v0.4 density, but now a smooth function of N, so the nested
# terminal sets only ever grow by a node or two between grid points.
_random_V(base::Symbol, N::Integer) = base == :random_sparse ? max(ceil(Int, 2N / 3), _v_min(N)) :
                                      ceil(Int, (1 + sqrt(1 + 16N)) / 2)
_random_m(base::Symbol, N::Integer) = base == :random_sparse ? max(2, round(Int, N / 6)) :
                                      max(2, round(Int, sqrt(N) / 2))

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
    elseif family in (:random_sparse_iid, :random_dense_iid)
        # pre-v0.4 rule, unchanged: an independent connected G(V, N) per (N, r) and
        # m = max(2, V ÷ 4) uniformly random terminals
        base = _base_family(family)
        N >= (base == :random_sparse ? 6 : 4) || throw(ArgumentError("$family needs larger N, got $N"))
        V = _random_V(base, N)
        random_graph(V, max(2, V ÷ 4); ne = N, rng)
    elseif family in NESTED_FAMILIES
        throw(ArgumentError("$family is nested in N; build it with nested_random(family, N, r)"))
    else
        throw(ArgumentError("unknown family $family"))
    end
    @assert length(edges) == N "$family($N) built $(length(edges)) edges, not $N"
    return edges, terminals
end

# nested_random(family, N, r; grid) -> (edges, terminals)
#
# One growing random graph per (family, r), so that the networks at successive grid
# points are nested: G_{N1} ⊂ G_{N2}, terminal set T_{N1} ⊆ T_{N2}, and edge i keeps
# channel index i (and therefore its θ_i) at every larger N.
#   * N1 = grid[1]: a connected G(V1, N1) (`random_graph(V1, 2; ne = N1)`), terminals a
#     uniform m(N1)-subset of its nodes.
#   * N1 -> N2: every new node v = V1..V2-1 is attached by one edge to a uniform
#     existing node (keeps the graph connected), then N2 - N1 - (V2 - V1) further edges
#     are added uniformly among the absent node pairs (rejection sampling); then
#     m(N2) - m(N1) new terminals are drawn uniformly from the non-terminal nodes.
# The growth model is not G(V, N) conditioned on connectivity at each N (only the first
# graph is), but every graph in the sequence is connected and has exactly N edges and
# V(N) nodes. The rng is Xoshiro(hash((family, :nested, r))): the sequence depends only
# on (family, r, grid), never on which N is asked for.
const _NESTED_CACHE = Dict{Tuple{Symbol,Int,Vector{Int}},Dict{Int,Tuple{Vector{Tuple{Int,Int}},Vector{Int}}}}()
const _NESTED_LOCK = ReentrantLock()

function nested_random(family::Symbol, N::Integer, r::Integer; grid = N_GRID[family])
    family in NESTED_FAMILIES || throw(ArgumentError("$family is not a nested family"))
    g = sort(collect(Int, grid))
    N in g || throw(ArgumentError("nested $family is only defined on its grid $g, got N = $N"))
    seq = lock(_NESTED_LOCK) do
        get!(_NESTED_CACHE, (family, Int(r), g)) do
            _nested_sequence(family, r, g)
        end
    end
    edges, terminals = seq[N]
    return copy(edges), copy(terminals)
end

function _nested_sequence(family::Symbol, r::Integer, grid::Vector{Int})
    rng = Xoshiro(hash((family, :nested, Int(r))) % UInt32)
    out = Dict{Int,Tuple{Vector{Tuple{Int,Int}},Vector{Int}}}()
    N1 = grid[1]
    V = _random_V(family, N1)
    edges, _ = random_graph(V, 2; ne = N1, rng)
    present = Set((min(u, v), max(u, v)) for (u, v) in edges)
    terms = sort(shuffle(rng, 0:(V-1))[1:_random_m(family, N1)])
    out[N1] = (copy(edges), copy(terms))
    for N2 in grid[2:end]
        V2 = _random_V(family, N2)
        V2 >= V || error("node count must be nondecreasing along the grid")
        for v in V:(V2-1)
            u = rand(rng, 0:(v-1))
            push!(edges, (u, v)); push!(present, (u, v))
        end
        V = V2
        need = N2 - length(edges)
        need >= 0 || error("$family: N = $N2 cannot hold the $(length(edges)) edges grown so far")
        need <= V * (V - 1) ÷ 2 - length(edges) || error("$family: too many edges for V = $V")
        while need > 0
            u, v = rand(rng, 0:(V-1)), rand(rng, 0:(V-1))
            u == v && continue
            key = (min(u, v), max(u, v))
            key in present && continue
            push!(edges, key); push!(present, key)
            need -= 1
        end
        m2 = _random_m(family, N2)
        if m2 > length(terms)
            pool = shuffle(rng, setdiff(0:(V-1), terms))
            terms = sort(vcat(terms, pool[1:(m2-length(terms))]))
        end
        out[N2] = (copy(edges), copy(terms))
    end
    return out
end

# ======================================================================
# 1.2 Draws and seeds
# ======================================================================

# draw(family, N, r; θrange) -> (edges, terminals, θ)
#
# rng = Xoshiro(hash((family, N, r)) % UInt32); the graph is drawn first (only
# consumes the rng for random families), then θ. The two noise models
# therefore see the SAME graph and the SAME θ for a given (family, N, r).
#
# Nested families: graph from `nested_random`, and θ_i drawn once per (family, r) for
# the largest grid N with rng Xoshiro(hash((family, :theta, r))); a smaller N uses the
# first N entries, so edge i has the same θ_i at every N. The `_iid` families reuse the
# pre-v0.4 seeds (hash of the BASE family name), so their graphs and θ are bit-identical
# to the v0.3 random_sparse / random_dense cells.
function draw(family::Symbol, N::Integer, r::Integer; θrange::Tuple{<:Real,<:Real} = (0.05, 0.3),
              grid = get(N_GRID, family, nothing))
    if family in NESTED_FAMILIES
        edges, terminals = nested_random(family, N, r; grid)
        trng = Xoshiro(hash((family, :theta, Int(r))) % UInt32)
        θall = θrange[1] .+ (θrange[2] - θrange[1]) .* rand(trng, maximum(grid))
        return edges, terminals, θall[1:N]
    end
    rng = Xoshiro(hash((_base_family(family), N, r)) % UInt32)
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

# `routing = nothing` is the default routing of the noise model (shield for bit flip, Euler for depolarizing)
network(edges, terminals, θ, noise, routing = nothing) =
    isnothing(routing) ? Network(edges, terminals, θ; noise) : Network(edges, terminals, θ; noise, routing)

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

# Exact digamma at half-integers x = k/2 (k >= 1), the only arguments the Wishart
# log-determinant moments need:
#   ψ(n)     = -γ + Σ_{j=1}^{n-1} 1/j
#   ψ(n+1/2) = -γ - 2 log 2 + Σ_{j=1}^{n} 2/(2j-1)
const _EULER_GAMMA = 0.5772156649015329
function _digamma_half(k::Integer)
    k >= 1 || throw(ArgumentError("need k >= 1"))
    if iseven(k)
        n = k ÷ 2
        return -_EULER_GAMMA + sum(1 / j for j in 1:(n-1); init = 0.0)
    else
        n = (k - 1) ÷ 2
        return -_EULER_GAMMA - 2log(2) + sum(2 / (2j - 1) for j in 1:n; init = 0.0)
    end
end

# Exact trigamma at half-integers x = k/2:
#   ψ'(n)     = π²/6 - Σ_{j=1}^{n-1} 1/j²
#   ψ'(n+1/2) = π²/2 - Σ_{j=1}^{n} 4/(2j-1)²
function _trigamma_half(k::Integer)
    k >= 1 || throw(ArgumentError("need k >= 1"))
    if iseven(k)
        n = k ÷ 2
        return π^2 / 6 - sum(1 / j^2 for j in 1:(n-1); init = 0.0)
    else
        n = (k - 1) ÷ 2
        return π^2 / 2 - sum(4 / (2j - 1)^2 for j in 1:n; init = 0.0)
    end
end

# wishart_logdet_sd(N, ν): standard deviation of log det W for W ~ Wishart_N(ν, Σ),
#   Var(log det W) = Σ_{i=0}^{N-1} ψ'((ν - i)/2)        (Bartlett: det W = det Σ Π χ²_{ν-i})
wishart_logdet_sd(N::Integer, ν::Integer) = ν >= N ? sqrt(sum(_trigamma_half(ν - i) for i in 0:(N-1))) : NaN

# wishart_logdet_bias(N, ν): E[log det(W/ν)] - log det Σ for W ~ Wishart_N(ν, Σ),
#   = Σ_{i=0}^{N-1} ψ((ν - i)/2) + N log(2/ν)        (< 0; needs ν >= N)
# and wishart_det_factor(N, ν) = E[det(W/ν)] / det Σ = Π_{i=0}^{N-1} (1 - i/ν).
wishart_logdet_bias(N::Integer, ν::Integer) =
    ν >= N ? sum(_digamma_half(ν - i) for i in 0:(N-1)) + N * log(2 / ν) : NaN
wishart_det_factor(N::Integer, ν::Integer) = prod(1 - i / ν for i in 0:(N-1); init = 1.0)

mse_nan() = (mse_total = NaN, mse_mean = NaN, mse_max = NaN, gen_var = NaN, gen_var_raw = NaN,
             bias_max = NaN, n_fail = 0, mse_total_se = NaN, mse_total_lo = NaN, mse_total_hi = NaN,
             logvar_se = NaN, gen_var_lo = NaN, gen_var_hi = NaN, boundary_frac = NaN, R_used = 0)

# Satterthwaite interval for a quantity T ≈ (E/ν) χ²_ν with E = E[T] and ν = 2E²/Var T:
# [ν T / χ²_{ν,0.975}, ν T / χ²_{ν,0.025}], χ² quantiles by Wilson-Hilferty,
#   χ²_{ν,p} ≈ ν (1 - 2/(9ν) + z_p sqrt(2/(9ν)))³   (relative error < 1% for ν ≥ 3).
_chi2q(ν, z) = ν * max(1 - 2 / (9ν) + z * sqrt(2 / (9ν)), 1e-6)^3
_satterthwaite(T, var) = (ν = 2T^2 / var; (ν * T / _chi2q(ν, 1.959964), ν * T / _chi2q(ν, -1.959964)))

# mse(net, X, counts, θtrue; R, rng) -> NamedTuple
#
# Runs simulate(net, X, counts; rng) -> estimate(net, X, shots, zeros) R times. With
# R' = R - n_fail surviving repetitions θ̂_r and S0 = (1/R') Σ_r (θ̂_r - θ)(θ̂_r - θ)ᵀ, the
# empirical MSE matrix about the TRUE θ:
#   mse_total  = tr S0 = (1/R') Σ_r |θ̂_r - θ|²   -- unbiased: E = tr Σ + |b|² exactly.
#               (v0.3 used Σ_i var_i + b̂_i² with var over 1/(R'-1), whose mean is
#               tr Σ (1 + 1/R') + |b|²: +3.3% on the variance part at R = 30.)
#   mse_mean = mse_total / N,  mse_max = max_i (S0)_ii,  bias_max = max_i |b̂_i|
#   mse_total_se, mse_total_lo/hi : Var(tr S0) = (2 tr Σ² + 4 bᵀΣb)/R' for Gaussian θ̂
#               (R' S0 is noncentral Wishart), estimated with the unbiased
#               tr Σ² ≈ n/(n+1) (tr C² - (tr C)²/n), C = cov(θ̂), n = R'-1; 95% interval
#               by Satterthwaite (above). Validated in validate_v04.jl, V4.
#   gen_var_raw = det(S0)^{1/N}
#   gen_var    = exp((logdet S0 - wishart_logdet_bias(N, R')) / N)   (R' S0 ~ Wishart_N(R', Σ)
#               when b = 0, so E[log gen_var] = (1/N) log det Σ). v0.3's det(cov + b bᵀ)^{1/N}
#               was biased low by ≈ wishart_det_factor(N, R'-1)^{1/N} (0.55 at N = 24, R = 30).
#   logvar_se, gen_var_lo/hi : the exact sd of log gen_var, wishart_logdet_sd(N, R')/N, and
#               exp(log gen_var ± 1.96 sd). (Not bootstrapped: a resample repeats rows,
#               which shrinks det S0, so a percentile bootstrap is biased low.)
#   boundary_frac : fraction of the R'·N estimates within 1e-6 of 0 or θmax -- how often
#               the box constraint of the MLE is active.
# gen_var needs R' >= N + 1; otherwise NaN. Repetitions where `estimate` throws are
# dropped; if more than half fail, every metric is NaN.
#
# Simulation uses `backend` (default PauliFrameBackend(): QuantumClifford Pauli-frame
# sampling, ~100-250x faster than the register backend; validate_v04.jl V9 checks both
# against the exact P0 on the probes of optimal designs).
function mse(net::Network, X::AbstractMatrix{<:Integer}, counts::AbstractVector{<:Integer},
             θtrue::AbstractVector{<:Real}; R::Integer, rng::AbstractRNG,
             backend::simQNT.SimBackend = PauliFrameBackend())
    N = length(θtrue)
    rows = Vector{Float64}[]
    n_fail = 0
    for _ in 1:R
        try
            res = simulate(net, X, counts; rng, backend)
            push!(rows, estimate(net, X, res.shots, res.zeros))
        catch
            n_fail += 1
        end
    end
    (isempty(rows) || n_fail > R / 2) && return merge(mse_nan(), (n_fail = n_fail,))
    Θ = reduce(vcat, (permutedims(row) for row in rows))     # R' × N
    Rp = size(Θ, 1)
    tmax = simQNT.θmax(net.noise)
    boundary_frac = count(x -> x < 1e-6 || x > tmax - 1e-6, Θ) / length(Θ)

    E = Θ .- θtrue'
    S0 = Symmetric(E' * E ./ Rp)
    b = vec(mean(E, dims = 1))
    mse_total = tr(S0)

    C = Rp > 1 ? cov(Θ) : zeros(N, N)
    n = Rp - 1
    trΣ2 = n > 0 ? max(n / (n + 1) * (tr(C * C) - tr(C)^2 / n), 0.0) : NaN
    var_tr = (2trΣ2 + 4dot(b, C * b)) / Rp
    lo, hi = var_tr > 0 ? _satterthwaite(mse_total, var_tr) : (NaN, NaN)

    canD = Rp >= N + 1
    ld = canD ? logdet(cholesky(S0; check = false)) : NaN
    lgv = canD && isfinite(ld) ? (ld - wishart_logdet_bias(N, Rp)) / N : NaN
    lse = canD ? wishart_logdet_sd(N, Rp) / N : NaN
    return (mse_total = mse_total, mse_mean = mse_total / N, mse_max = maximum(diag(S0)),
            gen_var = exp(lgv), gen_var_raw = exp(ld / N), bias_max = maximum(abs.(b)), n_fail = n_fail,
            mse_total_se = sqrt(var_tr), mse_total_lo = lo, mse_total_hi = hi,
            logvar_se = lse, gen_var_lo = exp(lgv - 1.96lse), gen_var_hi = exp(lgv + 1.96lse),
            boundary_frac = boundary_frac, R_used = Rp)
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
for f in IID_FAMILIES
    N_GRID[f] = N_GRID[_base_family(f)]
end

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
    lk = ReentrantLock()                       # run_scaling calls these from several threads
    push_row! = function (row::NamedTuple)
        lock(lk) do
            k = Tuple(row[s] for s in key)
            k in seen && return false
            push!(seen, k)
            CSV.write(path, DataFrame([row]); append = isfile(path))
            return true
        end
    end
    done(k::Tuple) = lock(() -> k in seen, lk)
    f(push_row!, done)
    return nothing
end
