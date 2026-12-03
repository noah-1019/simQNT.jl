# Port of ../SDP_solver/src/support.py.

# ======================================================================
# Support cleanup (Caratheodory reduction)
# ======================================================================

# Drop near-zero weights and renormalize; returns a new Design.
#
# The default tol = 1e-5 (1e-4 before v0.5). On long depolarizing paths the weights dropped at 1e-4 carried
# the routes that measure the best-informed channels; the M-shot protocol's bound was then 39x (N = 31,
# draw 2) the relaxed bound. At 1e-5 the worst ratio over 5120 cells is 1.0001, and the support grows by
# 0.2 routes on average (experiments/results/validation_v05/C1_prune_policy.csv). A tol tied to the shot
# budget, 1/(2M), was tried and still left a ratio of 1.018.
#
# Never drops below identifiability. When per-channel information spans
# orders of magnitude (long paths), the optimal weight on a well-informed
# channel's route can sit far below `tol` -- it needs almost no probes, but
# it still needs SOME -- so after thresholding, dropped routes are added back
# heaviest-first until the kept directions span R^N. Apportionment then gives
# each of them its one probe.
"""
    prune(design; tol = 1e-5) -> Design

Drop probes with weight `≤ tol` and renormalize. If the remaining probes no longer span `ℝᴺ`,
dropped probes are added back, heaviest first, until they do, so the pruned design stays
identifiable.
"""
function prune(design::Design; tol::Real = 1e-5)
    keep = findall(>(tol), design.p)
    N = size(design.X, 2)
    G = directions(design.X, design.q)
    rank_keep = rank(G[keep, :]; atol = 1e-9)
    if rank_keep < N
        dropped = setdiff(1:length(design.p), keep)
        order = dropped[sortperm(design.p[dropped]; rev = true)]
        for k in order
            cand = sort(vcat(keep, k))
            rank_cand = rank(G[cand, :]; atol = 1e-9)
            if rank_cand > rank_keep
                keep = cand
                rank_keep = rank_cand
                if length(keep) >= N && rank_keep == N
                    break
                end
            end
        end
    end
    p = zeros(length(design.p))
    p[keep] .= design.p[keep] ./ sum(design.p[keep])
    value = criterion_value(design.criterion, info_matrix(p, design.X, design.q))
    return Design(p, design.X, design.q, design.criterion, value, design.status, sort(keep))
end

# Reduce a convex representation to at most dim+1 atoms without moving the
# point.
#
# p_sup : weights (length s, positive, summing to 1)
# atoms : (s, d) matrix of the corresponding points in R^d
#
# Two implementation notes, both learned the hard way:
#
# * The weights must be PROPAGATED through the loop, not re-solved from the
#   target at each step. While s > d+1 the linear system is underdetermined
#   and a least-squares solve returns the minimum-norm point, which is not
#   the weight vector being tracked and is usually partly negative.
# * Propagation alone drifts: after a few hundred steps the point has moved
#   enough to change which weight hits zero first, and the loop drops the
#   wrong atom. So after every step the weights are projected back onto the
#   exact constraint set {p : sum p_k v_k = target, sum p_k = 1}. The
#   projection is a no-op in exact arithmetic and costs one small solve.
function caratheodory_reduce(p_sup::AbstractVector{<:Real}, atoms::AbstractMatrix{<:Real}; tol::Real = 1e-12)
    V = Matrix{Float64}(atoms)
    p = Vector{Float64}(p_sup)
    d = size(V, 2)
    target = vcat(V' * p, 1.0)
    idx = collect(1:length(p))

    function project(pv, ix)
        Asys = vcat(permutedims(V[ix, :]), ones(1, length(ix)))
        corr = Asys \ (Asys * pv .- target)
        return pv .- corr
    end

    while length(idx) > d + 1
        # Null direction: sum c_k = 0 and sum c_k v_k = 0. Amat is (d+1) x s
        # with s > d+1, so one always exists. Row-scale first -- atom
        # coordinates span orders of magnitude because w decays
        # exponentially, and without scaling the null vector loses most of
        # its digits.
        Amat = vcat(permutedims(V[idx, :]), ones(1, length(idx)))
        rs = vec(sqrt.(sum(Amat .^ 2, dims = 2)))
        Amat_scaled = Amat ./ ifelse.(rs .> 0, rs, 1.0)
        c = svd(Amat_scaled; full = true).V[:, end]

        pos = c .> tol
        if !any(pos)
            c = -c
            pos = c .> tol
            any(pos) || break
        end
        ratios = [pos[i] ? p[i] / c[i] : Inf for i in eachindex(p)]
        drop = argmin(ratios)
        p = p .- ratios[drop] .* c

        deleteat!(p, drop)
        deleteat!(idx, drop)
        p = max.(project(p, idx), 0.0)
    end

    return p ./ sum(p), idx
end

# Flatten symmetric matrices to R^{N(N+1)/2} (for Caratheodory reduction).
function symvec(mats::AbstractVector{<:AbstractMatrix{<:Real}})
    N = size(mats[1], 1)
    iu = [(i, j) for i in 1:N for j in i:N]
    scale = [i == j ? 1.0 : sqrt(2.0) for (i, j) in iu]
    rows = [[m[i, j] * s for ((i, j), s) in zip(iu, scale)] for m in mats]
    return reduce(vcat, (permutedims(r) for r in rows))
end

# Prune, then apply Caratheodory so the support is at most N(N+1)/2 + 1.
"""
    reduce_support(design; tol = 1e-5) -> Design

[`prune`](@ref), then apply Carathéodory reduction so that the support has at most
`N(N+1)/2 + 1` probes without changing the information matrix.
"""
function reduce_support(design::Design; tol::Real = 1e-5)
    d = prune(design; tol)
    sup = d.support
    G = directions(d.X[sup, :], d.q)
    w = weights(d.X[sup, :], d.q)
    atoms = [w[k] .* (G[k, :] * permutedims(G[k, :])) for k in 1:length(sup)]
    p_new, keep = caratheodory_reduce(d.p[sup], symvec(atoms))
    p = zeros(length(d.p))
    p[sup[keep]] .= p_new
    value = criterion_value(d.criterion, info_matrix(p, d.X, d.q))
    return Design(p, d.X, d.q, d.criterion, value, d.status, sort(sup[keep]))
end

# ======================================================================
# Rounding to an integer protocol matrix
# ======================================================================

# Pukelsheim-Rieder efficient design apportionment.
#
# Guarantees every support point gets at least one probe when M_total >= s,
# which is what keeps the rounded design identifiable.
function efficient_apportionment(p::AbstractVector{<:Real}, M_total::Integer)
    p = p ./ sum(p)
    s = length(p)
    M_total >= s || throw(ArgumentError("need at least $s probes for $s support points"))
    n = ceil.(Int, (M_total - s / 2.0) .* p)
    n = max.(n, 1)
    while sum(n) != M_total
        if sum(n) < M_total
            n[argmin(n ./ p)] += 1
        else
            cand = findall(>(1), n)
            n[cand[argmax((n[cand] .- 1) ./ p[cand])]] -= 1
        end
    end
    return n
end

# Round a design measure to an exact M_total-row integer protocol (as unique
# routes with repetition counts, not a repeated-row matrix).
"""
    protocol_matrix(design, M) -> (X, counts)

Round a design to an exact protocol of `M` shots by Pukelsheim–Rieder efficient apportionment:
the support probes as rows of `X` with integer `counts` summing to `M`. Every support probe gets at
least one shot, which requires `M ≥` the support size.
"""
function protocol_matrix(d::Design, M_total::Integer)
    counts = efficient_apportionment(d.p[d.support], M_total)
    return (X = d.X[d.support, :], counts = counts)
end

# Ratio of the relaxation lower bound to the exact protocol's QCRB.
"""
    efficiency(design, X, counts) -> Float64

Rounding efficiency: the relaxed bound `design.value / M` divided by the exact
[`qcrb`](@ref) of the integer protocol `(X, counts)`, both at the design's `q`.
"""
efficiency(design::Design, X::AbstractMatrix{<:Real}, counts::AbstractVector{<:Real}) =
    (design.value / sum(counts)) / qcrb(X, counts, design.q)

# What an M-shot protocol costs the network. `X`/`counts` are a protocol matrix (see `protocol_matrix`).
#   sensing_per_shot  mean of sum(n) over the shots: channel crossings that add noise
#   hops_per_shot     mean walk length of `compile(net, n)`: sensing crossings plus shielded transits
#   max_hops          longest walk in the protocol
# Under EulerTrail every hop senses, so hops == sum(n); under HadamardShield hops >= sum(n).
function protocol_cost(net::Network, X::AbstractMatrix{<:Integer}, counts::AbstractVector{<:Integer})
    M = sum(counts)
    hops = [length(compile(net, view(X, k, :))) for k in 1:size(X, 1)]
    return (sensing_per_shot = sum(counts .* vec(sum(X, dims = 2))) / M,
            hops_per_shot = sum(counts .* hops) / M,
            max_hops = maximum(hops))
end
