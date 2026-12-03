# Port of ../SDP_solver/src/probe_generation.py.

# All n in {0..caps[i]}^N minus the zero row. Use only for small N.
#
# Row order matches Python's itertools.product order (last index fastest):
# Julia's Iterators.product varies its FIRST argument fastest, so we run it
# over the reversed range list and reverse each resulting tuple back.
function box_routes(caps::AbstractVector{<:Integer}; total_max = nothing)
    N = length(caps)
    ranges = [0:c for c in caps]
    rows = Vector{Int}[]
    for idx in Iterators.product(reverse(ranges)...)
        v = collect(reverse(idx))
        s = sum(v)
        s > 0 || continue
        (total_max === nothing || s <= total_max) || continue
        push!(rows, v)
    end
    # reduce(hcat, ::Vector{Vector}) has a specialized single-allocation method; the
    # previous reduce(vcat, generator) concatenated pairwise and was quadratic in the
    # row count (minutes at 10^5 rows).
    return isempty(rows) ? zeros(Int, 0, N) : permutedims(reduce(hcat, rows))
end
box_routes(N::Integer, cap::Integer; kw...) = box_routes(fill(cap, N); kw...)

# Per-edge traversal caps, as a small multiple of that edge's own n*.
#
# Beyond n* the information per probe falls off exponentially, so a cap of a
# couple of times n* loses nothing measurable while keeping |X| finite.
suggest_caps(q::AbstractVector{<:Real}; safety::Real = 2.5) = max.(1, ceil.(Int, safety .* n_star(q)))

# Exact, free reduction: along each ray only the Loewner-largest atom matters.
#
# Atoms sharing a primitive direction are collinear multiples of one rank-one
# matrix, so the smaller ones are Loewner-dominated and swapping them out can
# only improve a matrix-decreasing criterion. The survivor is the multiple
# whose Q sits closest to Q* = 0.4508.
function ray_prune(X::AbstractMatrix{<:Integer}, q::AbstractVector{<:Real})
    s = weights(X, q) .* vec(sum(directions(X, q) .^ 2, dims = 2))
    keep = Dict{Vector{Int},Tuple{Int,Float64}}()
    for k in 1:size(X, 1)
        n = X[k, :]
        g = reduce(gcd, n)
        prim = (g > 0 ? n .÷ g : n)
        if !haskey(keep, prim) || s[k] > keep[prim][2]
            keep[prim] = (k, s[k])
        end
    end
    return sort([v[1] for v in values(keep)])
end

# Constructive identifiable seed: exactly one route per channel, always
# feasible.
#
# For channel e, BFS from the terminal set to the nearer endpoint of e, then
# walk out along that path, traverse e, and retrace. Every edge used is used
# twice, so all degrees are even, the support is connected and contains a
# terminal -- a valid closed walk by the Euler condition, with no enumeration.
#
# Returns one route per reachable channel. Channels in a component with no
# terminal are omitted, which is the signal that they are unidentifiable (see
# `identifiability`). Feed the result straight to `column_generation`.
"""
    out_and_back_seed(net) -> Matrix{Int}

One "out-and-back" probe per reachable channel: walk the shortest path from the nearest terminal
to the channel, cross it, and retrace, so every crossing count is even. Feasible under both
routings, and the rows span `ℝᴺ` when every channel is reachable. Channels in a component without
a terminal are left out (see [`identifiability`](@ref)). The standard seed for
[`column_generation`](@ref).
"""
function out_and_back_seed(net::Network)
    edges = net.edges
    N = length(edges)
    terminals = net.terminals

    adj = Dict{Int,Vector{Tuple{Int,Int}}}()
    for (i, (u, v)) in enumerate(edges)
        push!(get!(adj, u, Tuple{Int,Int}[]), (v, i))
        push!(get!(adj, v, Tuple{Int,Int}[]), (u, i))
    end

    rows = Vector{Int}[]
    for e in 1:N
        u, v = edges[e]
        prev = Dict{Int,Union{Nothing,Tuple{Int,Int}}}(t => nothing for t in terminals)
        dq = collect(terminals)
        hit = nothing
        while !isempty(dq) && hit === nothing
            x = popfirst!(dq)
            if x == u || x == v
                hit = x
                break
            end
            for (y, ei) in get(adj, x, Tuple{Int,Int}[])
                if !haskey(prev, y)
                    prev[y] = (x, ei)
                    push!(dq, y)
                end
            end
        end
        hit === nothing && continue

        n = zeros(Int, N)
        x = hit
        while prev[x] !== nothing
            y, ei = prev[x]
            n[ei] += 2
            x = y
        end
        n[e] += 2
        push!(rows, n)
    end
    return isempty(rows) ? zeros(Int, 0, N) : reduce(vcat, (permutedims(r) for r in rows))
end

# Single-pass probes: for every pair of distinct terminals, the indicator of one
# shortest path between them (BFS, ties broken by vertex order). Each is an open
# trail from terminal to terminal that crosses every edge on it once, so it is
# feasible under both routings. Capped at `max_pairs` pairs (closest first).
# column_generation uses them as extra pricing starts: no out-and-back probe
# and no local move from one reaches a pass-through like [1,0,1] on a star.
"""
    pass_through_routes(net; max_pairs = 200) -> Matrix{Int}

Single-pass probes: for each pair of distinct terminals (closest pairs first, at most `max_pairs`),
the indicator vector of one shortest path between them. Feasible under both routings.
"""
function pass_through_routes(net::Network; max_pairs::Integer = 200)
    N = nchannels(net)
    g = net.graph
    T = [net.label2vertex[t] for t in net.terminals]
    rows = Tuple{Int,Vector{Int}}[]
    for (a, s) in enumerate(T)
        ds = dijkstra_shortest_paths(g, s)
        for t in T[(a+1):end]
            ds.dists[t] < typemax(Int) || continue
            n = zeros(Int, N)
            v = t
            while v != s
                u = ds.parents[v]
                n[net.edge_index[(min(u, v), max(u, v))]] += 1
                v = u
            end
            push!(rows, (ds.dists[t], n))
        end
    end
    sort!(rows; by = first)
    rows = unique(last.(rows))[1:min(max_pairs, length(rows))]
    return isempty(rows) ? zeros(Int, 0, N) : reduce(vcat, permutedims.(rows))
end

# Out-and-back probes for every channel from each of its `k` nearest terminals (by hop
# distance to the nearer endpoint): walk the shortest path from the terminal, cross the
# channel, retrace -- 2·1_path + 2e_c, feasible under both routings. `out_and_back_seed`
# keeps only the nearest terminal; pricing also needs the others, because a deep
# bounce entered from the far side (e.g. [0,10,2,2,2] on a path) is not reachable by
# local moves from the near-side seed [2,2,0,0,0] without passing through infeasible
# (disconnected) vectors.
"""
    out_and_back_routes(net; k = 3) -> Matrix{Int}

Out-and-back probes to every channel from each of its `k` nearest terminals (the
[`out_and_back_seed`](@ref) keeps only the nearest). Used as extra pricing starts by
[`column_generation`](@ref).
"""
function out_and_back_routes(net::Network; k::Integer = 3)
    N = nchannels(net)
    g = net.graph
    T = [net.label2vertex[t] for t in net.terminals]
    bfs = [dijkstra_shortest_paths(g, t) for t in T]
    rows = Vector{Int}[]
    seen = Set{Vector{Int}}()
    for (c, (lu, lv)) in enumerate(net.edges)
        u, v = net.label2vertex[lu], net.label2vertex[lv]
        dist = [min(b.dists[u], b.dists[v]) for b in bfs]
        for a in sortperm(dist)[1:min(k, length(T))]
            dist[a] < typemax(Int) || continue
            b = bfs[a]
            x = b.dists[u] <= b.dists[v] ? u : v
            n = zeros(Int, N)
            n[c] = 2
            while x != T[a]
                y = b.parents[x]
                n[net.edge_index[(min(x, y), max(x, y))]] += 2
                x = y
            end
            n in seen || (push!(seen, n); push!(rows, n))
        end
    end
    return isempty(rows) ? zeros(Int, 0, N) : reduce(vcat, permutedims.(rows))
end

# Which parameter combinations can any protocol on this network estimate?
#
# The feasible walk vectors span R^N precisely when every channel lies in a
# component containing a terminal. (Sufficiency: out-and-back to the far end
# of e gives 2*1_P + 2 e_e, and the plain out-and-back gives 2*1_P, so their
# difference 2 e_e is in the span. Necessity: a channel no walk can reach
# never appears in any route.)
"""
    identifiability(net; q = fill(0.9, N)) -> (rank, identifiable, unreachable, null_basis)

Which parameter combinations any protocol on `net` can estimate. All `N` are identifiable exactly
when every channel lies in a connected component that contains a terminal. Returns the rank of the
out-and-back probes, whether it is full, the unreachable channels, and a basis of the
unidentifiable directions (rows).
"""
function identifiability(net::Network; q::AbstractVector{<:Real} = fill(0.9, nchannels(net)))
    N = nchannels(net)
    S = out_and_back_seed(net)
    if size(S, 1) == 0
        return (rank = 0, identifiable = false, unreachable = collect(1:N),
                null_basis = Matrix{Float64}(LinearAlgebra.I, N, N))
    end
    reachable = sort(unique(i for k in 1:size(S, 1) for i in findall(>(0), S[k, :])))
    unreachable = setdiff(1:N, reachable)
    G = directions(S, q)
    r = rank(G; atol = 1e-9)
    null_basis = r < N ? permutedims(svd(G; full = true).V[:, (r+1):end]) : zeros(0, N)
    return (rank = r, identifiable = (r == N), unreachable = unreachable, null_basis = null_basis)
end

# Pricing oracle for a constrained network: hill-climb psi over feasible
# traversal vectors. This is the step a learned policy would replace.
#
#     A:  psi(n) = w(n) n^T D^-1 M^-2 D^-1 n      (bound tr M^-1)
#     D:  psi(n) = w(n) n^T D^-1 M^-1 D^-1 n      (bound N)
#
# i.e. psi(n) = w(n) n^T B n with B = D^-1 core D^-1. Before v0.4 the A core was
# used for every criterion, so D-designs were priced with the wrong sensitivity.
#
# Move set depends on routing: EulerTrail uses +-2e_i, +-(e_i+e_j) and
# +-(e_i-e_j) for i<j (the moves that keep or repair Euler parity; the
# mixed-sign pair was added in v0.4 -- without it a star cannot move from the
# out-and-back [0,0,2] to the pass-through [1,0,1]); HadamardShield has no
# parity constraint, so it additionally tries +-e_i first (needed to reach odd
# counts such as 3e_3).
#
# Search is steepest ascent: every move is scored, and the best feasible improving
# one is taken. A move changes at most two coordinates, so its score is updated in
# O(1) from Bn and <n, l>; feasibility (the expensive part) is only checked in
# descending score order. (Up to v0.4-rc the search was first-improvement in the
# fixed move order, which drifts off along whichever improving move comes first and
# missed deep single-edge bounces such as 8e_7 -- KW violations of 1.2-2.1x the bound
# on 11 of 420 depolarizing cells; see experiments/validate_v04.jl, V10.)
function price_local(net::Network, q::AbstractVector{<:Real}, M::AbstractMatrix{<:Real}, starts;
                      iters::Integer = 400, criterion::Symbol = :A)
    found = _price_local_all(net, q, M, starts; iters, criterion)
    isempty(found) && return (nothing, -Inf)
    k = argmax([v for (_, v) in found])
    return found[k]
end

# Every start's local optimum, deduplicated (first occurrence kept), as (n, psi)
# pairs in start order. Starts that are infeasible are skipped.
function _price_local_all(net::Network, q::AbstractVector{<:Real}, M::AbstractMatrix{<:Real}, starts;
                           iters::Integer = 400, criterion::Symbol = :A)
    criterion in (:A, :D) || throw(ArgumentError("pricing implemented for :A and :D"))
    N = length(q)
    Di = Diagonal(1 ./ q)
    Mi = inv(Matrix(M))
    core = criterion == :A ? Mi * Mi : Mi
    B = Matrix(Symmetric(Di * core * Di))
    l = log_shrinkage(q)

    # moves as sparse (i, a, j, b): delta = a e_i + b e_j (j == 0 -> single coordinate)
    moves = NTuple{4,Int}[]
    if net.routing isa HadamardShield
        for i in 1:N
            push!(moves, (i, 1, 0, 0)); push!(moves, (i, -1, 0, 0))
        end
    end
    for i in 1:N
        push!(moves, (i, 2, 0, 0)); push!(moves, (i, -2, 0, 0))
        for j in (i+1):N
            push!(moves, (i, 1, j, 1)); push!(moves, (i, -1, j, -1))
        end
    end
    for i in 1:N, j in (i+1):N
        push!(moves, (i, 1, j, -1)); push!(moves, (i, -1, j, 1))
    end

    score(u, quad) = u <= 1e-14 ? -Inf : 4 / expm1(2u) * quad

    out = Tuple{Vector{Int},Float64}[]
    seen = Set{Vector{Int}}()
    m = zeros(Int, N)
    cand = Tuple{Float64,Int,Float64,Float64}[]
    for s in starts
        n = Int.(collect(s))
        feasible(net, n) || continue
        Bn = B * n
        quad = dot(n, Bn)
        u = dot(n, l)
        tot = sum(n)
        v = score(u, quad)
        for _ in 1:iters
            # steepest ascent: score every move in O(1), then accept the best one that is
            # feasible (feasibility is only checked in descending score order)
            empty!(cand)
            for (idx, (i, a, j, b)) in enumerate(moves)
                n[i] + a < 0 && continue
                if j == 0
                    tot + a == 0 && continue
                    qd = quad + 2a * Bn[i] + a * a * B[i, i]
                    uu = u + a * l[i]
                else
                    n[j] + b < 0 && continue
                    tot + a + b == 0 && continue
                    qd = quad + 2 * (a * Bn[i] + b * Bn[j]) + a * a * B[i, i] + 2a * b * B[i, j] + b * b * B[j, j]
                    uu = u + a * l[i] + b * l[j]
                end
                vv = score(uu, qd)
                vv > v + 1e-12 && push!(cand, (vv, idx, qd, uu))
            end
            isempty(cand) && break
            sort!(cand; by = first, rev = true)
            accepted = false
            for (vv, idx, qd, uu) in cand
                i, a, j, b = moves[idx]
                copyto!(m, n); m[i] += a; j == 0 || (m[j] += b)
                feasible(net, m) || continue
                copyto!(n, m)
                for r in 1:N
                    Bn[r] += a * B[r, i] + (j == 0 ? 0.0 : b * B[r, j])
                end
                quad, u, v = qd, uu, vv
                tot += a + (j == 0 ? 0 : b)
                accepted = true
                break
            end
            accepted || break
        end
        if !(n in seen)
            push!(seen, copy(n))
            push!(out, (copy(n), v))
        end
    end
    return out
end
