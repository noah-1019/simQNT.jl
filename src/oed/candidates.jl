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
    return isempty(rows) ? zeros(Int, 0, N) : reduce(vcat, (permutedims(r) for r in rows))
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

# Which parameter combinations can any protocol on this network estimate?
#
# The feasible walk vectors span R^N precisely when every channel lies in a
# component containing a terminal. (Sufficiency: out-and-back to the far end
# of e gives 2*1_P + 2 e_e, and the plain out-and-back gives 2*1_P, so their
# difference 2 e_e is in the span. Necessity: a channel no walk can reach
# never appears in any route.)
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
# Move set depends on routing: EulerTrail uses +-2e_i and +-(e_i+e_j) for
# i<j (parity-preserving/repairing moves); HadamardShield has no parity
# constraint, so it additionally tries +-e_i first (needed to reach odd
# counts such as 3e_3).
function price_local(net::Network, q::AbstractVector{<:Real}, M::AbstractMatrix{<:Real}, starts;
                      iters::Integer = 400)
    N = length(q)
    Di = Diagonal(1 ./ q)
    Mi = inv(M)
    B = Di * (Mi * Mi) * Di
    logq = log.(q)

    function psi(n::AbstractVector{<:Real})
        Q2 = exp(2 * dot(n, logq))
        Q2 >= 1 - 1e-14 && return -Inf
        return 4 * Q2 / (1 - Q2) * dot(n, B * n)
    end

    moves = Vector{Int}[]
    if net.routing isa HadamardShield
        for i in 1:N
            e = zeros(Int, N); e[i] = 1
            push!(moves, copy(e)); push!(moves, -e)
        end
    end
    for i in 1:N
        e = zeros(Int, N); e[i] = 2
        push!(moves, copy(e)); push!(moves, -e)
        for j in (i+1):N
            f = zeros(Int, N); f[i] = 1; f[j] = 1
            push!(moves, copy(f)); push!(moves, -f)
        end
    end

    best, bestv = nothing, -Inf
    for s in starts
        n = Int.(collect(s))
        feasible(net, n) || continue
        v = psi(Float64.(n))
        for _ in 1:iters
            improved = false
            for dmv in moves
                m = n .+ dmv
                (any(<(0), m) || sum(m) == 0 || !feasible(net, m)) && continue
                vv = psi(Float64.(m))
                if vv > v + 1e-12
                    n, v = m, vv
                    improved = true
                    break
                end
            end
            improved || break
        end
        if v > bestv
            best, bestv = copy(n), v
        end
    end
    return (best, bestv)
end
