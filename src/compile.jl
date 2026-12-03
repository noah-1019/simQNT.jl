"""
    InfeasibleProbeError(msg)

Thrown by [`compile`](@ref) for a well-formed probe that no walk on the network realizes under
its routing. Malformed probes (wrong length, negative entries) throw `ArgumentError` instead.
"""
struct InfeasibleProbeError <: Exception
    msg::String
end
Base.showerror(io::IO, e::InfeasibleProbeError) = print(io, "InfeasibleProbeError: ", e.msg)

# Note on error types: malformed input (wrong length, negative entries) raises
# ArgumentError; a well-formed probe that has no valid walk raises InfeasibleProbeError.
function _validate_probe_shape(net::Network, n::AbstractVector{<:Integer})
    N = nchannels(net)
    length(n) == N || throw(ArgumentError("probe length $(length(n)) != number of channels $N"))
    all(>=(0), n) || throw(ArgumentError("probe entries must be non-negative"))
    nothing
end

"""
    feasible(net, n) -> Bool

Whether the probe `n` can be realized by a walk under `net`'s routing (see [`EulerTrail`](@ref)
and [`HadamardShield`](@ref) for the conditions). The zero probe is never feasible.
"""
function feasible(net::Network{<:NoiseModel,EulerTrail}, n::AbstractVector{<:Integer})
    _validate_probe_shape(net, n)
    ok, _, _ = _euler_check(net, n)
    return ok
end

function feasible(net::Network{<:NoiseModel,HadamardShield}, n::AbstractVector{<:Integer})
    _validate_probe_shape(net, n)
    S = findall(>(0), n)
    isempty(S) && return false
    return all(net.channel_reachable[i] for i in S)
end

"""
    compile(net, n) -> Walk

Turn a probe vector `n` (sensing traversal counts, one per channel) into a runnable
[`Walk`](@ref) that starts and ends at terminals.

- [`EulerTrail`](@ref): an Euler trail (Hierholzer) over the multigraph that has `nᵢ` copies of
  channel `i`; every hop senses.
- [`HadamardShield`](@ref): from the terminal closest to the support, the walk takes a shielded
  shortest path to the nearest unvisited support channel, bounces across it `nᵢ` times, and
  repeats; it ends with a shielded shortest path to the nearest terminal.

Throws [`InfeasibleProbeError`](@ref) if no such walk exists.
"""
function compile(net::Network{<:NoiseModel,EulerTrail}, n::AbstractVector{<:Integer})
    _validate_probe_shape(net, n)
    return _compile_euler(net, Int.(n))
end

function compile(net::Network{<:NoiseModel,HadamardShield}, n::AbstractVector{<:Integer})
    _validate_probe_shape(net, n)
    return _compile_shield(net, Int.(n))
end

# ---------------------------------------------------------------------------
# EulerTrail routing (v1 behaviour): every hop senses; feasibility = Euler
# condition on the support of n.
# ---------------------------------------------------------------------------

function _adjacency(net::Network, n::AbstractVector{<:Integer})
    S = findall(>(0), n)
    V = nnodes(net)
    deg = zeros(Int, V)
    adj = Dict{Int,Vector{Tuple{Int,Int}}}()   # vertex => (channel, other endpoint)
    for i in S
        u, v = net.edges[i]
        iu, iv = net.label2vertex[u], net.label2vertex[v]
        deg[iu] += n[i]
        deg[iv] += n[i]
        get!(adj, iu, Tuple{Int,Int}[])
        get!(adj, iv, Tuple{Int,Int}[])
        push!(adj[iu], (i, iv))
        push!(adj[iv], (i, iu))
    end
    for v in keys(adj)
        sort!(adj[v], by = first)
    end
    return S, deg, adj
end

function _euler_check(net::Network, n::AbstractVector{<:Integer})
    S, deg, adj = _adjacency(net, n)
    isempty(S) && return (false, 0, "probe has no traversals")

    support_vertices = sort(collect(keys(adj)))
    visited = Set{Int}([support_vertices[1]])
    queue = [support_vertices[1]]
    while !isempty(queue)
        v = popfirst!(queue)
        for (_, u) in adj[v]
            if !(u in visited)
                push!(visited, u)
                push!(queue, u)
            end
        end
    end
    length(visited) == length(support_vertices) || return (false, 0, "support is disconnected")

    odd = [v for v in support_vertices if isodd(deg[v])]
    if isempty(odd)
        terminal_support = [v for v in support_vertices if net.isterminal[v]]
        isempty(terminal_support) && return (false, 0, "closed walk touches no terminal")
        return (true, minimum(terminal_support), "")
    elseif length(odd) == 2
        if !all(net.isterminal[v] for v in odd)
            bad = first(v for v in odd if !net.isterminal[v])
            return (false, 0, "walk would have to start/end at non-terminal $(net.vertex2label[bad])")
        end
        return (true, minimum(odd), "")
    else
        return (false, 0, "more than two odd-degree nodes")
    end
end

function _compile_euler(net::Network, n::Vector{Int})
    ok, start, why = _euler_check(net, n)
    ok || throw(InfeasibleProbeError(why))

    _, _, adj = _adjacency(net, n)
    remaining = copy(n)
    ptr = Dict(v => 1 for v in keys(adj))
    stack = [start]
    out = Int[]
    while !isempty(stack)
        v = stack[end]
        lst = adj[v]
        while ptr[v] <= length(lst) && remaining[lst[ptr[v]][1]] == 0
            ptr[v] += 1
        end
        if ptr[v] <= length(lst)
            (i, u) = lst[ptr[v]]
            remaining[i] -= 1
            push!(stack, u)
        else
            push!(out, pop!(stack))
        end
    end
    reverse!(out)

    nodes = [net.vertex2label[v] for v in out]
    return Walk(net, nodes)
end

# ---------------------------------------------------------------------------
# HadamardShield routing: sensing bounces on the support channels, stitched
# together by shielded (H-sandwiched) shortest-path transits. Every non-empty
# support is feasible on a connected network as long as every support channel
# is reachable from some terminal.
# ---------------------------------------------------------------------------

function _dijkstra_from(cache::Dict{Int,Graphs.DijkstraState{Int,Int}}, g::SimpleGraph, s::Int)
    get!(cache, s) do
        dijkstra_shortest_paths(g, s)
    end
end

function _shield_dist(cache, g, s::Int, t::Int)
    s == t && return 0
    return _dijkstra_from(cache, g, s).dists[t]
end

function _shield_path(cache, g, s::Int, t::Int)
    s == t && return [s]
    return enumerate_paths(_dijkstra_from(cache, g, s), t)
end

function _compile_shield(net::Network, n::Vector{Int})
    sum(n) > 0 || throw(InfeasibleProbeError("probe has no traversals"))
    S = sort(findall(>(0), n))
    g = net.graph
    cache = Dict{Int,Graphs.DijkstraState{Int,Int}}()
    ends = Dict(i => (net.label2vertex[net.edges[i][1]], net.label2vertex[net.edges[i][2]]) for i in S)
    terminal_vertices = sort(findall(net.isterminal))

    dist(s, t) = _shield_dist(cache, g, s, t)
    path(s, t) = _shield_path(cache, g, s, t)

    # Step 3: pick the starting terminal.
    best = nothing
    for t in terminal_vertices, i in S, a in ends[i]
        key = (dist(t, a), net.vertex2label[t], net.vertex2label[a])
        if best === nothing || key < best[1]
            best = (key, t)
        end
    end
    d0 = best[1][1]
    d0 == typemax(Int) && throw(InfeasibleProbeError("channel is not reachable from any terminal"))
    cur = best[2]

    nodes = Int[cur]
    shielded = Bool[]

    remaining = copy(S)
    while !isempty(remaining)
        best2 = nothing
        for i in remaining, a in ends[i]
            key = (dist(cur, a), i, net.vertex2label[a])
            if best2 === nothing || key < best2[1]
                best2 = (key, i, a)
            end
        end
        d, i, a = best2[1][1], best2[2], best2[3]
        d == typemax(Int) && throw(InfeasibleProbeError("channel $i is not reachable from any terminal"))

        p = path(cur, a)
        for v in p[2:end]
            push!(nodes, v)
            push!(shielded, true)
        end

        b = ends[i][1] == a ? ends[i][2] : ends[i][1]
        for k in 1:n[i]
            push!(nodes, isodd(k) ? b : a)
            push!(shielded, false)
        end

        cur = nodes[end]
        deleteat!(remaining, findfirst(==(i), remaining))
    end

    # Step 5: return to the nearest terminal.
    best3 = nothing
    for t in terminal_vertices
        key = (dist(cur, t), net.vertex2label[t])
        if best3 === nothing || key < best3[1]
            best3 = (key, t)
        end
    end
    d, tend = best3[1][1], best3[2]
    d == typemax(Int) && throw(InfeasibleProbeError("no terminal reachable from the end of the walk"))
    p = path(cur, tend)
    for v in p[2:end]
        push!(nodes, v)
        push!(shielded, true)
    end

    labels = [net.vertex2label[v] for v in nodes]
    return Walk(net, labels; shielded = shielded)
end
