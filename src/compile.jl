struct InfeasibleProbeError <: Exception
    msg::String
end
Base.showerror(io::IO, e::InfeasibleProbeError) = print(io, "InfeasibleProbeError: ", e.msg)

# Note on error types: malformed input (wrong length, negative entries) raises
# ArgumentError; a well-formed probe that has no valid Eulerian walk raises
# InfeasibleProbeError.
function compile(net::Network, n::AbstractVector{<:Integer})
    N = nchannels(net)
    length(n) == N || throw(ArgumentError("probe length $(length(n)) != number of channels $N"))
    all(>=(0), n) || throw(ArgumentError("probe entries must be non-negative"))
    sum(n) > 0 || throw(InfeasibleProbeError("probe has no traversals"))

    n = Int.(n)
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

    support_vertices = sort(collect(keys(adj)))

    visited = Set{Int}()
    queue = [support_vertices[1]]
    push!(visited, support_vertices[1])
    while !isempty(queue)
        v = popfirst!(queue)
        for (_, u) in adj[v]
            if !(u in visited)
                push!(visited, u)
                push!(queue, u)
            end
        end
    end
    length(visited) == length(support_vertices) ||
        throw(InfeasibleProbeError("support is disconnected"))

    odd = [v for v in support_vertices if isodd(deg[v])]

    start::Int = 0
    if isempty(odd)
        terminal_support = [v for v in support_vertices if net.isterminal[v]]
        isempty(terminal_support) &&
            throw(InfeasibleProbeError("closed walk touches no terminal"))
        start = minimum(terminal_support)
    elseif length(odd) == 2
        if !all(net.isterminal[v] for v in odd)
            bad = first(v for v in odd if !net.isterminal[v])
            throw(InfeasibleProbeError(
                "walk would have to start/end at non-terminal $(net.vertex2label[bad])"))
        end
        start = minimum(odd)
    else
        throw(InfeasibleProbeError("more than two odd-degree nodes"))
    end

    remaining = copy(n)
    ptr = Dict(v => 1 for v in support_vertices)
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
