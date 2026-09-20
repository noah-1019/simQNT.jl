struct Hop
    from::Int       # internal vertex
    to::Int         # internal vertex
    channel::Int    # channel index
end

struct Walk
    nodes::Vector{Int}   # user labels, length L+1
    hops::Vector{Hop}    # length L
    probe::Vector{Int}   # traversal counts, length N (derived, cached)
end

function Walk(net::Network, nodes::AbstractVector{<:Integer})
    length(nodes) >= 2 || throw(ArgumentError("walk must have at least 2 nodes"))

    nodes = Int.(nodes)
    for l in nodes
        haskey(net.label2vertex, l) || throw(ArgumentError("unknown node label: $l"))
    end

    net.isterminal[net.label2vertex[nodes[1]]] ||
        throw(ArgumentError("walk must start at a terminal, got $(nodes[1])"))
    net.isterminal[net.label2vertex[nodes[end]]] ||
        throw(ArgumentError("walk must end at a terminal, got $(nodes[end])"))

    hops = Vector{Hop}(undef, length(nodes) - 1)
    probevec = zeros(Int, nchannels(net))
    for k in 1:(length(nodes)-1)
        u, v = nodes[k], nodes[k+1]
        iu, iv = net.label2vertex[u], net.label2vertex[v]
        key = (min(iu, iv), max(iu, iv))
        haskey(net.edge_index, key) ||
            throw(ArgumentError("($u, $v) is not an edge"))
        channel = net.edge_index[key]
        hops[k] = Hop(iu, iv, channel)
        probevec[channel] += 1
    end

    return Walk(nodes, hops, probevec)
end

probe(w::Walk) = w.probe
probe(net::Network, nodes::AbstractVector{<:Integer}) = probe(Walk(net, nodes))

Base.length(w::Walk) = length(w.hops)

function Base.show(io::IO, w::Walk)
    print(io, "Walk: ", join(w.nodes, " → "), "  ($(length(w)) hops)")
end
