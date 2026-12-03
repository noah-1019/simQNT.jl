struct Hop
    from::Int       # internal vertex
    to::Int         # internal vertex
    channel::Int    # channel index
    shielded::Bool
end

"""
    Walk(net, nodes; shielded = falses(length(nodes) - 1))

An explicit route: the node sequence `[v₀, …, v_L]` (user labels) with one shield flag per hop.
Both ends must be terminals and every consecutive pair must be an edge. A sensing hop
(`shielded = false`) accumulates channel noise and counts toward [`probe`](@ref); a shielded hop
(bit flip only) is an `H … H` sandwich, adds no noise and counts toward [`transit`](@ref).

Usually produced by [`compile`](@ref) rather than built by hand. `length(w)` is the number of hops.
"""
struct Walk
    nodes::Vector{Int}   # user labels, length L+1
    hops::Vector{Hop}    # length L
    probe::Vector{Int}   # SENSING traversal counts, length N (derived, cached)
    transit::Vector{Int} # SHIELDED traversal counts, length N (derived, cached)
end

function Walk(net::Network, nodes::AbstractVector{<:Integer};
              shielded::AbstractVector{Bool} = falses(length(nodes) - 1))
    length(nodes) >= 2 || throw(ArgumentError("walk must have at least 2 nodes"))
    length(shielded) == length(nodes) - 1 ||
        throw(ArgumentError("length(shielded) must equal length(nodes) - 1"))
    any(shielded) && !supports_shield(net.noise) &&
        throw(ArgumentError("shielded hops need bit-flip noise"))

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
    transitvec = zeros(Int, nchannels(net))
    for k in 1:(length(nodes)-1)
        u, v = nodes[k], nodes[k+1]
        iu, iv = net.label2vertex[u], net.label2vertex[v]
        key = (min(iu, iv), max(iu, iv))
        haskey(net.edge_index, key) ||
            throw(ArgumentError("($u, $v) is not an edge"))
        channel = net.edge_index[key]
        sh = shielded[k]
        hops[k] = Hop(iu, iv, channel, sh)
        if sh
            transitvec[channel] += 1
        else
            probevec[channel] += 1
        end
    end

    return Walk(nodes, hops, probevec, transitvec)
end

"""
    probe(w::Walk) -> Vector{Int}
    probe(net, nodes) -> Vector{Int}

Sensing traversal counts of a walk, one per channel: the probe vector `n` it realizes.
"""
probe(w::Walk) = w.probe
probe(net::Network, nodes::AbstractVector{<:Integer}) = probe(Walk(net, nodes))
"""
    transit(w::Walk) -> Vector{Int}

Shielded traversal counts of a walk, one per channel. All zero under [`EulerTrail`](@ref).
"""
transit(w::Walk) = w.transit
nshielded(w::Walk) = count(h -> h.shielded, w.hops)

Base.length(w::Walk) = length(w.hops)
