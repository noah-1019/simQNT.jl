"""
    Network(edges, terminals, θ; noise = BitFlip(), routing = default for noise)

A quantum network: an undirected graph whose edges are noisy channels, a set of terminal nodes
where qubits are prepared in `|0⟩` and measured in `Z`, and one noise strength per channel.

# Arguments
- `edges::Vector{Tuple{Int,Int}}`: undirected edges with arbitrary integer node labels. The position
  of an edge in this vector is its **channel index**: the index of its `θ` and of its count in a
  probe. Self-loops and duplicate edges throw an `ArgumentError`.
- `terminals`: non-empty list of node labels that appear in some edge.
- `θ`: one noise strength per channel, or a scalar applied to every channel. Must lie in
  `[0, 1/2]` for `BitFlip` and `[0, 3/4]` for `Depolarizing`.
- `noise`: [`BitFlip`](@ref) or [`Depolarizing`](@ref).
- `routing`: [`HadamardShield`](@ref) (default for bit flip) or [`EulerTrail`](@ref) (default,
  and only option, for depolarizing).

Labels are mapped internally to `Graphs.jl` vertices `1:V` by sorting; the public API always uses
your labels.

# Example
```julia
edges, terminals = dumbbell(2, 2)
net = Network(edges, terminals, [0.05, 0.1, 0.15, 0.2, 0.25])
```
"""
struct Network{NM<:NoiseModel, R<:Routing}
    noise::NM
    routing::R
    edges::Vector{Tuple{Int,Int}}        # user labels; index = channel index
    terminals::Vector{Int}               # user labels, sorted, unique
    θ::Vector{Float64}                   # length N
    graph::SimpleGraph{Int}              # vertices 1:V
    label2vertex::Dict{Int,Int}
    vertex2label::Vector{Int}
    edge_index::Dict{Tuple{Int,Int},Int} # (min(u,v), max(u,v)) in INTERNAL vertices → channel index
    isterminal::BitVector                # indexed by internal vertex
    channel_reachable::BitVector         # channel i lies in a component containing a terminal
end

function _channel_reachable(g::SimpleGraph, isterminal::BitVector,
                             edges::Vector{Tuple{Int,Int}}, label2vertex::Dict{Int,Int})
    V = nv(g)
    reached = falses(V)
    queue = Int[]
    for v in 1:V
        if isterminal[v]
            reached[v] = true
            push!(queue, v)
        end
    end
    head = 1
    while head <= length(queue)
        v = queue[head]; head += 1
        for u in neighbors(g, v)
            if !reached[u]
                reached[u] = true
                push!(queue, u)
            end
        end
    end
    return BitVector([reached[label2vertex[u]] || reached[label2vertex[v]] for (u, v) in edges])
end

function Network(edges::AbstractVector{<:Tuple{<:Integer,<:Integer}},
                  terminals::AbstractVector{<:Integer},
                  θ; noise::NoiseModel = BitFlip(), routing::Routing = default_routing(noise))
    routing isa HadamardShield && !supports_shield(noise) &&
        throw(ArgumentError("HadamardShield requires bit-flip noise"))

    length(edges) >= 1 || throw(ArgumentError("edges must be non-empty"))

    edges = [(Int(u), Int(v)) for (u, v) in edges]

    seen = Set{Tuple{Int,Int}}()
    for (u, v) in edges
        u == v && throw(ArgumentError("self-loop not allowed: ($u, $u)"))
        key = (min(u, v), max(u, v))
        key in seen && throw(ArgumentError("duplicate edge: ($u, $v)"))
        push!(seen, key)
    end

    length(terminals) >= 1 || throw(ArgumentError("terminals must be non-empty"))
    terminals = sort(unique(Int.(terminals)))

    labels = sort(unique(Int[l for e in edges for l in e]))
    V = length(labels)
    label2vertex = Dict(l => i for (i, l) in enumerate(labels))
    vertex2label = labels

    for t in terminals
        haskey(label2vertex, t) || throw(ArgumentError("terminal $t does not appear in any edge"))
    end

    N = length(edges)
    θvec = θ isa Real ? fill(Float64(θ), N) : Vector{Float64}(θ)
    length(θvec) == N || throw(ArgumentError("length(θ) must equal number of edges ($N)"))
    tmax = θmax(noise)
    for (i, θi) in enumerate(θvec)
        0 <= θi <= tmax || throw(ArgumentError("θ[$i] = $θi is outside [0, $tmax] for $(typeof(noise))"))
    end

    g = SimpleGraph(V)
    edge_index = Dict{Tuple{Int,Int},Int}()
    for (i, (u, v)) in enumerate(edges)
        iu, iv = label2vertex[u], label2vertex[v]
        add_edge!(g, iu, iv)
        edge_index[(min(iu, iv), max(iu, iv))] = i
    end

    isterminal = falses(V)
    for t in terminals
        isterminal[label2vertex[t]] = true
    end

    channel_reachable = _channel_reachable(g, isterminal, edges, label2vertex)

    return Network{typeof(noise),typeof(routing)}(noise, routing, edges, terminals, θvec, g,
                                   label2vertex, vertex2label, edge_index, isterminal, channel_reachable)
end

"""
    nchannels(net) -> Int

Number of channels (edges) `N`: the length of `θ` and of every probe.
"""
nchannels(net::Network) = length(net.edges)
"""
    nnodes(net) -> Int

Number of nodes in the network.
"""
nnodes(net::Network) = nv(net.graph)
terminals(net::Network) = net.terminals
edges(net::Network) = net.edges
routing(net::Network) = net.routing

function Base.show(io::IO, net::Network{NM,R}) where {NM,R}
    print(io, "Network{$NM, $R}: $(nnodes(net)) nodes, $(nchannels(net)) channels, ",
          "$(length(net.terminals)) terminals")
end
