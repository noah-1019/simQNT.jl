struct Network{NM<:NoiseModel}
    noise::NM
    edges::Vector{Tuple{Int,Int}}        # user labels; index = channel index
    terminals::Vector{Int}               # user labels, sorted, unique
    θ::Vector{Float64}                   # length N
    graph::SimpleGraph{Int}              # vertices 1:V
    label2vertex::Dict{Int,Int}
    vertex2label::Vector{Int}
    edge_index::Dict{Tuple{Int,Int},Int} # (min(u,v), max(u,v)) in INTERNAL vertices → channel index
    isterminal::BitVector                # indexed by internal vertex
end

function Network(edges::AbstractVector{<:Tuple{<:Integer,<:Integer}},
                  terminals::AbstractVector{<:Integer},
                  θ; noise::NoiseModel = BitFlip())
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

    return Network{typeof(noise)}(noise, edges, terminals, θvec, g,
                                   label2vertex, vertex2label, edge_index, isterminal)
end

nchannels(net::Network) = length(net.edges)
nnodes(net::Network) = nv(net.graph)
terminals(net::Network) = net.terminals
edges(net::Network) = net.edges

function Base.show(io::IO, net::Network{NM}) where {NM}
    print(io, "Network{$NM}: $(nnodes(net)) nodes, $(nchannels(net)) channels, ",
          "$(length(net.terminals)) terminals")
end
