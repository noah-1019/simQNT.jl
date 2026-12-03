# Straight ports of ../SDP_solver/src/graph_builders.py, same 0-indexed labels
# and the same edge ordering (edge order defines channel indices).

"""
    star(n) -> (edges, terminals)

Star with centre `0` and `n` leaves `1:n`, all of them terminals. Channel `i` is `(0, i)`.
"""
function star(n::Integer)
    edges = [(0, i) for i in 1:n]
    terminals = collect(1:n)
    return (edges, terminals)
end

"""
    path(n) -> (edges, terminals)

Path on nodes `0:n-1` (so `n - 1` channels), with terminals at the two ends. Channel `i` is
`(i - 1, i)`.
"""
function path(n::Integer)
    edges = [(i - 1, i) for i in 1:(n-1)]
    terminals = [0, n - 1]
    return (edges, terminals)
end

"""
    dumbbell(n, m) -> (edges, terminals)

Two hubs joined by a bridge: hub `0` with terminal leaves `1:n`, and hub `n + m + 1` with terminal
leaves `n+1:n+m`. Channels are the `n` left spokes, then the `m` right spokes, then the bridge last
(`n + m + 1` channels).
"""
function dumbbell(n::Integer, m::Integer)
    hub1 = 0
    hub2 = n + m + 1

    terminals1 = collect(1:n)
    terminals2 = collect((n+1):(n+m))

    edges = [(hub1, i) for i in terminals1]
    append!(edges, [(hub2, j) for j in terminals2])
    push!(edges, (hub1, hub2))

    terminals = vcat(terminals1, terminals2)
    return (edges, terminals)
end

# complete_tree(N; branching = 2) -> (edges, terminals)
#
# Complete b-ary tree with N edges (N + 1 nodes, labels 0:N, root 0): node i's
# parent is (i - 1) ÷ b, so every level except the last is full and the last
# level is filled left to right. Edges are (parent, child) for child = 1:N --
# BFS order, so channel i is the edge into node i. Terminals are the root plus
# every leaf (nodes with no children, i.e. i with b*i + 1 > N); leaves can sit
# on two adjacent levels.
#
# complete_tree(b + b^2 + ... + b^g; branching = b) == full_tree(g, b), edge
# for edge: both walk the infinite b-ary tree in the same BFS/level order and
# stop at the same node count.
"""
    complete_tree(N; branching = 2) -> (edges, terminals)

Complete `branching`-ary tree with exactly `N` channels (nodes `0:N`, root `0`): every level but
the last is full and the last fills left to right. Channel `i` is the edge into node `i`.
Terminals are the root and every leaf (leaves can sit on two adjacent levels).
`complete_tree(b + b^2 + … + b^g; branching = b)` equals `full_tree(g, b)` edge for edge.
"""
function complete_tree(N::Integer; branching::Integer = 2)
    N >= 1 || throw(ArgumentError("N must be >= 1"))
    branching >= 1 || throw(ArgumentError("branching must be >= 1"))

    edges = [(((i - 1) ÷ branching), i) for i in 1:N]
    terminals = [0]
    for i in 0:N
        branching * i + 1 > N && push!(terminals, i)
    end
    return (edges, unique(terminals))
end

"""
    full_tree(g, n) -> (edges, terminals)

Full tree of depth `g` and branching factor `n`, nodes labelled in breadth-first order from the
root `0`. Terminals are the root and the leaves on the last level.
"""
function full_tree(g::Integer, n::Integer)
    edges = Tuple{Int,Int}[]
    current_level = [0]
    next_id = 1

    for _ in 1:g
        next_level = Int[]
        for parent in current_level
            for _ in 1:n
                child = next_id
                next_id += 1
                push!(edges, (parent, child))
                push!(next_level, child)
            end
        end
        current_level = next_level
    end

    terminals = vcat([0], current_level)
    return (edges, terminals)
end

# random_graph(n, m, p; rng, max_tries) -> (edges, terminals)
#
# Erdős–Rényi G(n, p) conditioned on connectivity by rejection sampling, then
# m terminals drawn uniformly without replacement. Nodes are labelled 0:n-1
# like every other builder; edges are returned in lexicographic (u, v) order,
# u < v, matching Graphs.edges(g) — the position in this vector is the channel
# index, as always. The graph is drawn before the terminals so the rng stream
# is documented and reproducible.
#
# Shared with the (n, m; ne) method below through `_random_graph`, which takes
# the sampler as a closure so the two methods cannot drift apart.
function _random_graph(n::Integer, m::Integer, draw, desc::String;
                        rng::AbstractRNG, max_tries::Integer)
    n >= 2 || throw(ArgumentError("n must be >= 2"))
    1 <= m <= n || throw(ArgumentError("m must satisfy 1 <= m <= n"))

    g = nothing
    for _ in 1:max_tries
        candidate = draw()
        if is_connected(candidate)
            g = candidate
            break
        end
    end
    g === nothing && throw(ArgumentError("no connected $desc in $max_tries draws"))

    edges = [(src(e) - 1, dst(e) - 1) for e in Graphs.edges(g)]
    terminals = sort(shuffle(rng, 0:(n-1))[1:m])
    return (edges, terminals)
end

"""
    random_graph(n, m, p; rng = default_rng(), max_tries = 10_000) -> (edges, terminals)
    random_graph(n, m; ne, rng = default_rng(), max_tries = 10_000) -> (edges, terminals)

Random connected graph on nodes `0:n-1` with `m` terminals drawn uniformly without replacement.
The first method draws Erdős–Rényi `G(n, p)`; the second draws `G(n, ne)` with exactly `ne` edges
(`n - 1 ≤ ne ≤ n(n - 1)/2`). Both condition on connectivity by rejection sampling and throw after
`max_tries` disconnected draws. Edges come in lexicographic `(u, v)` order with `u < v`. The graph
is drawn before the terminals, so the result is reproducible from `rng`.
"""
function random_graph(n::Integer, m::Integer, p::Real;
                       rng::AbstractRNG = Random.default_rng(), max_tries::Integer = 10_000)
    0 < p <= 1 || throw(ArgumentError("p must satisfy 0 < p <= 1"))
    return _random_graph(n, m, () -> erdos_renyi(n, p; rng = rng), "G($n, $p)"; rng, max_tries)
end

# random_graph(n, m; ne, rng, max_tries) -> (edges, terminals)
#
# G(n, ne): exactly `ne` edges, uniform over simple graphs on n nodes,
# conditioned on connectivity by rejection sampling. Same labelling, edge
# ordering and terminal draw as the (n, m, p) method above. Requires
# n-1 <= ne <= n(n-1)/2 (a connected simple graph on n nodes needs at least
# n-1 edges and can hold at most n(n-1)/2).
function random_graph(n::Integer, m::Integer; ne::Integer,
                       rng::AbstractRNG = Random.default_rng(), max_tries::Integer = 10_000)
    n - 1 <= ne <= n * (n - 1) ÷ 2 ||
        throw(ArgumentError("ne must satisfy n-1 <= ne <= n(n-1)/2 (got ne=$ne, n=$n)"))
    return _random_graph(n, m, () -> erdos_renyi(n, ne; rng = rng), "G($n, $ne)"; rng, max_tries)
end
