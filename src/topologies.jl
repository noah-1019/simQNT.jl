# Straight ports of ../SDP_solver/src/graph_builders.py, same 0-indexed labels
# and the same edge ordering (edge order defines channel indices).

function star(n::Integer)
    edges = [(0, i) for i in 1:n]
    terminals = collect(1:n)
    return (edges, terminals)
end

function path(n::Integer)
    edges = [(i - 1, i) for i in 1:(n-1)]
    terminals = [0, n - 1]
    return (edges, terminals)
end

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
