module simQNTMakieExt

using simQNT
using Makie
using GraphMakie
using Graphs
import GraphMakie.NetworkLayout

const Point2f = Makie.Point2f

# ---------------------------------------------------------------------------
# Layout
# ---------------------------------------------------------------------------

# Layered tree layout: BFS from the smallest user label, x = leaf-counter
# average, y = -depth. A generalization of the Python `_tree_layout` (which
# assumed a literal rooted tree) to any connected graph: extra non-tree edges
# are simply drawn on top of the BFS-tree positions.
function _tree_positions(net::simQNT.Network)
    V = simQNT.nnodes(net)
    root = net.label2vertex[minimum(keys(net.label2vertex))]
    parent = zeros(Int, V)
    depth = fill(-1, V)
    depth[root] = 0
    order = [root]
    head = 1
    while head <= length(order)
        v = order[head]
        head += 1
        for u in neighbors(net.graph, v)
            if depth[u] == -1
                depth[u] = depth[v] + 1
                parent[u] = v
                push!(order, u)
            end
        end
    end
    children = [Int[] for _ in 1:V]
    for v in order
        v == root && continue
        push!(children[parent[v]], v)
    end
    x = zeros(Float64, V)
    leaf_counter = Ref(0.0)
    function assign_x(v)
        if isempty(children[v])
            x[v] = leaf_counter[]
            leaf_counter[] += 1
        else
            for c in children[v]
                assign_x(c)
            end
            x[v] = sum(x[c] for c in children[v]) / length(children[v])
        end
    end
    assign_x(root)
    return [Point2f(x[v], -depth[v]) for v in 1:V]
end

function simQNT.layout_positions(net::simQNT.Network, layout::Symbol)
    layout === :tree || throw(ArgumentError("unknown layout symbol :$layout (use :tree, a NetworkLayout algorithm, or a Vector{Point2f})"))
    return _tree_positions(net)
end
simQNT.layout_positions(net::simQNT.Network, layout::NetworkLayout.AbstractLayout) = Point2f.(layout(net.graph))
simQNT.layout_positions(net::simQNT.Network, layout::AbstractVector) = Point2f.(layout)

# ---------------------------------------------------------------------------
# Shared helpers
# ---------------------------------------------------------------------------

# GraphMakie iterates edges(g) (sorted (src, dst)), which is not channel
# order -- map each drawn edge back to its channel index once and reuse it.
function _chan_of(net::simQNT.Network)
    return [net.edge_index[(min(src(e), dst(e)), max(src(e), dst(e)))] for e in collect(Graphs.edges(net.graph))]
end

_node_colors(net::simQNT.Network) = [t ? :seagreen : :lightgray for t in net.isterminal]
_node_labels(net::simQNT.Network) = string.(net.vertex2label)

function _new_axis(fig)
    ax = Axis(fig[1, 1])
    hidedecorations!(ax)
    hidespines!(ax)
    return ax
end

# ---------------------------------------------------------------------------
# Network view
# ---------------------------------------------------------------------------

function simQNT.visualize!(ax::Makie.Axis, net::simQNT.Network; layout = :tree, kwargs...)
    pos = simQNT.layout_positions(net, layout)
    chan = _chan_of(net)
    elabels = ["$(i): θ=$(net.θ[i])" for i in chan]
    graphplot!(ax, net.graph; layout = pos, node_color = _node_colors(net), node_size = 30,
               nlabels = _node_labels(net), nlabels_align = (:center, :center),
               elabels, elabels_fontsize = 10, edge_color = :steelblue, edge_width = 2, kwargs...)
    return ax
end

function simQNT.visualize(net::simQNT.Network; layout = :tree, size = (500, 400), kwargs...)
    fig = Figure(; size)
    ax = _new_axis(fig)
    simQNT.visualize!(ax, net; layout, kwargs...)
    return fig
end

# ---------------------------------------------------------------------------
# Probe view
# ---------------------------------------------------------------------------

function simQNT.visualize!(ax::Makie.Axis, net::simQNT.Network, n::AbstractVector{<:Integer};
                            layout = :tree, kwargs...)
    length(n) == simQNT.nchannels(net) ||
        throw(ArgumentError("probe length $(length(n)) != number of channels $(simQNT.nchannels(net))"))
    pos = simQNT.layout_positions(net, layout)
    chan = _chan_of(net)
    n_of_edge = n[chan]
    elabels = [k > 0 ? "n=$k" : "" for k in n_of_edge]
    edge_color = [k > 0 ? Makie.to_color(:firebrick) : Makie.to_color((:gray, 0.3)) for k in n_of_edge]
    edge_width = [1 + 2k for k in n_of_edge]
    graphplot!(ax, net.graph; layout = pos, node_color = _node_colors(net), node_size = 30,
               nlabels = _node_labels(net), nlabels_align = (:center, :center),
               elabels, edge_color, edge_width, kwargs...)
    return ax
end

function simQNT.visualize(net::simQNT.Network, n::AbstractVector{<:Integer}; layout = :tree,
                           size = (500, 400), kwargs...)
    fig = Figure(; size)
    ax = _new_axis(fig)
    simQNT.visualize!(ax, net, n; layout, kwargs...)
    return fig
end

# ---------------------------------------------------------------------------
# Protocol view: faded network underneath, then two digraph overlays --
# sensing hops solid firebrick, shielded hops dashed gray, each directed
# edge labelled with its step numbers, curved so opposite directions
# separate.
# ---------------------------------------------------------------------------

function simQNT.visualize!(ax::Makie.Axis, net::simQNT.Network, w::simQNT.Walk; layout = :tree, kwargs...)
    pos = simQNT.layout_positions(net, layout)
    V = simQNT.nnodes(net)

    graphplot!(ax, net.graph; layout = pos, node_color = _node_colors(net), node_size = 30,
               nlabels = _node_labels(net), nlabels_align = (:center, :center),
               edge_color = Makie.to_color((:gray, 0.3)))

    dg = SimpleDiGraph(V)
    steps = Dict{Tuple{Int,Int},Vector{Int}}()
    shieldmap = Dict{Tuple{Int,Int},Bool}()
    for (k, h) in enumerate(w.hops)
        key = (h.from, h.to)
        add_edge!(dg, h.from, h.to)
        push!(get!(steps, key, Int[]), k)
        shieldmap[key] = h.shielded
    end
    dedges = collect(Graphs.edges(dg))
    graphplot!(ax, dg; layout = pos, node_color = _node_colors(net), node_size = 30,
               nlabels = _node_labels(net), nlabels_align = (:center, :center),
               elabels = [join(steps[(src(e), dst(e))], ",") for e in dedges],
               edge_color = [shieldmap[(src(e), dst(e))] ? :gray : :firebrick for e in dedges],
               linestyle = [shieldmap[(src(e), dst(e))] ? :dash : :solid for e in dedges],
               arrow_show = true, arrow_shift = :end, curve_distance = 0.15,
               curve_distance_usage = true, kwargs...)
    return ax
end

function simQNT.visualize(net::simQNT.Network, w::simQNT.Walk; layout = :tree, size = (500, 400), kwargs...)
    fig = Figure(; size)
    ax = _new_axis(fig)
    simQNT.visualize!(ax, net, w; layout, kwargs...)
    return fig
end

# ---------------------------------------------------------------------------
# Design view: one probe view per support row (heaviest first), small
# multiples in a grid.
# ---------------------------------------------------------------------------

function simQNT.visualize(net::simQNT.Network, d::simQNT.Design; tol::Real = 1e-4, layout = :tree,
                           ncols::Integer = 3, kwargs...)
    rows = simQNT.table(d; tol)
    pos = simQNT.layout_positions(net, layout)
    nrows = cld(length(rows), ncols)
    fig = Figure(size = (ncols * 260, nrows * 220))
    for (idx, row) in enumerate(rows)
        r = div(idx - 1, ncols) + 1
        c = mod(idx - 1, ncols) + 1
        title = "p = $(round(row.p, digits = 3))  Q = $(round(row.Q, digits = 3))"
        ax = Axis(fig[r, c]; title)
        hidedecorations!(ax)
        hidespines!(ax)
        simQNT.visualize!(ax, net, row.probe; layout = pos, kwargs...)
    end
    return fig
end

end # module simQNTMakieExt
