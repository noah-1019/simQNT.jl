using CairoMakie, GraphMakie, Graphs, NetworkLayout

# dumbbell(2,2): edges (0,1),(0,2),(5,3),(5,4),(0,5); terminals 1,2,3,4
edges = [(0,1),(0,2),(5,3),(5,4),(0,5)]
terminals = [1,2,3,4]
labels = sort(unique([l for e in edges for l in e]))
l2v = Dict(l => i for (i, l) in enumerate(labels))
g = SimpleGraph(length(labels))
for (u, v) in edges; add_edge!(g, l2v[u], l2v[v]); end
θ = [0.05, 0.10, 0.20, 0.15, 0.30]

isterm = [l in terminals for l in labels]
node_color = [t ? :seagreen : :lightgray for t in isterm]

# --- 1. network plot: channel index + θ on edges, terminals green ---
# GraphMakie iterates edges in `edges(g)` order, which is NOT our channel order → map back.
edge_key = Dict((min(l2v[u],l2v[v]), max(l2v[u],l2v[v])) => i for (i,(u,v)) in enumerate(edges))
gedges = collect(Graphs.edges(g))
chan_of = [edge_key[(min(src(e),dst(e)), max(src(e),dst(e)))] for e in gedges]
elabels = ["$(i): θ=$(θ[i])" for i in chan_of]

pos = Spring(seed = 1)(g)                    # Vector{Point2f}, computed ONCE from the network
f = Figure(size = (900, 350))
ax1 = Axis(f[1,1], title = "network"); hidedecorations!(ax1); hidespines!(ax1)
graphplot!(ax1, g; layout = pos, node_color, node_size = 30,
           nlabels = string.(labels), nlabels_align = (:center, :center),
           elabels, elabels_fontsize = 10, edge_color = :steelblue, edge_width = 2)

# --- 2. probe plot: edge width/colour by n_i, label = n_i ---
n = [2, 0, 0, 0, 2]
n_of_edge = n[chan_of]
ax2 = Axis(f[1,2], title = "probe n = $n"); hidedecorations!(ax2); hidespines!(ax2)
graphplot!(ax2, g; layout = pos, node_color, node_size = 30,
           nlabels = string.(labels), nlabels_align = (:center, :center),
           elabels = [k > 0 ? "n=$k" : "" for k in n_of_edge],
           edge_color = [k > 0 ? Makie.to_color(:firebrick) : Makie.to_color((:gray, 0.3)) for k in n_of_edge],
           edge_width = [1 + 2k for k in n_of_edge])

# --- 3. protocol plot: directed multigraph of hops, curved arrows, step numbers, dashed = shielded ---
walk = [1, 0, 5, 0, 1]                       # nodes; hops: 1→0 (sense), 0→5 (shield), 5→0 (shield), 0→1 (sense)
shield = [false, true, true, false]
dg = SimpleDiGraph(length(labels))
for k in 1:length(walk)-1; add_edge!(dg, l2v[walk[k]], l2v[walk[k+1]]); end
# multiple hops on the same directed pair collapse in a SimpleDiGraph; label each directed edge with its step list
steps = Dict{Tuple{Int,Int},Vector{Int}}()
sh = Dict{Tuple{Int,Int},Bool}()
for k in 1:length(walk)-1
    key = (l2v[walk[k]], l2v[walk[k+1]])
    push!(get!(steps, key, Int[]), k); sh[key] = shield[k]
end
dedges = collect(Graphs.edges(dg))
ax3 = Axis(f[1,3], title = "protocol (dashed = H-shielded)"); hidedecorations!(ax3); hidespines!(ax3)
graphplot!(ax3, g; layout = pos, node_color, node_size = 30, edge_color = Makie.to_color((:gray, 0.3)),
           nlabels = string.(labels), nlabels_align = (:center, :center))
graphplot!(ax3, dg; layout = pos, node_color, node_size = 30,
           nlabels = string.(labels), nlabels_align = (:center, :center),
           elabels = [join(steps[(src(e),dst(e))], ",") for e in dedges],
           edge_color = [sh[(src(e),dst(e))] ? :gray : :firebrick for e in dedges],
           linestyle = [sh[(src(e),dst(e))] ? :dash : :solid for e in dedges],
           arrow_show = true, arrow_shift = :end, curve_distance = 0.15, curve_distance_usage = true)
save("plotproto.png", f)
println("saved plotproto.png")
