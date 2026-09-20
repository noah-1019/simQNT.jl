using BenchmarkTools
using Random
using LinearAlgebra: I
using simQNT

const SUITE = BenchmarkGroup()

# --- simulate: path(20), 19 hops, BitFlip ---
let (e, t) = path(20)
    net = Network(e, t, 0.05; noise = BitFlip())
    n = ones(Int, 19)
    w = compile(net, n)
    SUITE["simulate", "path20", "19hops", "1e4"] =
        @benchmarkable simulate($net, $w, 10_000; rng = Xoshiro(1))
end

# --- simulate: star(19), one edge out-and-back ---
let (e, t) = star(19)
    net = Network(e, t, 0.05; noise = BitFlip())
    n = zeros(Int, length(e))
    n[1] = 2
    w = compile(net, n)
    SUITE["simulate", "star19", "outback", "1e5"] =
        @benchmarkable simulate($net, $w, 100_000; rng = Xoshiro(1))
end

# --- simulate: path(20), 19 hops, Depolarizing ---
let (e, t) = path(20)
    net = Network(e, t, 0.05; noise = Depolarizing())
    n = ones(Int, 19)
    w = compile(net, n)
    SUITE["simulate", "path20", "depol", "1e4"] =
        @benchmarkable simulate($net, $w, 10_000; rng = Xoshiro(1))
end

# --- compile: full_tree(3,3), a 30-traversal probe down one root-to-leaf spine ---
let (e, t) = full_tree(3, 3)
    net = Network(e, t, 0.05; noise = BitFlip())
    n = zeros(Int, length(e))
    child = first(v for (u, v) in e if u == 0)
    grandchild = first(v for (u, v) in e if u == child)
    leaf = first(v for (u, v) in e if u == grandchild)
    for (i, (u, v)) in enumerate(e)
        if (u, v) in ((0, child), (child, grandchild), (grandchild, leaf))
            n[i] = 10
        end
    end
    SUITE["compile", "tree", "3gen"] = @benchmarkable compile($net, $n)
end

# --- design runner: star(19), X = 2I, uniform weights ---
let (e, t) = star(19)
    net = Network(e, t, 0.05; noise = BitFlip())
    K = length(e)
    X = 2 .* Matrix{Int}(I, K, K)
    p = fill(1 / K, K)
    SUITE["design", "star19", "K19", "1e5"] =
        @benchmarkable simulate($net, $X, $p, 100_000; rng = Xoshiro(1))
end

if abspath(PROGRAM_FILE) == @__FILE__
    tune!(SUITE)
    results = run(SUITE; verbose = true)
    show(IOContext(stdout, :compact => false), MIME("text/plain"), results)
    println()
end
