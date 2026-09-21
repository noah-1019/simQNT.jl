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

# --- compile: full_tree(3,3) under the Hadamard shield, 6 non-zero entries totalling 30 ---
let (e, t) = full_tree(3, 3)
    net = Network(e, t, 0.05; noise = BitFlip(), routing = HadamardShield())
    n = zeros(Int, length(e))
    n[1:6] .= 5
    SUITE["compile", "shield", "tree33"] = @benchmarkable compile($net, $n)
end

# --- simulate: path(20) under the shield, 3 traversals on the middle edge, 1e4 shots ---
let (e, t) = path(20)
    net = Network(e, t, 0.05; noise = BitFlip())     # default routing: HadamardShield
    n = zeros(Int, length(e))
    n[10] = 3
    w = compile(net, n)
    SUITE["simulate", "shield", "path20", "1e4"] =
        @benchmarkable simulate($net, $w, 10_000; rng = Xoshiro(1))
end

# --- oed: closed_form_design on 50 random q ---
let
    q = 0.4 .+ 0.5 .* rand(Xoshiro(1), 50)
    SUITE["oed", "closed_form", "N50"] = @benchmarkable closed_form_design($q)
end

# --- oed: column_generation on the §5.2 full_tree(2,2) instance ---
let (e, t) = full_tree(2, 2)
    θ = [0.05, 0.1, 0.15, 0.2, 0.25, 0.3]
    net = Network(e, t, θ; routing = EulerTrail())
    q = shrink.(Ref(net.noise), θ)
    seed = out_and_back_seed(net)
    column_generation(net, q, seed, :A)   # warm-up: force compilation before timing
    SUITE["oed", "column_generation", "tree22"] =
        @benchmarkable column_generation($net, $q, $seed, :A)
end

# --- oed: one SDP solve, K = 60 random feasible rows, N = 6 ---
let
    rng = Xoshiro(2)
    X = vcat(2 .* Matrix{Int}(I, 6, 6), rand(rng, 0:5, 54, 6))
    q = fill(0.6, 6)
    SUITE["oed", "solve_design", "K60N6"] = @benchmarkable solve_design($X, $q, :A)
end

# --- estimate: MLE on the §5.2 full_tree(2,2) experiment, M = 1e4 ---
let (e, t) = full_tree(2, 2)
    θ = [0.05, 0.1, 0.15, 0.2, 0.25, 0.3]
    net = Network(e, t, θ; routing = EulerTrail())
    ex = design_experiment(net, 10_000)
    res = simulate(net, ex; rng = Xoshiro(1))
    SUITE["estimate", "mle", "N6"] =
        @benchmarkable estimate($net, $(ex.X), $(res.shots), $(res.zeros))
end

if abspath(PROGRAM_FILE) == @__FILE__
    tune!(SUITE)
    results = run(SUITE; verbose = true)
    show(IOContext(stdout, :compact => false), MIME("text/plain"), results)
    println()
end
