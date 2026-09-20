# simQNT

`simQNT` is a minimal stabilizer-formalism quantum network simulator built for unicast
quantum network tomography (QNT). It routes single qubits over arbitrary network
topologies through independent per-edge bit-flip or depolarizing channels, and reports
computational-basis measurement statistics. It is deliberately *not* a general-purpose
network simulator: there is no latency, no decoherence, no multi-qubit memories, and no
gates beyond the routing swap — see "Scope / non-goals" below.

## Conventions

- **Node labels** are arbitrary `Int`s you supply. They are mapped internally to
  `Graphs.jl` vertices `1:V` by sorting the unique labels; the public API always speaks
  in your labels.
- **Edges** are `Vector{Tuple{Int,Int}}`, undirected. The position of an edge in this
  vector is its **channel index**, and therefore the index of its `θ` and of its count in
  a probe. Self-loops and duplicate edges are errors.
- **Terminals** are the nodes where states may be initialized and measured; any other
  node only relays a qubit through. Terminals are given as a non-empty list of node
  labels, each of which must appear in some edge.
- **θ** is a `Vector{Float64}` of per-channel noise strength (or a scalar, broadcast to
  every channel). `BitFlip` domain is `[0, 1/2]`; `Depolarizing` domain is `[0, 3/4]`.
- **Probe**: a non-negative integer vector `n`, one entry per channel, giving how many
  times each channel should be traversed.
- **Walk**: an explicit node sequence `[v₀, …, v_L]` with both ends terminals and every
  consecutive pair an edge. `compile(net, n)` turns a probe into a `Walk` by finding an
  Eulerian trail over the edge multiplicities `n`.
- Every stochastic function takes an `rng::AbstractRNG` keyword (default
  `Random.default_rng()`).

## Quickstart

```julia
using simQNT, Random

edges, terminals = star(3)                      # center 0, terminals 1,2,3
net = Network(edges, terminals, [0.05, 0.10, 0.20]; noise = BitFlip())

n = [8, 0, 0]                                   # traverse channel 1 eight times
w = compile(net, n)                             # Walk: 1 → 0 → 1 → 0 → … → 1
zeros = simulate(net, n, 100_000; rng = Xoshiro(1))   # number of |0⟩ outcomes
```

### Design runner

Given a probe matrix `X` (rows = probes, from an external OED/SDP solver) and a weight
vector `p` apportioning `M` total shots across those probes:

```julia
X = [8 0 0; 0 8 0; 0 0 8]                       # rows = probes
p = fill(1/3, 3)
res = simulate(net, X, p, 300_000; rng = Xoshiro(2))  # (shots = [...], zeros = [...])
```

`res.shots` and `res.zeros` are the sufficient statistic — per-probe shot counts and
per-probe zero counts — that a future estimator will consume.

## Performance

Measured on macOS 26.6.2 (arm64), Julia 1.12.6, `benchmark/benchmarks.jl`:

| Benchmark | Guardrail | Measured (median) |
|---|---|---|
| `simulate`, `path(20)`, 19 hops, BitFlip, 10⁴ shots | ≤ 0.2 s | ≈ 20 ms |
| `simulate`, `star(19)`, one edge out-and-back, 10⁵ shots | ≤ 0.3 s | ≈ 150 ms |
| `simulate`, `path(20)`, 19 hops, Depolarizing, 10⁴ shots | ≤ 0.25 s | ≈ 21 ms |
| `compile`, `full_tree(3,3)`, 30-traversal probe | ≤ 100 µs | ≈ 2.6 µs |
| design runner, `star(19)`, `X = 2I₁₉`, 10⁵ shots | ≤ 0.5 s | ≈ 150 ms |

All targets are met with comfortable margin (the per-shot cost on the 19-hop case is
≈ 2 µs, well under the ≈ 20 µs/shot threshold at which the fast Pauli path would need
re-profiling). Run it yourself with:

```
julia --project=benchmark benchmark/benchmarks.jl
```

## Scope / non-goals

`simQNT` deliberately excludes, in this version:

- Latency, decoherence, or any time-dependent simulation (`time=`, `uptotime!`, and
  QuantumSavory's Poisson-in-time background noise models are never used).
- Gates beyond the qubit-routing swap; states are always prepared in `|0⟩` and measured
  in `Z`.
- Multi-qubit node memories or entanglement (every node holds exactly one qubit).
- Estimators, Fisher-information / QFIM utilities, and SDP/OED solvers — those live
  outside this package; `simulate(net, X, p, M)` returns exactly the sufficient
  statistic (`shots`, `zeros`) a future estimator would need.

## Layout

```
src/
├── simQNT.jl       module entry point, exports
├── noise.jl        NoiseModel, BitFlip, Depolarizing, apply_channel!
├── network.jl      Network struct, constructor + validation, accessors
├── topologies.jl   star, path, dumbbell, full_tree
├── walk.jl         Hop, Walk, probe(walk)
├── compile.jl      compile(net, probe) → Walk  (Eulerian-trail compilation)
├── simulate.jl     simulate(net, walk|probe, M) — the hot loop
└── design.jl        apportion(p, M), simulate(net, X, p, M)
test/               unit + statistical tests (Test, fixed Xoshiro seeds)
benchmark/          BenchmarkTools suite (see Performance above)
```
