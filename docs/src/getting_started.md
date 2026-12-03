# Getting started

## Installation

simQNT needs Julia 1.12 or later. It is not in the General registry, so install it from GitHub:

```julia
using Pkg
Pkg.add(url = "https://github.com/noah-1019/simQNT.jl")
```

To work on a local clone instead, run `julia --project` from the repository root, then
`using Pkg; Pkg.instantiate()`. The repository includes a `Manifest.toml` that pins the exact
versions the results were produced with.

## A first simulation

```julia
using simQNT, Random

# A dumbbell: two hubs with two terminal leaves each, joined by a bridge (5 channels).
edges, terminals = dumbbell(2, 2)
θ   = [0.05, 0.1125, 0.175, 0.2375, 0.3]
net = Network(edges, terminals, θ)          # bit flip, Hadamard-shield routing by default

# One probe: cross channel 5 (the bridge) three times.
w = compile(net, [0, 0, 0, 0, 3])           # the walk that realizes it
k = simulate(net, w, 10_000; rng = Xoshiro(1), backend = PauliFrameBackend())   # number of 0 outcomes
k / 10_000                                  # ≈ (1 + (1 - 2θ₅)^3) / 2

# A whole experiment: the A-optimal design for 10,000 shots, simulated and fitted.
ex  = design_experiment(net, 10_000; criterion = :A)
res = simulate(net, ex; rng = Xoshiro(1), backend = PauliFrameBackend())
θ̂   = estimate(net, ex, res)
crb(net, ex)                                # Cramér–Rao bound on Σᵢ MSE(θ̂ᵢ)
```

Without the Hadamard shield every hop senses, so routing constrains which probes are possible
and the design is found by column generation:

```julia
euler = Network(edges, terminals, θ; routing = EulerTrail())
ex2   = design_experiment(euler, 10_000)
crb(euler, ex2) / crb(net, ex)              # ≈ 1.5: the price of losing the shield here

# Depolarizing noise always uses Euler-trail routing.
edges, terminals = random_graph(12, 3; ne = 16, rng = Xoshiro(4))
rnd = Network(edges, terminals, 0.1; noise = Depolarizing())
design_experiment(rnd, 5_000)
```

## Running your own probes

To run a probe matrix you built yourself (rows = probes), or one from another solver, give the
weights and the total number of shots:

```julia
edges, terminals = star(3)
net = Network(edges, terminals, [0.05, 0.10, 0.20])

X = [8 0 0; 0 8 0; 0 0 8]
p = fill(1/3, 3)
res = simulate(net, X, p, 300_000; rng = Xoshiro(2))   # (shots = [...], zeros = [...])
estimate(net, X, res.shots, res.zeros)
```

## Checking the estimator against the bound

Repeating `simulate` and `estimate` and comparing the mean-squared error with [`crb`](@ref) is the
package's own correctness check:

```julia
using Statistics

edges, terminals = star(3)
θ   = [0.05, 0.175, 0.3]
net = Network(edges, terminals, θ; routing = EulerTrail())
ex  = design_experiment(net, 20_000)
ex                                    # prints the design, the protocol, the certificate and the bounds

θ̂s  = [estimate(net, ex, simulate(net, ex; rng = Xoshiro(r), backend = PauliFrameBackend())) for r in 1:60]
mse = mean(sum(abs2, t .- θ) for t in θ̂s)
mse / crb(net, ex)                    # close to 1, and closer as the number of repetitions grows
```

## Visualization

The plotting methods are a package extension that loads with a Makie backend and GraphMakie. All
views share one layout (`:tree` by default), so panels are comparable:

```julia
using CairoMakie, GraphMakie

edges, terminals = dumbbell(2, 2)
net = Network(edges, terminals, [0.05, 0.1125, 0.175, 0.2375, 0.3])

visualize(net)                                        # nodes, channels and their θ
visualize(net, [2, 0, 0, 0, 2])                       # a probe: which channels, how often
visualize(net, compile(net, [2, 0, 0, 0, 2]))         # its walk: solid = sensing, dashed = shielded
visualize(net, design_experiment(net, 1000).pruned)   # a design: one panel per support probe
save("network.png", visualize(net))
```

## Conventions

- **Node labels** are arbitrary `Int`s. Internally they are mapped to `Graphs.jl` vertices `1:V`
  by sorting; the public API always uses your labels.
- **Edges** are a `Vector{Tuple{Int,Int}}`, undirected. The position of an edge in this vector is
  its **channel index**: the index of its `θ` and of its count in a probe.
- **Terminals** are the nodes where a qubit may be prepared and measured. Other nodes only relay it.
- **`θ`** is the per-channel noise strength (a vector, or a scalar for every channel):
  `BitFlip` in `[0, 1/2]`, `Depolarizing` in `[0, 3/4]`.
- **Probe** `n ∈ ℤ₊ᴺ`: how many times the qubit crosses each channel *in the computational
  basis* (a *sensing* crossing). This is the object the experiment design optimizes over.
- **Shielded hop** (bit flip only): a crossing inside an `H … H` sandwich. `|+⟩` is a fixed point of
  the bit-flip channel, so the hop carries no noise and is not part of the probe.
- **Walk**: the explicit node sequence that realizes a probe, from a terminal to a terminal.
- **Routing**: how [`compile`](@ref) turns a probe into a walk: [`EulerTrail`](@ref) (every hop
  senses) or [`HadamardShield`](@ref) (sensing bounces joined by shielded transits; every probe is
  feasible). The default is `HadamardShield` for bit flip and `EulerTrail` for depolarizing.
- **Design** `ξ = (X, p)`: weights `p` over candidate probes (the rows of `X`), a continuous
  relaxation. An **Experiment** rounds it to integer shot counts for a budget `M`.
- Every random function takes an `rng::AbstractRNG` keyword.
- **Units.** The design functions work in "`q` units", which equal `θ` units for bit flip. Use
  [`crb`](@ref) for bounds in `θ` units, or divide by [`fisher_scale`](@ref)`(noise)`.

## Speed

[`simulate`](@ref) has two backends that sample the same distribution:
[`RegisterBackend`](@ref) (the default, a QuantumSavory register network, one shot at a time) and
[`PauliFrameBackend`](@ref) (all shots of a walk at once, about 30–370 times faster). Use the latter
for anything large; all experiments do.

Indicative timings on a laptop (`julia --project=benchmark benchmark/benchmarks.jl` measures them on
yours):

| Operation | Time |
|---|---|
| `simulate`, `path(20)`, 19 hops, depolarizing, 10⁴ shots, register backend | ≈ 20 ms |
| `compile`, `full_tree(3, 3)`, 30-crossing probe | ≈ 90 µs |
| `closed_form_design`, 50 channels | ≈ 14 µs |
| `column_generation`, `full_tree(2, 2)`, A-optimal | ≈ 15 ms |
| `estimate`, `full_tree(2, 2)`, 10⁴ shots | ≈ 10 µs |

## Scope

simQNT deliberately leaves out:

- latency, decoherence and any time-dependent simulation;
- gates other than the routing swap and the shield's Hadamard sandwich: states are always
  prepared in `|0⟩` and measured in `Z`;
- multi-qubit node memories and entanglement: every node holds one qubit;
- adaptive designs, which re-optimize from a running estimate `θ̂`. The `θ` keyword of
  [`optimal_design`](@ref) is the place to add them.
