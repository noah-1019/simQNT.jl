# simQNT

`simQNT` is a minimal stabilizer-formalism quantum network simulator built for unicast
quantum network tomography (QNT). It routes single qubits over arbitrary network
topologies through independent per-edge bit-flip or depolarizing channels, reports
computational-basis measurement statistics, and — since v0.2 — designs the protocols that
generate those statistics (closed-form and SDP-based optimal experiment design), estimates
the per-edge noise parameters from them (MLE), and visualizes all of it (GraphMakie). It is
deliberately *not* a general-purpose network simulator: there is no latency, no
decoherence, no multi-qubit memories, and no gates beyond the routing swap — see
"Scope / non-goals" below.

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
- **Probe `n ∈ ℤ₊ᴺ`**: the *sensing* traversal counts, one entry per channel. This is the
  object the OED math optimizes over.
- **Sensing hop**: a traversal in the computational basis — it accumulates channel noise
  and counts toward `probe(w)`.
- **Shielded hop** (bit-flip networks only): a traversal inside an `H … H` sandwich.
  `|+⟩` is a fixed point of the bit-flip channel, so the hop is information-free and does
  *not* count toward `probe(w)`; it counts toward `transit(w)` instead.
- **Walk**: an explicit node sequence `[v₀, …, v_L]` with both ends terminals, every
  consecutive pair an edge, and a per-hop shield flag. This is the runnable protocol.
- **Routing**: how `compile(net, n)` turns a probe into a `Walk`. `EulerTrail` is the v1
  behavior — every hop senses, feasibility is the Eulerian-trail condition. `HadamardShield`
  stitches sensing bounces together with shielded shortest-path transits, so every
  non-negative probe is feasible on a connected network. Default depends on the noise
  family: `BitFlip → HadamardShield`, `Depolarizing → EulerTrail` (the depolarizing channel
  has no fixed pure state, so the shield trick doesn't exist for it).
- **Design `ξ = (X, p)`**: a candidate probe matrix `X` (rows = probes) with weights `p` on
  the simplex — an *approximate*, continuous-relaxation experiment. `optimal_design` finds
  the A/D/E-optimal `ξ` (closed form under the shield, column generation + SDP under
  `EulerTrail`).
- **Experiment**: a `Design`, pruned to its support, rounded to an exact integer protocol
  at a shot budget `M`, together with its Kiefer–Wolfowitz optimality `Certificate` and
  both the relaxed and exact Cramér–Rao bounds. `design_experiment(net, M)` builds one;
  `simulate(net, ex)` runs it and `estimate(net, ex, result)` fits `θ̂` from the result.
- Every stochastic function takes an `rng::AbstractRNG` keyword (default
  `Random.default_rng()`).

## Quickstart

```julia
using simQNT, Random

edges, terminals = dumbbell(2, 2)
θ = [0.05, 0.1125, 0.175, 0.2375, 0.3]
net = Network(edges, terminals, θ)                         # BitFlip + HadamardShield by default

ex  = design_experiment(net, 10_000; criterion = :A)       # closed form: no SDP needed under the shield
res = simulate(net, ex; rng = Xoshiro(1))                  # (shots, zeros)
θ̂   = estimate(net, ex, res)
println("θ̂ = ", round.(θ̂, digits = 3), "   CRB tr = ", crb(net, ex))

euler = Network(edges, terminals, θ; routing = EulerTrail())   # what you get without the H trick
ex2   = design_experiment(euler, 10_000)                       # column generation + Clarabel
crb(euler, ex2) / crb(net, ex)                                 # ≈ 1.5

edges, terminals = random_graph(12, 3, 0.25; rng = Xoshiro(4))   # connected G(n,p), 3 random terminals
edges, terminals = random_graph(12, 3; ne = 16, rng = Xoshiro(4)) # connected G(n, ne): exactly 16 edges
rnd = Network(edges, terminals, 0.1; noise = Depolarizing())     # depolarizing ⇒ EulerTrail routing
design_experiment(rnd, 5_000)                                    # column generation on a random topology

using CairoMakie, GraphMakie
visualize(net, compile(net, [0, 0, 0, 0, 3]))               # dashed = shielded transit, solid = sensing bounces
visualize(rnd)                                               # :tree layout works on any connected graph
```

### Design runner (v1, lower-level)

Given a probe matrix `X` (rows = probes) and a weight vector `p` apportioning `M` total
shots across those probes — what you get from an external solver, or from `Design.p`/`.X`
directly instead of going through `design_experiment`:

```julia
edges, terminals = star(3)
net = Network(edges, terminals, [0.05, 0.10, 0.20])

X = [8 0 0; 0 8 0; 0 0 8]                       # rows = probes
p = fill(1/3, 3)
res = simulate(net, X, p, 300_000; rng = Xoshiro(2))  # (shots = [...], zeros = [...])
```

## End-to-end example

`design_experiment` chains `optimal_design → prune → certify → protocol_matrix →
efficiency` into one `Experiment`; `crb` reports its Cramér–Rao bound in θ-units. Repeating
`simulate → estimate` many times and comparing the empirical MSE to `crb` is the package's
own correctness check (see `test_oed_experiment.jl`'s "CRB validation" testset and
`experiments/shield_vs_euler.jl`):

```julia
using simQNT, Random, Statistics

edges, terminals = star(3)
θ = [0.05, 0.175, 0.3]
net = Network(edges, terminals, θ; routing = EulerTrail())

ex = design_experiment(net, 20_000)
ex                                    # Base.show prints the full/pruned design, protocol, certificate, CRBs

R = 60
θhats = reduce(vcat, [estimate(net, ex, simulate(net, ex; rng = Xoshiro(r)))' for r in 1:R])
mse = sum(var(θhats, dims = 1)) + sum((vec(mean(θhats, dims = 1)) .- θ) .^ 2)
mse / crb(net, ex)                    # → 1 as R grows
```

## Visualization

`visualize`/`visualize!` live in `ext/simQNTMakieExt.jl`, a package extension that only
activates once a Makie backend is loaded (`using CairoMakie` or `GLMakie`) alongside
`GraphMakie`; the core package never imports Makie. Four views, all sharing one `:tree`
layout (or any `NetworkLayout` algorithm, or a precomputed position vector) so panels are
visually comparable:

```julia
using CairoMakie, GraphMakie

edges, terminals = dumbbell(2, 2)
net = Network(edges, terminals, [0.05, 0.1125, 0.175, 0.2375, 0.3])

visualize(net)                              # network: nodes, edges, per-channel θ
visualize(net, [2, 0, 0, 0, 2])              # probe: which channels, how many times
visualize(net, compile(net, [2, 0, 0, 0, 2]))  # protocol: solid = sensing, dashed = shielded transit
visualize(net, design_experiment(net, 1000).pruned)  # design: one probe panel per support route
```

Save any of them with `save("out.png", visualize(net))`.

## Performance

Measured on macOS 26.6.2 (arm64), Julia 1.12.6, `benchmark/benchmarks.jl` (run with
`julia --project=benchmark benchmark/benchmarks.jl`):

| Benchmark | Guardrail | Measured (median) |
|---|---|---|
| `simulate`, `path(20)`, 19 hops, BitFlip, 10⁴ shots | ≤ 0.2 s | ≈ 20 ms |
| `simulate`, `star(19)`, one edge out-and-back, 10⁵ shots | ≤ 0.3 s | ≈ 136 ms |
| `simulate`, `path(20)`, 19 hops, Depolarizing, 10⁴ shots | ≤ 0.25 s | ≈ 20 ms |
| `compile`, `full_tree(3,3)`, 30-traversal probe | ≤ 100 µs | ≈ 87 µs |
| design runner, `star(19)`, `X = 2I₁₉`, 10⁵ shots | ≤ 0.5 s | ≈ 143 ms |
| `compile`, `full_tree(3,3)`, shield, 6-channel probe totalling 30 | ≤ 200 µs | ≈ 103 µs |
| `simulate`, `path(20)`, shield, middle edge ×3, 10⁴ shots | ≤ 0.4 s | ≈ 27 ms |
| `closed_form_design`, 50 random `q` | ≤ 50 µs | ≈ 14 µs |
| `column_generation`, `full_tree(2,2)`, `:A` | ≤ 3 s | ≈ 15 ms |
| `solve_design`, one SDP solve, `K=60, N=6` | ≤ 0.5 s | ≈ 25 ms |
| `estimate`, MLE, `full_tree(2,2)`, 10⁴ shots | ≤ 20 ms | ≈ 10 µs |

All targets are met with comfortable margin. The `compile` row moved from v1's ≈ 2.6 µs to
≈ 87 µs after Phase 6 added routing dispatch (the `net.routing` type parameter and
`_validate_probe_shape`) — still 1000×+ inside its guardrail. Column generation and SDP
solve times are dominated by JuMP/Clarabel model-build overhead, not the linear algebra, so
they vary more across machines than the pure-Julia rows above; re-run
`julia --project=benchmark benchmark/benchmarks.jl` on your own machine to check.

## Experiments

`experiments/` (own `Project.toml`; see `OUTLINE_v3.md` for the full design) turns the
package into the figures behind the OED theory in `oed_derivation.tex`. Every `run_*.jl`
solves designs and writes a resumable CSV under `experiments/results/`; every `plot_*.jl`
reads a CSV and writes a figure, and never solves anything. Regenerate every figure from
the committed CSVs (seconds, no solving) with:

```
julia --project=experiments experiments/plot_all.jl
```

Reproduce the CSVs themselves (hours; resumable if killed and restarted) with
`julia --project=experiments experiments/run_all.jl`, or smoke-test the whole pipeline in
under five minutes into `experiments/results/quick/` with
`julia --project=experiments experiments/run_all.jl --quick`.

**Exp 0 — does the relaxed CRB predict the empirical MSE?** A family of designs
(A-/D-optimal, uniform, the naive `:seed_uniform` out-and-back baseline, mixtures between
optimal and uniform, and random draws) on one fixed network (`dumbbell(3, 3)`), each
rounded to a 20,000-shot protocol and compared, over 60 simulated repetitions, against its
own relaxed Cramér–Rao bound. Pearson correlation of `log(empirical)` vs. `log(CRB)` is
0.92–0.99 across all four (noise, criterion) panels, and the empirical/CRB ratio at the
optimal design is 0.88–0.96 — the A-optimal design is the leftmost point in the MSE
column, the D-optimal design the leftmost in the generalized-variance column.

![Exp 0](experiments/results/exp0_mse_vs_criterion.png)

**Exp 1/2 — A-/D-optimality vs. network size.** `tr(F⁻¹)` and `det(F⁻¹)^(1/N)` of the
optimal design, per probe, vs. channel count `N`, for six topology families and both
noise models. Bit-flip (closed-form under the Hadamard shield) reaches `N = 64–65` on
every family; depolarizing (column generation under `EulerTrail`) stops between `N = 16`
(star) and `N = 24` (path) once a solve exceeds the time budget — the two-line contrast
*is* the result: routing away the parity constraint (the shield) is worth far more at
large `N` than at small `N`.

![Exp 1](experiments/results/exp1_a_optimality.png)
![Exp 2](experiments/results/exp2_d_optimality.png)

**Exp 3 — empirical MSE of the optimal designs vs. network size.** The same cells as
Exp 1/2, now comparing the *empirical* MSE (`mse_total` for A, `gen_var` for D, solid) to
the relaxed CRB (dashed, same color) instead of to each other. The two curves hug each
other closely at every plotted `N` on every family, i.e. the MLE estimator stays close to
its asymptotic, CRB-achieving regime out to 64–65 channels at `M = 20,000` shots.

![Exp 3 A](experiments/results/exp3_mse_A.png)
![Exp 3 D](experiments/results/exp3_mse_D.png)

**Exp 4 — probes required for fixed per-edge precision vs. network size.** For each
A-optimal cell, the shot budget `M` needed to reach mean per-edge MSE `≤ (0.01)²`, both
CRB-predicted (`value / (N ε²)`) and empirically extrapolated (`M_run · mse_mean / ε²`,
validated by `run_exp4_check`'s slope ≈ −1 check below). Fitted `log M` vs. `log N`
slopes (`experiments/results/exp4_slopes.csv`) are 0.91–1.39 for every
unconstrained-or-nearly-so line — bit-flip on all six families, depolarizing on
star/dumbbell/random_dense — matching the theory's `M_req ∝ N` prediction for
mean-per-edge precision, and rise sharply where routing is the bottleneck: depolarizing
`tree` is 1.32 and depolarizing `path` is 3.75 (the middle of a path is reachable only via
an `O(N)`-long detour under `EulerTrail`).

![Exp 4](experiments/results/exp4_probes_required.png)
![Exp 4 check](experiments/results/exp4_mse_vs_M_check.png)

## Changes in v0.4

Full derivations and validation: `../QNT_paper/update.tex`; every check is reproducible
with `julia --project=experiments --threads=auto experiments/validate_v04.jl`.

- **Solver.** `column_generation` solves each round with the multiplicative
  (Titterington/Fellman) iteration to a Kiefer–Wolfowitz gap of 1e-9 instead of a
  JuMP/Clarabel SDP (`solver = :sdp` keeps the old path for cross-checks), and adds up to
  `batch = 10` violating routes per round. Every depolarizing cell of the scaling grid
  (up to N = 64–65) now solves in ≤ ~30 s; v0.3 timed out at N = 16–32.
- **Pricing fixes.** `price_local` takes `criterion` (it used the A-sensitivity for
  D-designs), has the mixed-sign move `±(eᵢ − eⱼ)`, and column generation seeds it with
  `pass_through_routes(net)` (one shortest path per terminal pair).
- **Numerics.** `weights` uses `w = 4 / expm1(2⟨n, ℓ⟩)` (ℓ = −log q) and the likelihood
  uses `1 − p = −expm1(−u)/2`; exact as Q → 1. `box_routes` is linear-time.
- **Simulation backend.** `simulate(...; backend = PauliFrameBackend())` samples all shots
  of a walk at once with QuantumClifford's Pauli-frame simulator (noiseless reference run
  ⊻ frame flips): 30–370× faster than the default `RegisterBackend()` and ~36 B instead of
  ~2.6–15 KB per shot. Exact for this model (one qubit per node, no latency, so position
  never changes the state); the experiments use it. The sampler is written for circuits on
  any number of qubits, ready for multi-qubit probes.
- **Estimator.** `estimate` starts L-BFGS from a Fisher-weighted least-squares fit in ℓ
  space (`init = :unweighted` gives the v0.3 start); the maximiser is unchanged.
- **Experiments.** Unbiased total MSE `mean_r |θ̂_r − θ|²` (v0.3's `var + bias²`
  overstated the variance part by 1/R, +3.3% at R = 30) with a Satterthwaite 95%
  interval; Wishart-corrected generalized variance with exact intervals and
  `R = max(30, N + 30)` for D rows; random families nested in N (the v0.3 independent
  draws are kept as `random_*_iid`); Pauli-frame simulation; Slurm array scripts in
  `hpc/` (one single-threaded task per topology line).

## Scope / non-goals

`simQNT` deliberately excludes, in this version:

- Latency, decoherence, or any time-dependent simulation (`time=`, `uptotime!`, and
  QuantumSavory's Poisson-in-time background noise models are never used).
- Gates beyond the qubit-routing swap and the shield's Hadamard sandwich; states are
  always prepared in `|0⟩` and measured in `Z`.
- Multi-qubit node memories or entanglement (every node holds exactly one qubit).
- Adaptive designs — re-optimizing `optimal_design`/`design_experiment` from a running
  estimate `θ̂` — is planned (the `θ` keyword is the seam) but not implemented; see
  OUTLINE_v2.md §10.

## Layout

```
src/
├── simQNT.jl        module entry point, exports
├── noise.jl         NoiseModel, BitFlip, Depolarizing, shrink/unshrink/fisher_scale, Routing
├── network.jl        Network struct, constructor + validation, accessors
├── topologies.jl      star, path, dumbbell, full_tree, complete_tree, random_graph
├── walk.jl            Hop, Walk, probe(walk), transit(walk)
├── compile.jl         compile(net, probe) → Walk (Euler-trail or Hadamard-shield routing)
├── simulate.jl         simulate(net, walk|probe|X, M|counts) — the hot loop
├── runner.jl           apportion(p, M), simulate(net, X, p, M)
├── oed/
│   ├── model.jl         QFIM: bloch_length, weights, directions, info_matrix, qfim, qcrb
│   ├── candidates.jl     box_routes, out_and_back_seed, identifiability, price_local
│   ├── design.jl         Design, multiplicative_design, solve_design (JuMP+Clarabel), column_generation
│   ├── certificate.jl    Certificate, sensitivity, certify (Kiefer–Wolfowitz)
│   ├── support.jl        prune, reduce_support, efficient_apportionment, protocol_matrix
│   └── closedform.jl     closed_form_design (unconstrained/shield-achievable optimum)
├── estimate.jl          estimate (MLE in θ-coordinates), loglikelihood, loglikelihood_grad!
└── show.jl              Base.show for Walk, Design, Certificate, Experiment
ext/
└── simQNTMakieExt.jl    visualize/visualize! — network, probe, protocol, design views; :tree layout
test/                    unit + statistical tests (Test, fixed Xoshiro seeds), fixtures/ (Python reference CSVs)
benchmark/               BenchmarkTools suite (see Performance above)
experiments/             performance_table.jl, shield_vs_euler.jl, and the Exp 0-4 scaling
                         suite (common.jl, run_*.jl/plot_*.jl, run_all.jl/plot_all.jl) --
                         see "Experiments" above and OUTLINE_v3.md (own Project.toml)
```

## Relationship to `../SDP_solver`

`../SDP_solver/src/` is the Python OED solver this package ports (numpy + cvxpy). It is
kept as a **frozen reference oracle** and is never edited by this package, with one
exception: `../SDP_solver/experiments/export_fixtures.py`, which exports
`test/fixtures/constrained_reference.csv` from the Python solver for the cross-language
regression tests. `test/fixtures/star3_sweep_*.csv` are likewise copied verbatim from
`../SDP_solver/data/`. `closed_form_design`, `solve_design` and `certify` are checked
against the Python solver's output to solver tolerance in the test suite; see
`OUTLINE_v2.md` §5–6 for the exact reference values and tolerances.

`column_generation` is **no longer** checked for equality with the Python reference: since
v0.4 it finds strictly better designs on six of the eight reference instances (all four
D-designs and the `star3` and `full_tree2_2` A-designs), because the Python pricing oracle
scores D-designs with the A-sensitivity and cannot reach terminal-to-terminal
pass-through probes. Relative to the v0.4 optimum the fixture designs are 0.81–0.88
D-efficient and 0.845 (`star3`) / 0.993 (`full_tree2_2`) A-efficient. The test now
requires the v0.4 design to be no worse than the fixture and to be Kiefer–Wolfowitz
optimal over every feasible route in an exhaustively enumerated box
(`experiments/results/validation/V1_fixture_box.csv`).
