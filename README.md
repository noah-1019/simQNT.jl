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

Numbers below are from the v0.4 run (the v0.5 experiments are summarized in "Changes in v0.5"); `../QNT_paper/preliminaryresults.tex` has the full
write-up and `../QNT_paper/update.tex` the changes since v0.3 and their validation.

**Exp 0 — does the relaxed CRB predict the empirical MSE?** A family of 43 designs
(A-/D-optimal, uniform, the naive `:seed_uniform` out-and-back baseline, mixtures between
optimal and uniform, random draws) on `dumbbell(3, 3)`, each rounded to 20,000 shots and
simulated 60 times. Pearson correlation of `log(empirical)` vs. `log(CRB)` is 0.91–0.99 in
the four (noise, criterion) panels; at the optimal design empirical/CRB is 1.01–1.09 with
every 95% interval containing 1; the A-optimal design is the leftmost point of the MSE
column and the D-optimal design the leftmost of the generalized-variance column.

![Exp 0](experiments/results/exp0_mse_vs_criterion.png)

**Exp 1/2 — A-/D-optimality vs. network size.** `tr(F⁻¹)` and `det(F⁻¹)^(1/N)` of the
optimal design, per probe, vs. channel count `N`, for six topology families and both noise
models. Every line reaches the end of its grid (`N = 64–65`; path 31); the slowest
depolarizing design solve takes 93 s. Bit-flip (shield, closed form) grows as `N²` (A) and
`N` (D); depolarizing is 1.26× bit flip on the star at every `N`, 1.9–2.6× on trees and random
graphs at `N = 64`, and grows exponentially on the path (×1.76 per edge).

![Exp 1](experiments/results/exp1_a_optimality.png)
![Exp 2](experiments/results/exp2_d_optimality.png)

**Exp 3 — empirical MSE of the optimal designs vs. network size.** Empirical MSE (A) and
Wishart-corrected generalized variance (D) against the CRB of the same protocol, with 95%
Monte-Carlo intervals (`exp3_ratio_*`). Bit flip attains the CRB out to `N = 64` (ratio
0.92–1.09). Depolarizing networks with weakly identifiable edges are not yet asymptotic at
20,000 shots (A ratio 1.51 random sparse, 1.33 tree at `N = 64`), and on the depolarizing
path the CRB exceeds the parameter range itself for `N ≥ 23`.

![Exp 3 A](experiments/results/exp3_mse_A.png)
![Exp 3 D](experiments/results/exp3_mse_D.png)

**Exp 4 — probes required for fixed per-edge precision vs. network size.** The shot budget
for mean per-edge MSE `≤ (0.01)²`, CRB-predicted and empirically extrapolated (validated by
the slope ≈ −1 check). Fitted `log M` vs. `log N` slopes (`exp4_slopes.csv`) are 1.00–1.07 for
all six bit-flip lines and 0.94–1.06 for depolarizing star, dumbbell and random graphs —
`M_req ∝ N`, as the theory predicts for mean-per-edge precision — 1.25 for the depolarizing
tree, and exponential growth for the depolarizing path.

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

## Changes in v0.5

The static half of the plan in `ai_use/artifacts/PLAN_v0.5.md` (Track A). Every number below is
written into `experiments/results/paper/numbers.tex` by `experiments/paper_numbers.jl`, and every
validation (expected value, measured value, tolerance) is in `experiments/results/validation_v05/`;
`julia --project=experiments --threads=4 experiments/validate_v05.jl` reproduces them.

- **Pruning.** `prune` and `reduce_support` now default to `tol = 1e-5` (was `1e-4`). The weights
  dropped at `1e-4` carried the routes that measure the best-informed channels on long depolarizing
  paths, and the M-shot bound was up to 39x the relaxed one (N = 31, draw 2). Rounding efficiency is
  now at least 0.9999 on all 2100 cells of the scaling grid; the design values are unchanged.
- **`column_generation` returns `(design, rounds, converged)`** (`d, rounds = ...` still works), and
  `simQNT.protocol_cost(net, X, counts)` gives the channel uses and walk length of a protocol.
  `scaling.csv` records `rounds`, `hit_cap`, `sensing_per_shot`, `hops_per_shot` and `max_hops`.
- **`design_value`, `design_efficiency`, `regret`** (`src/solvers/metrics.jl`) score any design at the
  true `theta` (never at the `theta` it was designed for). A design with zero information at the truth
  has efficiency 0, not an error.
- **New experiments** (`run_exp*.jl` / `plot_exp*.jl`; per-line CLI and `--merge` for parallel runs):
  - *Exp 6*: bit flip under Euler routing. Corollary 2 holds on all 447 solved cells; the penalty of
    losing the shield at the largest N is 1.1x (star) to 3.9x (tree) and about 1e10 on the 31-channel path.
  - *Exp 5*: gain over naive designs on three noise ranges. Under the shield the single-pass design
    costs 1.3x, 9.4x and 92x more as theta falls from 0.175 to 0.0175 to 0.00175: the `0.162/theta` law.
  - *Exp 7 / 7b*: robustness to the design point (Proposition 6 holds on all 1100 shielded rows) and a
    two-stage plug-in protocol that needs no prior. With the out-and-back first stage it is far from the
    oracle; probing each channel in isolation (`first_stage = :isolated`, shield only) brings it within
    1.02-1.3x of the oracle's MSE for first-stage fractions of 0.1 and 0.2.
  - *Exp 9 / 10*: the constants `Q* = 0.451`, `P0* = 0.7254` (20 simulated points, max |z| = 1.75) and
    MSE/CRB versus the shot budget (within 1-3% of 1 on the 64-channel cells; the 23-channel path is
    not yet asymptotic at `M = 5.12e6`).
  - *Exp 11 (analytic)*: unicast against multicast on stars, from the published outcome distributions
    (`experiments/multicast_star.jl`); unicast wins per qubit, loses per channel use, and crosses over
    per state at N about 9 for theta in [0.005, 0.03].
- **Theory checks** (`../QNT_paper/verification/`): `|0>` is the best single-qubit input for both noise
  models, but a Bell-pair ancilla beats it by `3(1+Q)/(1+3Q)` under depolarizing noise; the
  certificate has a finite radius that makes enumeration a complete proof; cost-aware optimal constants.
- **Not in v0.5** (Track B): the adaptive solvers of `src/solvers/` other than the metrics, Exp 8, and the
  circuit simulation of the multicast protocols.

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
├── solvers/
│   ├── solvers.jl       includes the files below
│   └── metrics.jl        design_value, design_efficiency, regret (at the true theta)
├── estimate.jl          estimate (MLE in θ-coordinates), loglikelihood, loglikelihood_grad!
└── show.jl              Base.show for Walk, Design, Certificate, Experiment
ext/
└── simQNTMakieExt.jl    visualize/visualize! — network, probe, protocol, design views; :tree layout
test/                    unit + statistical tests (Test, fixed Xoshiro seeds), fixtures/ (Python reference CSVs)
benchmark/               BenchmarkTools suite (see Performance above)
experiments/             performance_table.jl, shield_vs_euler.jl, the Exp 0-4 scaling suite and (v0.5) Exps
                         5-7b, 9-11, naive_designs.jl, two_stage.jl, multicast_star.jl, paper_numbers.jl
                         (common.jl, run_*.jl/plot_*.jl, run_all.jl/plot_all.jl) -- see "Experiments"
                         above, experiments/README.md and OUTLINE_v3.md (own Project.toml)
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
