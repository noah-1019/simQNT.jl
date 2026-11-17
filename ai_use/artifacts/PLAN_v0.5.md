# simQNT.jl v0.5: implementation plan for the paper's remaining experiments

You are the agent implementing this plan. It turns the v0.4 package into the results the paper
still needs: a fix to pruning, new experiments, a set of adaptive solvers in `src/solvers/`, and a
multicast benchmark on star networks.

> **Amended 2026-11-10 (second pass, proposed to the owner).** The phases are now grouped into two
> tracks. **Track A** (Phases 0-5, T, 9a and the wrap-up A8) is everything the static paper needs, and
> it runs first. **Track B** (Phases 6-8, 9b, 10) is the adaptive solver comparison. It follows Track A,
> and it becomes its own paper if the owner splits the work. Phase numbers are unchanged, so
> `experiments/README.md` still matches. New and changed items are marked **A1** to **A8** and are
> specified in §8, which overrides the README where the two differ.

Three documents work together. Read all three before writing code:

1. **This plan** sets the order of work, the test-first process, the interfaces, and the reference
   values your code must reproduce.
2. **`experiments/README.md`** specifies each experiment: grids, CSV columns, figures, pitfalls and
   pass/fail checks. When this plan says "Exp 6", the details are there.
3. **`CLAUDE.md`** and `OUTLINE_v2.md` define the model and the package. The paper is
   `../../QNT_paper/main.tex`. Read its Sections V to VIII, especially `version2/adaptive.tex`.

If two documents disagree, this plan decides process and interfaces, the README decides experiment
details, and `CLAUDE.md` decides the physics. Stop and ask the owner about anything that is still unclear.

---

## 0. Decisions already made (do not re-open)

| Topic | Decision |
|---|---|
| Solver location | Adaptive solvers live in **`src/solvers/`**, as part of the package, and are exported (owner, 2026-11-10). |
| Multicast scope | **Star networks only**, for now (owner, 2026-11-10). Mergecast and general graphs only if the owner asks later. |
| Multicast code | Protocol models for the benchmark live in `experiments/multicast_star.jl`, not in `src/`. They are a benchmark, not package API. |
| Commits | Commit at the end of each phase, once all tests pass, **on `main`**, following the repo's "Phase N: ..." convention (the owner allowed commits to `main` on 2026-11-10). **Never push.** Never rewrite history. |
| Old results | Before anything reruns, copy every `experiments/results/*.csv` to `experiments/results/v0.4/`, as `v0.3/` was kept. Never edit a result file by hand. |
| Paper | Do not edit `../../QNT_paper/`. Report numbers and which `\todo` they resolve. You may add verification scripts to `../../QNT_paper/verification/` when the owner asks. |
| Criterion | A-optimality first everywhere. D only where the README asks. |
| Simulation | `PauliFrameBackend()` for every experiment. The register backend is only for cross-checks. |
| Draws | Use the v0.4 draws (`draw(family, N, r)` in `common.jl`), so results can be compared with v0.4 cell by cell. |
| Version | `Project.toml` to `0.5.0` at the end of Track A, the release the static paper cites, and to `0.6.0` at the end of Track B (proposed 2026-11-10; before that: `0.5.0` in the last phase). |
| Order of work | Track A before Track B (proposed 2026-11-10, see §5). Nothing in Track A may depend on `src/solvers/` except `metrics.jl`. |
| Paper numbers | Every number and table body that goes into the paper is written from the CSVs by `experiments/paper_numbers.jl` (A7). No number is typed by hand. |
| Python | `../SDP_solver/` stays frozen. |

---

## 1. How to work: tests first, then real values

The owner wants every piece of code **tested before it is run for results** and **validated on real
values**. Real values means the actual networks and parameters of the v0.4 run, the numbers in
`experiments/results/*.csv`, and the reference values in §3. A toy example built only to make a test
pass does not count. Follow this loop for every function you add or change:

1. **Write the test first.** Put it in the right `test/test_*.jl` file and register new files in
   `test/runtests.jl`. Take the expected value from a source that does not depend on the code you are
   about to write: a formula derived by hand, an existing package function, §3 of this plan, an existing
   CSV, or a published table. Never compute the expected value with the new function itself.
2. **Run it and watch it fail** for the expected reason, such as an undefined function or a wrong value.
   A test that passes before the code exists is testing nothing.
3. **Implement** the smallest version that can pass.
4. **Run the one test file** until it passes, then run the full suite:
   ```
   # one file, about 20 s
   julia --project=. -e 'using Test, Random, simQNT, Graphs, QuantumSavory; import QuantumClifford; const QC = QuantumClifford; include("test/oracle.jl"); @testset "x" begin include("test/test_solvers.jl") end'
   # full suite, about 2.5 min, 3452 tests at v0.4
   julia --project=. -e 'using Pkg; Pkg.test()'
   ```
5. **Validate on real values.** Run the new code on real cells, using `draw` on the v0.4 grid, and
   compare with an independent number: §3, a CSV row, a closed form, or a theorem's bound. Save each
   comparison as a CSV in `experiments/results/validation_v05/`, with the expected value, the measured
   value and the tolerance, so the owner can check it.
6. **Smoke test, time, then run.** Run the experiment's `--quick` mode first, time one full cell, estimate
   the total, and only then launch the full run.

### Rules for tests

- **Never loosen a tolerance to make a test pass.** If a real-value check fails, look for the bug. If
  there is none, stop and report it, since a failed check is a finding.
- **Derive statistical tolerances from standard errors.** The repo convention is `|z| < 4.5` with fixed
  `Xoshiro` seeds (`zscore` in `test/oracle.jl`). State the standard error behind any tolerance.
- **Deterministic tolerances** come from what the computation can achieve, such as `1e-9` for the
  multiplicative solver's KW gap and `1e-12` for exact arithmetic.
- **Property tests** should cover at least a few hundred random cases, using fixed seeds, when the claim
  is a general inequality (Corollary 2, Proposition 6, Lemma 5).
- **Keep each new test file under about a minute.** Put slow end-to-end checks in
  `experiments/validate_v05.jl`, like `validate_v04.jl`, rather than in `Pkg.test()`.
- **Test the pitfalls.** Each pitfall in the README that touches your code gets a test that would have
  caught it, for example that the efficiency of a design computed at a wrong `θ` is evaluated at the true `θ`.

---

## 2. Layout of the additions

```
src/
├── simQNT.jl                 include("solvers/solvers.jl"); add the exports in §4
└── solvers/
    ├── solvers.jl            includes the files below, in this order
    ├── pool.jl               ProbePool: pooled (probe => shots, zeros)
    ├── metrics.jl            design_value, design_efficiency, regret at the true θ (written in Phase 5, A3)
    ├── chase.jl              chase!: the OPAL allocation step, a pure function
    ├── loop.jl               AdaptiveTrace, run_adaptive (Algorithm 3 of the paper)
    ├── static.jl             Oracle, Nominal, Uninformed
    ├── replan.jl             TwoStage, Batched, PosteriorSampling
    ├── opal.jl               OPALFixed, OPALRoutes
    ├── wynn.jl               AdaptiveWynn
    └── multiplicative.jl     OnlineMultiplicative
test/
├── test_oed_support.jl       C1 additions
├── test_solvers_pool.jl      Phase 6
├── test_solvers_metrics.jl   Phase 6
├── test_solvers_chase.jl     Phase 6
├── test_solvers.jl           Phases 6-7: loop, baselines, each solver
└── test_multicast_star.jl    Phase 9 (includes ../experiments/multicast_star.jl)
experiments/
├── run_exp5.jl ... run_exp11.jl, plot_exp5.jl ... plot_exp11.jl   (run_exp7.jl also runs Exp 7b, A4)
├── paper_numbers.jl          writes results/paper/ from the CSVs, solves nothing (A7)
├── multicast_star.jl         IE, BF, RI, RI+M outcome tables, Fisher information, circuits
├── validate_v05.jl           slow end-to-end validations, writes results/validation_v05/
└── results/
    ├── v0.4/                 copies of the v0.4 CSVs
    ├── validation_v05/
    └── paper/                numbers.tex and one .tex file per table body (A7)
../../QNT_paper/verification/
├── input_state_optimality.py   Phase T (a)
├── certificate_radius.jl       Phase T (b)
└── cost_aware_constants.py     Phase T (c)
```

---

## 3. Reference values

These were computed with the v0.4 package on 2026-11-10, and the ones marked † were cross-checked in
Python to 10 digits. The scripts that produce them are in `../../QNT_paper/verification/`, with saved
outputs in `outputs/`. Use them as test targets. If you cannot reproduce one, that is a bug or a
changed default, so find out which before continuing.

**Fixed parameters for R1-R5:** `θ = collect(range(0.05, 0.3, length = 8))`, a star with 8 channels.

| ID | Quantity | Value | Tolerance | Source script |
|---|---|---|---|---|
| R0 | `U_STAR`, `Q* = e^{-u*/2}`, `P0*`, `H(u*) = u*²/(e^{u*}-1)` | 1.5936242600400400, 0.4507637, 0.7253818, 0.6476102379 | 1e-7 | `check_theory_claims.jl` |
| R1a † | Bit flip closed-form A value (θ units), `n*` | 6.7156036916, `[8,4,3,2,2,1,1,1]` | 1e-9 relative | `plan_reference_values.jl` |
| R1b | Bit flip D value, `det(M⁻¹)^{1/N}/c` | 0.7087570861 | 1e-9 relative | same |
| R1c | Depolarizing closed-form A value, `n*` | 8.6409507490, `[12,7,5,3,3,2,2,2]` | 1e-9 relative | same |
| R2 | Depolarizing star(8), Euler routing: column generation A value; ratio to R1c | 8.6986586901; 1.006678 (parity: single-channel probes must be even) | 1e-8 relative | same |
| R3a † | Multicast per state, IE with GHZ: `tr F⁻¹ = Σ θ(1-θ)` | 1.1014285714 | 1e-12 | same, and `multicast_preview.py` |
| R3b † | RI with Wang et al.'s A-optimal root allocation (their Algorithm 4) | 1.2072284917, allocation `[0.449282, 0.292625, 0.174663, 0.080384, 0.003046, 0, 0, 0]` | 1e-9 | same |
| R3c | RI with uniform roots | 1.2587755102 | 1e-12 | same |
| R4 | Proposition 6: closed form designed at `θ̂ = 1.25θ`, bit flip | A ratio 1.028665, ρ = 0.912520, κ = 1.515358, bound 1.143884, D-efficiency 0.970096 | 1e-6 | same |
| R5 | Lemma 5: diagonal M, best probe in box `{0..8}³` for `θ[1:3]` with weights ∝ `p .* [0.5, 0.3, 0.2]` | `[0, 0, 3]`, ψ = 0.7182423257, single-channel | exact / 1e-9 | same |
| R6 | Integer single-channel optimum, bit flip: θ → (n*, P0) | 0.45 → (1, 0.55); 0.4 → (1, 0.6); 0.3 → (1, 0.7); 0.2 → (2, 0.68); 0.1 → (4, 0.7048); 0.05 → (8, 0.715234); 0.01 → (39, 0.727398); 0.001 → (398, 0.725385) | exact n, 1e-6 | same |
| R7 | MLE on fixed data: star(3), Euler, θ = [0.05, 0.175, 0.3], X = [2 0 0; 0 2 0; 1 0 1; 0 0 4], T = [3000, 3000, 2000, 2000], z = [2700, 2200, 1300, 1100] | θ̂ = [0.053006, 0.158435, 0.323875] | 1e-5 | same |
| R8 | Likelihood gradient on R7's data at the true θ (code matches central finite differences) | [424.339, -419.358, 171.926] | 1e-3 | `check_theory_claims.jl` |
| R9 | Depolarizing star, all 60 cells (N ∈ grid, r = 1..10): column generation vs closed form restricted to even counts | max relative difference 7.2e-10 (A), 5.0e-10 (D) | 1e-8 | `routing_decomposition.jl` |
| R10 | Noise × routing split of the depolarizing/bit-flip A gap at the largest N (mean over draws) | star 1.252 × 1.008; dumbbell 1.261 × 1.016; random sparse 1.254 × 1.957; random dense 1.256 × 1.482; tree 1.258 × 2.075 | 1e-3 | same |
| R11 | Corollary 2 on all 600 depolarizing A cells: value ≥ closed form with depolarizing q | 0 violations | exact | same |
| R12 | Depolarizing path N = 31, A, rounding efficiency `value/(M·crb_a)` per draw r = 1..10 before C1 | r2 0.025, r5 0.084, r10 0.758, r3 0.983, others ≥ 0.997 | 1e-3 | `prune_threshold.jl` |
| R13 | Same cells, bound of the M-shot protocol over the unpruned bound, `tol = 1e-4` vs `1e-5` | r2 39.27 → 1.000; r5 11.98 → 1.000; r10 1.319 → 1.000 | 1e-3 | same |
| R14 | Column generation rounds on the 42 hardest depolarizing cells; values vs `scaling.csv` | max 11 rounds (cap 80); relative difference 0 | exact | `rounds_spotcheck.jl` |
| R15 | Every v0.4 cell re-solved from `draw` reproduces `scaling.csv` `value` | relative difference 0 (Julia 1.12.6) | 1e-12 | same |
| R16 | Bit flip, A-optimal: measured budget at the largest N per family, `M_req/N` | star 1088, dumbbell 1110, random sparse 1133, random dense 1064, tree 1078, path 1065; the formula predicts 1074 | 1e-3 relative | `verify_followups.py` |
| R17 | Exact identities: `d/dα Φ_A = tr M⁻¹ − ψ_A`, `d/dα Φ_D = N − ψ_D` (paper Section V), on the example in the script | 0.069551, 0.981666 | 1e-6 | `check_theory_claims.jl` |

---

## 4. Interfaces for `src/solvers/`

These signatures are a proposal. Keep the behavior; if you change a name or argument, update this
section and the README in the same commit.

```julia
# pool.jl: all data an adaptive run has collected, pooled by probe.
mutable struct ProbePool
    N::Int
    index::Dict{Vector{Int},Int}
    probes::Vector{Vector{Int}}
    shots::Vector{Int}
    zeros::Vector{Int}
end
ProbePool(N::Integer)
add!(pool::ProbePool, n::AbstractVector{<:Integer}, shots::Integer, zeros::Integer)   # merges repeats
probe_matrix(pool) -> (X::Matrix{Int}, shots::Vector{Int}, zeros::Vector{Int})
allocation(pool) -> Vector{Float64}                       # shots ./ sum(shots), same order as probe_matrix

# metrics.jl: always evaluated at the TRUE θ that the caller passes.
design_value(X, w, q; criterion = :A)                     # Φ of weights w over rows X, in q units
design_efficiency(net, X, w; criterion = :A, reference = nothing)   # Φ*/Φ at net.θ, in (0, 1]
regret(net, X, w; criterion = :A, reference = nothing)    # (Φ - Φ*)/fisher_scale, θ units
# `reference` caches Φ* so it is not re-solved at every checkpoint.

# chase.jl: OPAL's Algorithm 2, line 7, repeated B times with the target held fixed.
# S[k] counts the shots already given to entry k. Each shot goes to argmax_k (target[k] - S[k]/t),
# t = sum(S) + 1, with ties broken by the larger target and then the lower index (so an entry with
# zero target is never chosen). Returns the B increments.
chase!(S::Vector{Int}, target::AbstractVector{<:Real}, B::Integer) -> Vector{Int}

# loop.jl: the paper's Algorithm 3.
abstract type AdaptiveSolver end
struct AdaptiveTrace
    t::Vector{Int}                       # checkpoints
    θhat::Vector{Vector{Float64}}
    efficiency::Vector{Float64}          # Φ*/Φ(ξ_t) at the true θ
    regret::Vector{Float64}
    n_probes::Vector{Int}
    n_updates::Vector{Int}
    cpu_seconds::Vector{Float64}
    clip_events::Int                     # how often θ̂ had to be clipped
    pool::ProbePool
end
run_adaptive(net::Network, solver::AdaptiveSolver; T::Integer, M0::Integer, B::Integer,
             checkpoints::AbstractVector{<:Integer}, criterion::Symbol = :A,
             rng::AbstractRNG, backend = PauliFrameBackend(), θclip::Real = 1e-3,
             θ_oracle::Union{Nothing,AbstractVector} = nothing) -> AdaptiveTrace
# θ_oracle forces θ̂ = θ_oracle at every update. It is only for validation (Phase 7, V-S1).

# Each solver implements:
next_batch(solver, pool::ProbePool, net::Network, θ̂::AbstractVector, B::Integer; t::Integer,
           rng::AbstractRNG, criterion::Symbol) -> Vector{Pair{Vector{Int},Int}}   # probe => shots

# Solvers (static.jl, replan.jl, opal.jl, wynn.jl, multiplicative.jl)
struct Oracle <: AdaptiveSolver end                      # design at the true θ, set by run_adaptive
struct Nominal <: AdaptiveSolver; θ_nominal::Vector{Float64}; end
struct Uninformed <: AdaptiveSolver end                  # uniform on out_and_back_seed
struct TwoStage <: AdaptiveSolver; first_fraction::Float64; end
struct Batched <: AdaptiveSolver; stages::Int; end       # geometric stage sizes
struct OPALFixed <: AdaptiveSolver; end                  # probes frozen after the first update
struct OPALRoutes <: AdaptiveSolver; end                 # full design recomputed each update
struct AdaptiveWynn <: AdaptiveSolver; end
struct OnlineMultiplicative <: AdaptiveSolver; price_every::Int; end
struct PosteriorSampling <: AdaptiveSolver; stages::Int; end
```

**Target designs.** Use `optimal_design(net; θ = θ̂c, criterion)` for a fresh design. Under Euler
routing, warm-start column generation with `column_generation(net, q̂, seed, criterion)`, where `seed`
contains the current probes plus `out_and_back_seed(net)` so it spans R^N.

**Under the shield**, by Lemma 5, every solver's probe is a single-channel probe `n_i*(θ̂) e_i`, so
each step should cost O(N). Test that no solver ever sends a multi-channel probe on a shielded network.

**Exports** to add to `src/simQNT.jl`: `ProbePool`, `add!`, `probe_matrix`, `allocation`,
`design_value`, `design_efficiency`, `regret`, `chase!`, `run_adaptive`, `AdaptiveTrace`,
`AdaptiveSolver`, `next_batch`, and the ten solver types.

---

## 5. Phases

Each phase ends with every test passing, its real-value validations saved, and one commit on `main`.
Do not start a phase while the previous one has a failing test or an unexplained validation result.

**Order of work (amended 2026-11-10).**

- **Track A, the static paper:** Phases 0, 1, 2, 3, 5, 4, then T, 9a and the wrap-up A8. Phase 5 runs
  before Phase 4 because it answers the objection a reviewer raises first, that every static design uses
  the true θ. Phase 4 does not depend on it.
- **Track B, the adaptive solver comparison:** Phases 6, 7, 8, 9b, 10.

Finish and report Track A before starting Track B. Track A must not wait on anything in Track B.

### Phase 0. Baseline

- Run the full suite and confirm 3452 passing tests.
- Run the scripts in `../../QNT_paper/verification/` and confirm that their outputs match `outputs/`,
  in particular R0-R17. Record any difference.
- Copy `experiments/results/*.csv` to `experiments/results/v0.4/`.
- Create `experiments/results/validation_v05/` and an empty `experiments/validate_v05.jl` with the same
  structure as `validate_v04.jl`.
- **Commit:** "Phase 0: v0.5 baseline, v0.4 results kept".

### Phase 1. Prune threshold and round counts (README C1, C2)

**Tests first:**
- In `test_oed_support.jl`, rebuild the depolarizing path at N = 31, r = 2. The test environment cannot load
  `experiments/common.jl` (it needs CSV and DataFrames), so rebuild it directly: `path(32)` and
  `θ = 0.05 .+ 0.25 .* rand(Xoshiro(hash((:path, 31, 2)) % UInt32), 31)`, which is exactly what `draw` does
  for this family. Check the θ against `draw` once, outside the test. Assert that the M-shot protocol
  is within 0.1% of the unpruned bound (R13). This fails at v0.4 with a ratio of 39.27, which is the point.
- Assert that pruning still never drops below rank N (an existing behavior: keep its test).
- Write a test that `column_generation` with `max_rounds = 1` on a network that needs more rounds reports
  that it hit the cap, and one that a normal solve does not.

**Implement:** choose the prune policy, and test both candidates against R13 on all 10 path draws: a
lower default `tol`, or keeping every weight that `protocol_matrix` would give at least one shot. Pick the
one that passes with the smallest change elsewhere, and explain the choice in the commit message.
Then add `rounds` and `hit_cap` to `run_scaling`'s output, and the cost columns of A1 in the same change, so
the grid reruns only once.

**Validate on real values:** rerun `run_scaling` (about 45 minutes at v0.4), `run_exp0` and
`run_exp4_check`. Write `validation_v05/C1_vs_v04.csv` comparing every cell with `results/v0.4/`. Expect
the path at N = 31 to change and everything else to change only slightly. Report the largest change in
`crb_a`, `mse_total` and each fitted slope. Confirm rounding efficiency ≥ 0.999 on every cell, and no
`hit_cap`. Regenerate the figures with `plot_all.jl`.

**Commit:** "Phase 1: prune keeps information-bearing probes; record column generation rounds".

### Phase 2. Bit flip with Euler routing (Exp 6)

**Tests first:**
- A property test of Corollary 2: on a few hundred small random networks and for each noise model, the
  Euler A value from column generation is at least `closed_form_design` evaluated with that model's `q`.
- Reproduce `check_theory_claims.jl` section 6 on its own seeds: x1.09 (star 16), x1.21 (dumbbell 17),
  x2.17 (tree 16), x63.24 (path 7), x1208 (path 11), to two significant figures.

**Implement:** the `routings` argument of `run_scaling`, `run_exp6.jl` and `plot_exp6.jl`.

**Validate on real values:** on the v0.4 draws, the Euler value is at least the shield value in every cell
that solves. Report which lines stop at the time limit, and where.

**Commit:** "Phase 2: Exp 6, what the Hadamard shield buys".

### Phase 3. Gain over naive designs (Exp 5)

**Tests first:**
- Each naive design (`seed_uniform`, `single_pass`, `fixed_n2`, `opt_support_uniform`) is feasible and has
  rank N on every family and N of the grid, for both routings.
- On a single shielded cell with a common θ, the A ratio of `single_pass` to optimal equals `s(n*)/s(1)`
  computed by hand from `H` (exactly, up to rounding), which is about `0.162/θ` for small θ.
- The CRB ratio is ≥ 1 for every naive design, as a property test.

**Implement:** `run_exp5.jl`, `plot_exp5.jl`, including the low-noise arm of A2, where the gain is largest.

**Validate on real values:** compare the CRB ratio on the dumbbell at N = 7 with Exp 0's `seed_uniform`
row in `exp0_mse_vs_criterion.csv` (a predicted ratio of 1.78 for bit flip, 1.28 for depolarizing, on
Exp 0's fixed θ).

**Commit:** "Phase 3: Exp 5, gain of the optimal design over naive designs".

### Phase 4. Constants, noise strength and shot budget (Exps 9, 10)

**Tests first:**
- The integer optimum table R6, from `simQNT.best_length`.
- For θ = 0.05 and 0.01, a simulation of `2e6` shots of the optimal single-channel probe gives `P0` within
  `|z| < 4.5` of `(1+q^n)/2` (0.715234 and 0.727398).
- The budget formula `N·(mean qℓ)²/(c H(u*) ε²)` against R16 on the v0.4 bit-flip rows.

**Implement:** `run_exp9.jl`, `run_exp10.jl` and their plots. No `src/` change is expected.

**Validate on real values:** in Exp 10, the M = 20 000 point of each cell matches the v0.4 (or Phase 1)
`scaling.csv` row within its Monte-Carlo interval.

**Commit:** "Phase 4: Exps 9 and 10, constants, noise strength and shot budget".

### Phase 5. Robustness to the design point (Exp 7)

**Tests first:**
- Port `../../QNT_paper/verification/adaptive_claims.py` part 1 to a Julia property test: Proposition 6
  holds on 500 random cases, and reproduces R4 exactly.
- At δ = 0 the design equals the oracle design and has efficiency 1 within 1e-12.
- Pitfall 1: `design_experiment(net, M; θ = θ_wrong).crb_exact` differs from `crb(net, ex)`, and the
  experiment uses the latter.

**Implement:** `src/solvers/metrics.jl` first, with the tests listed for it under Phase 6 (A3). Then
`run_exp7.jl` and `plot_exp7.jl`, including the two-stage protocol Exp 7b (A4), with A4's own tests and
pass condition.

**Validate on real values:** under the shield, `1/η` from every Exp 7 row is below Proposition 6's bound
computed from that row's own ρ and κ. Any violation stops the phase.

**Commit:** "Phase 5: Exps 7 and 7b, robustness and a two-stage protocol".

### Phase T. Theory checks (A5)

Three verification scripts that close questions a reviewer is likely to ask: whether `|0⟩` with a Z
measurement is the best single-qubit probe, whether the certificate can be made global with a finite
search radius, and how the optimal crossing count changes when the budget counts channel uses instead of
probes. They need no change in `src/`. The details, expected values and tests are in §8, A5.

**Commit:** "Phase T: theory checks for input states, certificate radius and cost".

### Phase 9a. Multicast on stars, analytic part (A6)

The first half of Phase 9 below: outcome tables, Fisher information by enumeration, R3a-R3c and the three
resource counts. No circuits and no simulation. See §8, A6.

**Commit:** "Phase 9a: multicast bounds on stars".

### Track A wrap-up (A7, A8)

Write `experiments/paper_numbers.jl` and its outputs (A7), then release Track A as v0.5.0 (A8).
Report to the owner which `\todo` in the paper each result resolves, and every paper number that changed
against v0.4.

**Commit:** "Track A: v0.5.0".

---

**Track B starts here.** Do not begin it until Track A is reported and the owner says to go on.

### Phase 6. Solver infrastructure: pool, metrics, chase, loop, baselines

**Tests first:**
- `ProbePool`: adding the same probe twice merges counts; `probe_matrix` round-trips; an `estimate` on
  pooled data equals an `estimate` on the same rows given separately (this is a real identity of the
  binomial likelihood).
- `design_value` on the closed-form weights at R1's θ returns R1a, and R1c multiplied by `fisher_scale = 4/9`
  (it works in `q` units). `design_efficiency` of the
  oracle design is 1. `design_efficiency` of `seed_uniform` on Exp 0's dumbbell equals 1/1.78 (bit flip,
  A) to the precision of that CSV.
- `chase!`: on a hand-worked example (target `[0.5, 0.3, 0.2]`, `S = [0, 0, 0]`, B = 10) the increments
  are `[5, 3, 2]` (worked by hand; the same holds with `t = sum(S)` instead of `sum(S) + 1`). With a fixed
  target and K entries, `|S_k/t − target_k| ≤ (K−1)/t` for every k and t: an entry only overshoots by at most
  one shot, and the deficits sum to zero. Test this bound on random targets. With the tie-break of §4, an
  entry with zero target never receives a shot.
- `run_adaptive` with `Oracle`: the efficiency is 1 at every checkpoint, up to rounding.
- `run_adaptive` with `Uninformed`: the efficiency equals `design_efficiency` of `seed_uniform`, computed
  directly.
- θ̂ on the box is clipped, and `clip_events` counts it (force this with tiny `M0`).
- Same `rng` seed gives an identical trace.
- On a shielded network no solver ever sends a multi-channel probe.

**Implement:** `pool.jl`, `chase.jl`, `loop.jl`, `static.jl`, the exports. `metrics.jl` exists since Phase 5
(A3): keep its tests passing and add any that are still missing from the list above.

**Validate on real values:** run `Oracle`, `Nominal` and `Uninformed` on star 16 and tree 16 (v0.4 draws,
both noise models) and check that the final MSE of `Oracle` matches the v0.4 Exp 3 cell within its
Monte-Carlo interval.

**Commit:** "Phase 6: solver infrastructure and static baselines".

### Phase 7. Iterative solvers

**Tests first, for each solver:**
- `TwoStage(f)`: the first `f·T` shots go to the out-and-back probes and the rest to one design. On a
  shielded cell with a large first stage, efficiency meets Proposition 6 computed from the first-stage
  estimate. On the same draws and seeds it reproduces the rows of `exp7b_two_stage.csv` (A4).
- `Batched(K)`: exactly K re-solves, with stage sizes as specified.
- `OPALFixed`, `OPALRoutes`: a batch is exactly `chase!` against the current target; with `θ_oracle = θ`
  the efficiency tends to 1 (V-S1).
- `AdaptiveWynn`: under the shield, the chosen channel maximizes `b_i s_i` (compare with an exhaustive
  search over single-channel probes and with R5's box). Under Euler routing, the probe equals the best
  result of `simQNT._price_local_all`.
- `OnlineMultiplicative`: one update equals `multiplicative_design(X, q̂, :A; iters = 1, tol = 0, p0 = p)`.
- `PosteriorSampling`: over many draws, the sample covariance of `θ̃` matches `F⁻¹` (statistical test with
  a stated standard error); every draw is clipped into range.

**Implement:** `replan.jl`, `opal.jl`, `wynn.jl`, `multiplicative.jl`.

**Validate on real values (in `validate_v05.jl`):**
- **V-S1, oracle sanity:** with `θ_oracle = θ`, every target-based solver reaches efficiency above 0.99 on
  star 16 and tree 16 for both noise models.
- **V-S2, reproduce Wang et al.:** bit-flip star with L = 39, root-independent multicast, their
  Algorithm 4 target (R3b checks the target), leaves sampled as independent Bernoulli outcomes with
  non-flip probability `μ = 1 − θ`. Use `chase!` with their initial phase `T0 = ξT`, `ξ = T^(-1/3)`.
  Fit the log-log slope of simple regret versus T over at least two decades. It must be −1/3 or steeper.
  If it is not, the chase or the target is wrong, so do not proceed to Phase 8.
- **V-S3:** `TwoStage` on shielded cells meets Proposition 6.

**Commit:** "Phase 7: iterative solvers".

### Phase 8. Solver comparison runs (Exp 8)

Follow the README's Exp 8. Smoke test, time one cell, estimate the full run, then run. If the estimate is
over about two hours, propose a smaller grid to the owner first. Plot with `plot_style.jl`. Report which
solver wins where, by how much, and at what cost, pairing solvers on the same draws and seeds, and report
the measured regret rate of `OPALRoutes` without claiming a theorem.

**Commit:** "Phase 8: Exp 8, adaptive solver comparison".

### Phase 9. Multicast on stars (Exp 11)

**Split by A6.** The table, Fisher-information and R3 tests, and the CSV of bounds, are Phase 9a in
Track A. The circuit tests, the simulation and the MLE check are Phase 9b in Track B. The text below
describes both halves.

**Tests first** (`test_multicast_star.jl`):
- Each protocol's outcome table sums to 1 for random θ.
- At N = 3 (the 4-node star of De Andrade et al.), the tables equal their Tables I and II entry by entry,
  using their non-flip convention `θ_paper = 1 − θ_ours`.
- The Fisher information of IE from the table (by enumeration) equals `diag(1/(θ(1−θ)))`, and RI's equals
  `diag((1−φ)/(θ(1−θ)))` for the non-root channels. BF and the two-step local protocols: enumeration agrees
  with a finite-difference Hessian of the log-likelihood.
- R3a, R3b, R3c on R1's θ.
- **Circuits:** for N = 3 and 8, the outcome frequencies of circuits built for `simQNT._pf_sample` match the
  tables (`|z| < 4.5` per outcome with at least 1e5 shots). A GHZ measurement is the inverse GHZ circuit
  followed by Z measurements.

**Implement:** `experiments/multicast_star.jl`, `run_exp11.jl`, `plot_exp11.jl`.

**Validate on real values:** the per-state ratios reproduce `../../QNT_paper/verification/multicast_preview.py`
on its fixed θ vectors. The MLE from simulated multicast data reaches the CRB on N = 8 within its interval.
Report all three resource counts (per state, per qubit, per channel use), and state that these protocols
assume ancillas at the center and that GHZ measurements are global.

**Commit:** "Phase 9: Exp 11, multicast benchmark on stars".

### Phase 10. Wrap-up

- Add every new run and plot to `run_all.jl` and `plot_all.jl`, and add `--quick` support.
- Add a v0.5 section to `README.md` (top level) like the v0.4 one, and update `experiments/README.md`'s
  status table.
- Bump `Project.toml` to `0.6.0` if Track A was released as `0.5.0` (A8). Otherwise to `0.5.0`.
- Run the full suite, the quick pipeline and `validate_v05.jl` one last time.
- **Commit:** "Phase 10: v0.6.0" (or v0.5.0, as above).

Exps 12-15 in the README are optional. Do not start them unless the owner asks.

---

## 6. Definition of done

**Track A is done when:**

- [ ] Phases 0-5, T, 9a and the wrap-up are committed, and R0-R17 are reproduced or their differences explained.
- [ ] Exp 7b meets its bound on every shielded run (A4), and Exp 5 reports all three θ ranges (A2).
- [ ] `results/paper/` is committed, with the list of paper numbers that changed against v0.4 (A7).
- [ ] Every `\todo` in the paper's results sections has a reported number, or a stated reason why it was not run.

**The whole plan is done when**, in addition:

- [ ] `Pkg.test()` passes, with every new function covered by a test written before it.
- [ ] All of R0-R17 reproduced within tolerance, or a reported, explained difference.
- [ ] Every real-value validation saved in `experiments/results/validation_v05/`, with expected value,
      measured value and tolerance.
- [ ] V-S1, V-S2 and V-S3 pass.
- [ ] Rounding efficiency ≥ 0.999 on every cell after Phase 1; no column generation run hits its cap.
- [ ] Every figure drawn with `plot_style.jl` and inspected after rendering.
- [ ] One commit per phase on `main`, nothing pushed, `../SDP_solver/` untouched.
- [ ] A report per phase to the owner in the README's "Reporting back" format.

---

## 7. Stop and ask the owner when

- A real-value validation fails and you cannot find a bug. Report the numbers; do not tune them away.
- You need to change `src/` outside `src/solvers/`, `src/oed/support.jl` (C1) and the column-generation round
  count (C2), or change the public API beyond §4.
- A full run would take more than about two hours on the laptop. Propose the Slurm route in `hpc/` before
  proposing a smaller grid, and let the owner choose.
- The prune fix changes results outside the depolarizing path at N = 31 by more than their Monte-Carlo
  intervals.
- Anything needs downloading, or an optional experiment (12-15) seems worth starting.

---

## 8. Amendments (2026-11-10, second pass)

Each item is here because it changes what the paper can claim, or protects a claim a reviewer is likely
to test, for little extra work. All of them follow the loop in §1. Where an item changes an experiment,
this section overrides `experiments/README.md`.

### A1. Record what each design costs (Phase 1, in the same rerun as C2)

The paper's budget counts probes. A reviewer will ask what a design costs in channel uses and in network
time, and shielded transits are not free on a real network. Phase 1 reruns the whole grid anyway, so add
these columns to `scaling.csv` now instead of rerunning later:

| Column | Meaning |
|---|---|
| `sensing_per_shot` | Mean of `sum(n)` over the M shots of the rounded protocol |
| `hops_per_shot` | Mean walk length of `compile(net, n)` over the M shots, shielded hops included |
| `max_hops` | Longest walk in the protocol |

**Tests first:** `sensing_per_shot` equals `sum(counts .* sum(X, dims = 2)) / M` on a protocol built by
hand. Under Euler routing `hops == sum(n)` for every probe, since every hop senses. Under the shield
`hops >= sum(n)`, and the difference equals the number of shielded hops in the compiled walk.

### A2. A low-noise arm for Exp 5 (Phase 3)

On the standard grid, `θ ~ U(0.05, 0.3)`, the optimal design beats the naive ones by a factor of 1.3 to
1.9, which undersells the result. Against a single crossing per channel the gain grows as `0.162/θ`, so it
is about 10x at `θ ≈ 0.016` and 100x at `θ ≈ 0.0016`, and low noise is the regime real links aim for.

**Do.** Add a `theta_range` column and also run Exp 5 on `U(0.005, 0.03)` and `U(0.0005, 0.003)`, the
ranges of Exps 9 and 11. Use `θ ./ 10` and `θ ./ 100` of the v0.4 draw, so the three ranges share their
graphs and random variates. Under the shield the design is closed form, so run every family and N. Under
Euler routing `n*` is large and pricing may be slow: time one star cell and one tree cell at N = 16 first,
then run what fits in the time limit and report where each line stops. Compute the bound for every row.
Simulate a row only after timing one cell with walks of that length.

**Tests first:** the `0.162/θ` check of Phase 3 at `θ = 0.01` and `θ = 0.001`, against `H` by hand. The
standard range reproduces the standard-grid rows of the same run exactly.

**Report:** the gain versus N for each θ range, and the gain versus the mean θ at a fixed N.

### A3. `metrics.jl` moves to Phase 5

Exp 7 needs `design_value`, `design_efficiency` and `regret`. Write `src/solvers/metrics.jl` in Phase 5,
with the tests listed for it under Phase 6, so that Track A does not wait on the solver infrastructure.
Phase 6 then starts from a file that already exists and is tested.

### A4. Exp 7b: a two-stage protocol that needs no prior knowledge (Phase 5)

Every static result designs at the true θ. Exp 7 shows what a wrong design point costs, but the paper also
needs one protocol that starts from nothing, and one measured answer to how close it gets to the oracle.
The two-stage plug-in is that protocol. It needs one design solve and none of the solver infrastructure,
and Proposition 6 predicts that under the shield there is little left to gain beyond it.

**Do.** In `run_exp7.jl`, CSV `exp7b_two_stage.csv`. The cells of Exp 7, both noise models, r = 1..10,
`rep = 1..30`, total budget `T` in {5 000, 20 000, 80 000}, first-stage fraction `f` in
{0.02, 0.05, 0.1, 0.2}:

1. Send `round(f T)` shots, spread uniformly over `out_and_back_seed(net)`.
2. `θ̂ = estimate(...)`. Clip to `[1e-3, θmax - 1e-3]` and count the clip events.
3. Design at the clipped `θ̂` and send the remaining shots with `protocol_matrix`.
4. Estimate from the pooled data of both stages. Stack the rows: the likelihood keeps its form.

Baselines on the same draws and seeds: `oracle` (the static design at the true θ, all T shots), `nominal`
(designed once at θ = 0.175 on every channel) and `uninformed` (all T shots on the seed).

Columns: `family, N, noise, r, rep, T, f, protocol, eta, eta_design, mse_total, mse_total_se,
boundary_frac, clip_events, n_probes_used, design_seconds`. `eta` is the efficiency of the pooled empirical
design at the true θ, and `eta_design` that of the second-stage design alone.

**Tests first:**

- `f = 1` reproduces `uninformed` exactly on the same seed.
- Information adds, so `M_pool ⪰ (1 - f) M_design` and therefore `eta >= (1 - f) * eta_design`, up to
  rounding. Test this on every row.
- With `θ̂` forced to the true θ, `eta >= 1 - f` up to rounding.
- Pitfall 1 of the README: efficiencies and bounds are evaluated at `net.θ`, never at the design's θ.

**Pass if.** Under the shield with A-optimal weights, `1/eta <= bound / (1 - f)` on every run, with
Proposition 6's bound computed from that run's own ρ and κ. Any violation stops the phase.

**Report:** per family and noise model, the smallest `f` whose MSE is within its Monte-Carlo interval of
the oracle's, how the two-stage protocol compares with `nominal` and `uninformed`, and whether networks
under Euler routing need a larger first stage than shielded ones.

### A5. Phase T: theory checks that close likely reviewer questions

These are verification scripts in `../../QNT_paper/verification/` (the owner asks for them through this
plan), each with a saved output. They need no change in `src/` and can run at any point in Track A.

**(a) Is `|0⟩` with a Z measurement the best single-qubit probe?** Theorem 2 is optimal over probes that
are prepared in `|0⟩` and measured in Z. For a pure input whose Bloch vector makes an angle α with the y-z
plane, the QFI of a bit-flip probe should be `cos²α` times the paper's value, so `|0⟩` is optimal, and a
probe that is half of a Bell pair with an idle ancilla should have the same QFI as `|0⟩`. A numerical check
on 2026-11-10 agreed with both to 10 digits at θ = 0.07 and n = 5. Script `input_state_optimality.py`:
compute the SLD QFI numerically over a grid of input states, several θ and n, both noise models, and the
Bell-pair input. Expected ratios: `cos²α` for bit flip, 1 for depolarizing (by symmetry), 1 for the
ancilla. This supports a short proposition, which the owner writes and proves.

**(b) A finite radius for the certificate.** Pricing is a local search, so optimality under Euler routing
is certified only over the candidates. But `ψ_A(n) <= H(u(n)) · λ_max(D⁻¹ M⁻² D⁻¹) / ℓ_min²`, using
`‖n‖₂ <= sum(n) <= u(n) / (2 ℓ_min)`, and `H` decreases for `u > u*`. So there is a `U0` beyond which no
probe can violate the certificate, and enumerating every feasible probe with `u(n) <= U0` is a complete
proof of optimality. The same argument with `M⁻¹` covers D. Script `certificate_radius.jl`: compute `U0`
for the 8 reference instances and the 200 depolarizing cells with N <= 6, report whether the existing
enumeration box covers it, and where it does not, report the number of probes to enumerate before
extending the enumeration. **Tests first:** on random small instances, no enumerated probe with `u > U0`
has `ψ > b`. If `U0` makes enumeration infeasible even at N <= 6, report that. Do not loosen the bound.

**(c) Probes versus channel uses.** `n*` maximizes the information per probe. Per sensing crossing the
information is proportional to `H(u)/u`, which is largest as `u → 0`, so the best crossing count depends
on what a probe costs. With a cost of `c0 + n` per probe, where `c0` is preparation, measurement and
transit in units of one crossing, the single-channel optimum maximizes `H(2nℓ) / (ℓ² (n + c0))`. Script
`cost_aware_constants.py`: tabulate the optimal `u`, `Q` and `P0` for `c0` in {0, 1, 3, 10, 30, ∞} and θ in
{0.001, 0.01, 0.1}. `c0 = ∞` must reproduce R0. Together with A1's `hops_per_shot`, this gives the paper
one table that states its optimality under both budgets. It is the analytic part of the README's Exp 14.
The full experiment stays optional.

### A6. Phase 9 splits into 9a (Track A) and 9b (Track B)

**9a, analytic benchmark.** The outcome tables, the Fisher information by enumeration, R3a-R3c, and the
three resource counts (per state, per qubit, per channel use) on the three θ ranges, written to
`exp11_multicast.csv`. Its tests are every Phase 9 test except the circuit test. This is enough for a
comparison table in the paper, presented as bounds computed from the published outcome distributions,
together with the assumptions those protocols make (ancillas at the center, global GHZ measurements).

**9b, simulation.** The circuits for `_pf_sample`, the frequency test, and the MLE reaching the bound at
N = 8. This runs in Track B, or at the end of Track A if the owner asks.

### A7. Paper numbers come from one script (Track A wrap-up)

`experiments/paper_numbers.jl` reads the CSVs and writes `results/paper/numbers.tex`, with one
`\newcommand` per number, named after what it is (for example `\bitflipBudgetPerChannel`), and one `.tex`
file per table body. The paper inputs these files, so no number is typed by hand and a rerun cannot leave
a stale value behind. The script never solves or simulates anything.

**Tests first:** from the v0.4 CSVs it reproduces five numbers that are already in the paper: the budget
prefactor 1074, the star's A-value slope 2.00 and budget slope 1.00, the tree's routing factor 2.08, and
the bit-flip ratio range 0.92 to 1.09. After Phase 1, it lists every paper number that changed against
v0.4, with the old and new values.

### A8. Release at the end of Track A

Add the Track A runs and plots to `run_all.jl` and `plot_all.jl` with `--quick` support, update both
READMEs, run the full suite and the quick pipeline, and set `Project.toml` to `0.5.0`. The owner tags,
pushes and archives the release. Track B then ends at `0.6.0` in Phase 10.
