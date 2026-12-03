# Experiments: instructions for Claude

You are implementing and running the simulations the paper still needs. The paper is in
`../../QNT_paper/` (`main.tex`, `version2/`). What is missing is listed in
`../../QNT_paper/REVIEW_NOTES.md` section 1 and marked `\todo` in the LaTeX.

**Implementation order, the test-first process, the solver interfaces and the reference values to
reproduce are in `../ai_use/artifacts/PLAN_v0.5.md`. Follow it.** This README specifies each experiment.

**Amended 2026-11-10:** the plan's §8 (items A1 to A8) changes the order of work, adds Exp 7b, a low-noise arm
for Exp 5, cost columns for C2 and three theory checks, and splits Exp 11 into an analytic part and a
simulated part. Where §8 and this README differ, §8 decides.

Read these first: `../CLAUDE.md` (the model), `common.jl`, `run_scaling.jl`, and the paper's
Sections V to VIII. Numbers already in the paper were recomputed from the CSVs by
`../../QNT_paper/verification/`, so treat those scripts as examples of how to check your own.

## Status and order of work

| ID | Task | Paper point it answers | Status (v0.5, Track A) |
|---|---|---|---|
| C1 | Fix the `prune` threshold, rerun the scaling grid | Checklist #8 | Done: `tol = 1e-5`; rounding efficiency >= 0.9999 on all 2100 cells |
| C2 | Record column generation rounds | Global optimality | Done: `rounds`, `hit_cap` in `scaling.csv`; max 13 rounds, no cap hit |
| Exp 6 | Bit flip with Euler routing | #3, what the shield buys | Done: `scaling_bitflip_euler.csv`, `exp6_shield_gain` |
| Exp 5 | Gain over naive designs versus N | #2 | Done, with the low-noise arm: `exp5_gain.csv`, `exp5_gain*` figures |
| Exp 9 | Constants and noise-strength sweep | #4 | Done: `exp9_constants.csv`, `exp9_noise.csv` (the noise table reuses Exp 5's designs) |
| Exp 10 | Shot-budget sweep | #5 | Done: `exp10_budget.csv` |
| Exp 7 / 7b | Robustness to the design point; two-stage protocol | #1 | Done: `exp7_robustness.csv`, `exp7b_two_stage.csv` (shield at the full grid, Euler N <= 17 at 5 draws x 10 reps) |
| Exp 11 | Multicast and global-measurement benchmark, stars only | Comparison with entanglement | Analytic half (9a) done: `exp11_multicast.csv`; circuits and MLE (9b) are Track B |
| Exp 8 | Adaptive solver comparison, including OPAL | #1 and the Adaptive Protocol Design section | Track B, not started |
| Exp 12-15 | Optional extensions | "Should have" list | Not started (14 has its analytic part in `QNT_paper/verification/cost_aware_constants.py`) |

Run `julia --project=experiments experiments/paper_numbers.jl` after any rerun: it rewrites
`results/paper/` (the numbers and table bodies the paper inputs) and lists every number that
differs from `results/v0.4/`. Parallel runs: each `run_exp5/6/7/10.jl` takes a per-line command-line
form and a `--merge` option (the design time limit is process CPU time, so run one single-thread
process per line, and re-solve any timeout alone before reporting it as real).

## Rules

- **Never invent or estimate a result for the paper.** Numbers come from a CSV a script wrote.
- **Report negative results plainly.** If a solver loses, or the theory misses by 10%, say
  so. A check that fails is a finding to report, not something to tune away. Do not change a
  seed, grid or threshold to make a result look better.
- **Do not overwrite existing results.** Before C1 reruns the grid, copy `results/*.csv` to
  `results/v0.4/` (the same way `results/v0.3/` was kept).
- **Commit each phase of the plan on `main` once its tests pass** (the owner allowed commits to `main`
  on 2026-11-10). **Never push**, and never rewrite history.
- **Do not edit the paper unless asked.** Report the numbers and which `\todo` they resolve.
- **Keep the separation:** `run_*.jl` computes and writes CSVs, `plot_*.jl` only reads CSVs
  and never solves anything. Every run script is resumable through `withcsv`.
- **Run `julia --project -e 'using Pkg; Pkg.test()'` from `simQNT.jl/` after any change to
  `src/`.** It has 3452 tests and takes about 2.5 minutes. Add tests for new `src/` code.
- **Each cell gets its own seed** through a hash, like `sim_rng` in `common.jl`, so results
  do not depend on thread count or order. Pair the solvers on the same draws and seeds.
- `LinearAlgebra.BLAS.set_num_threads(1)`, as in `run_scaling`.
- Follow the existing pattern for a `--quick` smoke test (see `run_all.jl`), and run it first.
  Measure how long a cell takes before launching a full grid. No runtimes below are measured
  unless stated.

## The API you will use

```julia
include("common.jl")                     # brings in simQNT, draw, network, mse, withcsv, N_GRID ...
edges, terminals, θ = draw(family, N, r) # the exact graphs and θ of the v0.4 run
net = network(edges, terminals, θ, noise)                    # default routing per noise model
net = Network(edges, terminals, θ; routing = EulerTrail())   # bit flip without the shield

d = optimal_design(net; θ = θ_design, criterion = :A)   # closed form under the shield, else column generation
pr = prune(d)
X, counts = protocol_matrix(pr, M)        # integer shots, at least 1 per support row
a_crb(net, X, counts); d_crb(net, X, counts)            # θ units, evaluated at the TRUE net.θ
m = mse(net, X, counts, θ; R = 30, rng = sim_rng(family, N, r, noise, :tag))   # Pauli-frame backend

res = simulate(net, X, counts; rng, backend = PauliFrameBackend())   # (shots = ..., zeros = ...)
zeros = simulate(net, compile(net, n), shots; rng, backend = PauliFrameBackend())   # one probe
θ̂ = estimate(net, X, res.shots, res.zeros)

# Lower level
q = shrink.(Ref(noise), θ)
closed_form_design(q; criterion = :A)                   # Theorem 2
column_generation(net, q, seed, :A)                     # returns (design, rounds, converged); `d, rounds = ...` still works
multiplicative_design(X, q, :A; iters, tol, p0)         # returns (p, gap)
info_matrix(p, X, q); qfim(X, counts, q); qcrb(X, counts, q)
sensitivity(p, X, q, :A; X_scan); certify(design; X_scan)
out_and_back_seed(net); pass_through_routes(net); out_and_back_routes(net; k = 3)
simQNT._price_local_all(net, q, M, starts; criterion)   # pricing: list of (probe, ψ)
simQNT.criterion_value(:A, M); simQNT.θmax(noise); fisher_scale(noise)
```

## Pitfalls in this code

These are real and easy to hit:

1. **`Experiment.crb_exact`, `.crb_relaxed` and `.efficiency` use the design's θ, not the true
   one.** When the design point differs from the truth, use `a_crb(net, X, counts)` or
   `crb(net, X, counts)`, which default to `net.θ`. `Design.value` is also at the design's θ.
2. **Units.** `Design.value` is in `q` units and is `-logdet M` for `:D`. Convert with
   `a_value(design, noise)` and `d_value(design, noise)`. `scaling.csv`'s `value` column is
   already converted.
3. **An estimate on the box breaks the design.** `estimate` returns values in
   `[0, θmax)`. `θ̂ = 0` gives `q = 1`, and `weights` then throws. Always clip before designing:
   `clamp.(θ̂, 1e-3, θmax - 1e-3)`. Record how often this happens.
4. **`estimate` throws if the rows with shots do not have rank N.** Keep the initial
   out-and-back shots in the pooled data for the whole adaptive run.
5. **`simulate`'s default backend is the slow `RegisterBackend`.** Pass `PauliFrameBackend()`.
6. **`optimal_design` discards the number of rounds**, and `column_generation` stops silently
   at `max_rounds = 80` (see C2).
7. **`certify(design)` only covers the design's own candidate set.** Pass `X_scan` for more.
   Under Euler routing the design is optimal over what pricing can reach, which is not a proof
   over all walks.
8. **`protocol_matrix` needs `M >= support size`.** A small adaptive batch may have fewer shots
   than support points, so use the chase rule below instead of `protocol_matrix` per batch.
9. **`HadamardShield` with `Depolarizing` throws**, by design.
10. **The seeds use `hash` of tuples**, which can change across Julia versions. The saved CSVs
    reproduce exactly on Julia 1.12.6.
11. **`n*` is an integer.** `Q*` and `P0*` are exact only for the continuous optimum. For bit
    flip with `θ` in `[0.05, 0.3]`, `Q` at the integer optimum is between 0.33 and 0.58. At
    `θ = 0.45`, `Q = 0.1`. Compare against the integer prediction, not always against 0.7254.

## Figures

Use `plot_style.jl`: figures are drawn at final printed size (`PAPER_WIDTH`), in Computer
Modern, with `NOISE_STYLE` colors and markers, `log_ticks`/`log2_ticks`, a shared legend at
the bottom, and `save_paper_figure`. `plot_scaling.jl` is the template. Log-log for power
laws; a linear N axis for the path panel. Use `L"..."` labels and never put CSV column names
on an axis. MathTeXEngine does not support `\operatorname`. A `Vector{String}` silently converts
`L"..."` to plain text, so use `Any[...]` for label vectors. Add each new plot function to
`plot_all.jl`, then look at the rendered figure before calling it done, and copy final PDFs
to `../../QNT_paper/figures/`.

---

## C1. Fix the prune threshold

**Problem.** `prune(design; tol = 1e-4)` removes probes that together hold about 0.05% of the
weight, which raises the bound on the depolarizing path at N = 31 by x39, x12, x1.3 and x1.02
on draws r = 2, 5, 10, 3. See `../../QNT_paper/verification/prune_threshold.jl`:
`tol = 1e-5` gives a ratio of 1.000 on all 10 draws.

**Do.** Decide between a lower default `tol` in `src/oed/support.jl` and a threshold tied to the
shot budget (for example, keep every weight that rounds to at least one shot). Check whether
`test/test_oed_support.jl` depends on the old value. Copy CSVs to `results/v0.4/`, then rerun
`run_scaling` and `run_exp0`, and regenerate the figures.

**Pass if.** Rounding efficiency `value / (M * crb)` is at least 0.999 on all 2100 cells, and
all rows outside the depolarizing path at N = 31 change by a small amount only. Report the
largest change in `crb_a`, `mse_total` and each fitted slope against v0.4.

## C2. Record the rounds

**Do.** Add `rounds` and `hit_cap` columns to `scaling.csv` (for example, `run_scaling` calls
`column_generation` directly under Euler routing, or `optimal_design` gets a way to return the
count). Do together with C1 so the grid only runs once.

**Pass if.** No cell has `hit_cap = true`. A spot check of the 42 hardest cells used at most 11
rounds. If any cell hits the cap, raise `max_rounds` and rerun it.

---

## Exp 5. Gain over naive designs versus N

**Why.** "OED helps" currently rests on one network with N = 7. Paper: `results/criterion.tex`.

**Do.** New `run_exp5.jl`, CSV `exp5_gain.csv`. For every family, N and noise model on the
standard grid, r = 1..10, `M = 20_000`, compare the A-optimal design against:

- `seed_uniform`: uniform on `out_and_back_seed(net)`.
- `single_pass`: under the shield, one crossing of each channel, uniform (this is BypassUnicast).
  Under Euler routing, use `pass_through_routes(net)` plus enough out-and-back rows for rank N.
- `fixed_n2`: under the shield, two crossings of each channel, uniform.
- `opt_support_uniform`: the optimal design's probes with uniform weights. This separates the
  value of the routes from the value of the weights.

Columns: `family, N, r, noise, design, crb_a, crb_d, mse_total, mse_total_se, gen_var,
boundary_frac`. Compute the bound for all rows; simulate with `R = 30`.

**Figure.** `exp5_gain.pdf`: 2×3 grid of MSE ratio (naive over optimal) versus N.

**Pass if.** Every CRB ratio is at least 1 (for A), up to rounding. On a single cell under the
shield with a small common `θ`, the ratio against `single_pass` should be about `0.162/θ`.

## Exp 6. Bit flip with Euler routing

**Why.** Every bit-flip line in the paper is also an unconstrained line, so the shield's value is
never measured. Paper: `results/optimality.tex`.

**Do.** Give `run_scaling` a `routings` argument. New CSV `scaling_bitflip_euler.csv`, on the same
draws and grid, `M = 20_000`. Expect this to be hard: a bit-flip path at high θ has very small
`q`, so lines may hit the time limit. The existing logic stops a line at the first bad N. Report
where each line stops. Do not raise the limit just to fill in the plot.

**Figure.** `exp6_shield_gain.pdf`: 2×3 grid of the ratio of Euler to shield A value versus N, in
log scale, and the simulated MSE where the MLE is not stuck on the box.

**Preview, not for the paper** (3 draws each, from `verification/check_theory_claims.jl`): x1.09 on
a 16-channel star, x1.21 on a 17-channel dumbbell, x2.17 on a 16-channel tree, x63 on a 7-channel
path, x1208 on an 11-channel path.

**Pass if.** Every Euler value is at least the shield value (Corollary 2).

## Exp 7. Robustness to the design point

**Why.** All static designs use the true θ. Paper: `results/adaptive.tex`; compare with
the adaptive section's Proposition 6 (`prop:wrong`) and Table III (`tab:wrong`).

**Do.** New `run_exp7.jl`, CSV `exp7_robustness.csv`. Families star, tree, dumbbell, random sparse
at N = 16 and 64, path at N = 7 and 15, both noise models, r = 1..10. Design points:

- Common error: `θ_design = θ .* (1 + δ)`, δ in {-0.5, -0.25, -0.1, 0, 0.1, 0.25, 0.5}.
- Independent error: `θ_design = θ .* exp.(σ .* randn)`, σ in {0.1, 0.25, 0.5}.
- `flat`: every channel at the midpoint of the prior, 0.175.

Clip `θ_design` to the valid range. Evaluate at the truth: `η = Φ*(θ) / Φ(design; θ)`, using
`simQNT.criterion_value` on `info_matrix(p, X, q_true)`. Simulate with `M = 20_000`, `R = 30`.

**Figure.** `exp7_robustness.pdf`: efficiency versus δ, one panel per family.

**Pass if.** Under the shield with A-optimal weights, `1/η` never exceeds the bound in Proposition 6,
computed from that row's own `ρ` and `κ`. Any violation is a bug or an error in the proposition, so
stop and report it.

## Exp 8. Adaptive solver comparison

**Why.** This is the results half of the Adaptive Protocol Design section
(`version2/adaptive.tex`; results go in `version2/results/adaptive.tex`). Read that section first;
it defines the loop (Algorithm 3), the metrics, and the solvers.

**Do.** The solvers live in `src/solvers/` (owner's decision), with the interfaces in
`../ai_use/artifacts/PLAN_v0.5.md` §4. Then `run_exp8.jl`, CSV `exp8_adaptive.csv`.

Common loop:

```julia
pool = Dict{Vector{Int},Tuple{Int,Int}}()     # probe => (shots, zeros)
send M0 shots over out_and_back_seed(net)     # Proposition 1: first estimate exists
while t < T
    θ̂ = estimate(net, X_pool, T_pool, z_pool)
    θc = clamp.(θ̂, 1e-3, θmax - 1e-3)
    probes, shots = next_batch(solver, state, net, θc, B)
    for each probe: z = simulate(net, compile(net, n), s; rng, backend = PauliFrameBackend())
    update pool; t += B
    at each checkpoint t: record metrics at the TRUE θ
end
```

Solvers, all with criterion `:A` first:

| Name | Update |
|---|---|
| `oracle` | Static, `optimal_design(net; θ = θ)`. Benchmark, needs no loop |
| `nominal` | Static, design once at θ = 0.175 for every channel |
| `uninformed` | Static, uniform on `out_and_back_seed(net)` |
| `two_stage(f)` | `f*T` shots on the seed, then the design at θ̂ for the rest. f in {0.05, 0.1, 0.2} |
| `batched(K)` | K stages of geometric size, re-solve before each. K in {3, 5, 8} |
| `opal_fixed` | Freeze the probes of the design at the first θ̂, chase only their weights |
| `opal_routes` | Recompute the whole design at each update, chase over the union of all probes used |
| `wynn` | Send the probe with the largest `ψ` under the empirical design, with no target design |
| `mult(s)` | One multiplicative step per update on the current weights, `multiplicative_design(X, q̂, :A; iters = 1, tol = 0, p0 = p)`, price every `s` updates |
| `posterior` | As `batched`, but design at a draw from `N(θ̂, F⁻¹)`, clipped |

**Chase rule** (OPAL, Wang et al. arXiv:2504.21549, Algorithm 2):
repeat B times with the target `φ` held fixed:
`k = argmax(φ .- S ./ t); S[k] += 1; t += 1`. Per-shot MLE is not feasible at these T, so this is
their lazy variant (Algorithm 3). Use `B` in {T/200, T/50}. Their initial phase is
`T0 = ξT`, `ξ = T^(-1/3)`; also try `T0 = 0.1T`, as in their experiments.

**Targets.** Under the shield, `closed_form_design(q̂)`, cost O(N). Under Euler routing,
`column_generation(net, q̂, X_current, :A)` warm-started from the current candidates, which must span
R^N (they do, since the seed is included). For `opal_fixed`, `multiplicative_design(X_frozen, q̂, :A)`.

**Wynn.** Under the shield, by Lemma 5, take the channel maximizing `b_i s_i` with its `n*` at `θ̂`,
cost O(N). Under Euler routing, call `simQNT._price_local_all(net, q̂, M, starts; criterion = :A)`.

Grid: star 16 and 64, dumbbell 17, tree 16 and 64, random sparse 16, path 7, both noise models,
r = 1..10, `rep = 1..30`, `T` checkpoints at {1e3, 2e3, 5e3, 1e4, 2e4, 5e4, 1e5, 2e5}. Include
`T = 1e6` only if a cell is cheap. Measure the time of one cell first.

Columns: `family, N, noise, r, rep, solver, params, t, eta, regret, mse_total, mse_mean,
boundary_frac, clip_frac, n_probes_used, n_updates, cpu_seconds`.

Definitions: `ξ_t = S ./ t`, `Φ(ξ_t) = tr inv(info_matrix(S ./ t, X, q_true))`,
`Φ* = optimal_design(net; θ = θ).value`, `η = Φ*/Φ(ξ_t)`, `regret = (Φ(ξ_t) - Φ*) / fisher_scale(noise)`.

**Figures.** `exp8_efficiency.pdf`: η versus t, one panel per family, one line per solver at its best
setting. `exp8_final.pdf` or a table: final MSE over the oracle's MSE, with intervals. `exp8_cost.pdf`
or a table: CPU per update.

**Validate before trusting any comparison:**

1. Oracle sanity: with θ̂ forced to the true θ, `opal_routes` has η → 1, and `oracle` has η = 1 up to
   rounding.
2. Reproduce Wang et al. on their own setting: bit-flip star with L = 39, root-independent multicast,
   their Algorithm 4 target, simulated by sampling each leaf as Bernoulli. Their simple regret should
   fall at least as fast as `T^(-1/3)`. If it does not, the implementation is wrong. Their target is in
   `../../QNT_paper/verification/multicast_preview.py` (`ri_opal`). Convert conventions: their `μ` is the non-flip
   probability, `μ = 1 - θ`.
3. Under the shield, `two_stage` after a first stage with relative error `f` should meet Proposition 6.

**Report.** Which solver wins where, by how much, and at what cost, with intervals, and pair the
solvers on the same draws. In particular: does adaptivity beat the nominal design? Does anything beat
`two_stage` under the shield, where Proposition 6 predicts little is left to gain? Do Euler networks
show larger differences, as the paper suggests they might? The paper says the regret theorem does not
carry over to `opal_routes`; state the measured rate but do not claim a theorem.

## Exp 9. Constants and noise-strength sweep

**Why.** `Q*` and `P0*` are a headline claim with no figure, and `θ ≥ 0.05` is noisier than many
channels of interest. Paper: new subsection after `results/optimality.tex`.

**Do.** New `run_exp9.jl`, CSVs `exp9_constants.csv`, `exp9_noise.csv`.

- Constants: for common θ in {0.001, 0.003, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.45} and both noise
  models, simulate the optimal single-channel probe with `2e6` shots. Report the integer `n*`, empirical
  `P0` with an interval, the exact prediction `(1 + q^n)/2`, and the distance from 0.7254.
- Noise strength: star N = 8 and 64, tree N = 16 and 64, both noise models, with `θ_i ~ U(a, b)` for
  (a, b) in {(0.0005, 0.003), (0.005, 0.03), (0.05, 0.3)}. Report the A value and `M_req`. Since the
  error scales with θ, also report `M_req` at a fixed *relative* precision.

**Figure.** `exp9_constants.pdf`: `P0` versus θ with the integer prediction and a line at 0.7254.

**Pass if.** Empirical `P0` agrees with `(1 + q^n)/2` within its interval everywhere and approaches
0.7254 as θ decreases. The paper's budget formula (label `eq:mreq`) predicts the star's `M_req`; report the ratio.

## Exp 10. Shot-budget sweep

**Why.** The paper says MSE/CRB should approach 1 on non-asymptotic cells. Measure it. Paper:
`results/accuracy.tex`.

**Do.** New `run_exp10.jl`, CSV `exp10_budget.csv`. Depolarizing, A-optimal, on tree and random sparse
at N = 64, random dense at N = 64, and path at N = 11, 15, 23. M in {2, 8, 32, 128} x 1e4, r = 1..10,
`R = 30`. Add `M = 5.12e6` on the path if it is cheap. Use `mse` for both MSE and intervals.

**Figure.** `exp10_budget.pdf`: MSE/CRB versus M, one line per cell.

**Pass if.** Report whichever is true. If a ratio does not approach 1, the paper's expectation is wrong
and needs changing. On the path at N = 23 and above, also report the M at which the per-channel CRB
standard deviation first falls below the parameter range, and whether `boundary_frac` drops there.

## Exp 11. Multicast and global-measurement benchmark

**Scope confirmed: star networks only** (owner, 2026-11-10). Mergecast and general graphs only if asked later.
Protocol models go in `experiments/multicast_star.jl`, not in `src/`.

**Why.** On a star, one multicast state gives independent samples of nearly every channel, so per state
its total error grows as N while unicast grows as N². Whether unicast or multicast is better depends
on how resources are counted, so a comparison that uses one budget is misleading. Paper: `\todo` in
`discussion.tex`.

**Preview, closed form, not simulated** (`../../QNT_paper/verification/multicast_preview.py`), unicast
`tr F⁻¹` divided by IE-with-GHZ `tr F⁻¹`, so below 1 means unicast is better:

| θ range | N | per state | per qubit | per channel use |
|---|---|---|---|---|
| U(0.05, 0.3) | 4 / 64 | 3.2 / 50 | 0.80 / 0.78 | 2.1 / 2.0 |
| U(0.005, 0.03) | 4 / 64 | 0.44 / 6.8 | 0.11 / 0.11 | 2.6 / 2.4 |
| U(0.0005, 0.003) | 4 / 64 | 0.05 / 0.69 | 0.011 / 0.011 | 2.7 / 2.5 |

**Protocols** (De Andrade et al., arXiv:2307.05854, Tables I and II and Sec. IV-C). Their `θ_j` is the
**non-flip** probability, so `θ_paper = 1 - θ_ours`. Bit-flip stars only.

| Protocol | Measurement | Outcome distribution | Qubits per state | Channel uses per state |
|---|---|---|---|---|
| IE | Global GHZ | `α(s, θ)`, product over all N channels | N (Bell pair + N-2 ancillas) | N |
| BF | Global GHZ | `α(s0, θ0) p_M(s, θ)` | Read the paper | N+1 |
| RI | Local ZZ | `α(s_{1:}, θ_{1:})`, root not informed | N-1 (root + N-2 ancillas) | N |
| RI+M, IE or BF with ZZ+XX | Local | Tables I, II and Eqs. 20-22 | Read the paper | Read the paper |

`α(s, θ) = Π_j (s̄_j θ_j + s_j (1-θ_j))`. `p_M(s, θ) = θ0 α(s, θ_{1:}) + (1-θ0) α(s̄, θ_{1:})`.

So per state: IE has `F = diag(1/(θ_j(1-θ_j)))`, and RI with root allocation φ has `F_jj = (1-φ_j)/(θ_j(1-θ_j))`.
For BF and the local two-step protocols, compute the Fisher information by enumerating the outcome table
(feasible to about N = 16). Their paper does not give closed forms.

**Important differences to state in the paper:**

- These protocols assume the center node can **prepare new qubits** (`|0⟩` ancillas). The unicast model
  does not. Wang et al. arXiv:2511.01074 removes this assumption with Mergecast.
- GHZ measurements are **global** and "require distributed entanglement" (their Sec. III-C), which
  De Andrade et al. do not count as a resource. Report the global protocols as a best case, and always
  alongside the local ones.
- Unicast with `n*` maximizes information per *probe*. Per channel use, one crossing is about 2.5x better
  at small θ, since `H(u*)/u* ≈ 0.406`. Include unicast with n = 1 and n = 2. See also Exp 14.

**Do.** New `run_exp11.jl`, CSV `exp11_multicast.csv`: stars with N in {3, 4, 8, 16, 32, 64} (enumeration
protocols up to N = 16), the three θ ranges above, r = 1..10. Columns: protocol, per-state `tr F⁻¹` and
`det(F⁻¹)^(1/N)`, qubits, channel uses, whether it needs global measurement, whether it needs center ancillas.

Then validate by simulation on N = 3 and 8: build the circuits with `simQNT._pf_sample(circuit, nqubits,
nbits, M, rng)`, which handles multi-qubit circuits (it is tested on a Bell pair), and check the outcome
frequencies against the tables. A GHZ measurement is the inverse GHZ circuit followed by Z measurements.
Then run the MLE and compare empirical MSE with the bound.

**Figure.** `exp11_multicast.pdf`: for each θ range, the ratio versus N under the three budgets.

**Pass if.** Frequencies match the tables (`|z| < 4.5`, as in `test_simulate.jl`). The IE and RI bounds
match `verification/multicast_preview.py`. Report the crossover N per budget. Do not pick a budget that
favors unicast; report all three.

---

## Optional extensions

**Exp 12, terminal placement.** Fixed random sparse graph, N = 32, depolarizing, 1, 2, 4, 8, 16 terminals.
Plot the routing factor (value over `closed_form_design(q_dep).value / c`). This tests the Discussion's
suggestion that terminal placement matters more than the noise model.

**Exp 13, SPAM and gate noise.** The shield assumes perfect Hadamards and a pure bit-flip channel. Add noise
to `_pf_circuit`: a depolarizing `PauliError` after each H, a phase-flip component in the channel, and
preparation and measurement flips. The estimator still assumes no such noise, so measure the resulting
**bias** and MSE versus strength, with and without long shielded transits. This needs a change in
`src/simulate.jl` and tests, so confirm with the user. Wang et al. arXiv:2511.01074 is the reference for
SPAM models.

**Exp 14, cost-aware designs.** Exp 11 shows that `n*` is optimal per probe but not per channel use. Under
the shield, maximize `H(2nℓ) / (ℓ² (n + d_i))`, where `d_i` is the shielded transit length, and compare
the two objectives under a budget of channel uses. This addresses "More realistic costs" in the Discussion.

**Exp 15, a real topology.** Run Exps 1-4 on one real network graph. Wang et al. use Roofnet (37 nodes, 114
links). Ask the user which graph, and do not download data without asking.

---

## Reporting back

For each task, tell the user: what ran (grid, seeds, CSV path), the result in one or two sentences with
numbers, whether each "Pass if" held, anything surprising, and which `\todo` in the paper it resolves.
Copy final PDFs to `../../QNT_paper/figures/` only when asked. Add a verification script to
`../../QNT_paper/verification/` for any number that will go in the paper.
