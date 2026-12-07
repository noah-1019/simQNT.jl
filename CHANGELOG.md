# Changelog

Changes by version, moved here from the README. Paths like `../QNT_paper/` point to the
author's paper repository, which is not public; `ai_use/artifacts/` holds the plans referred to.

## v0.5.1

- **Experiments moved out.** `experiments/` and `hpc/` are now their own repository,
  [simQNT-experiments](https://github.com/noah-1019/simQNT-experiments), with their history. The
  three experiment files the tests use are copied to `test/helpers/`.
- **Estimator.** `estimate` runs L-BFGS from both the Fisher-weighted and the unweighted start and
  keeps the higher likelihood (`multistart = true`). This fixes the failure of the weighted start
  behind the 26 outliers of Exp 5; see
  `experiments/diagnose_outliers.jl` and `experiments/results/v0.5.1_audit/`.

## v0.5 (Track A of PLAN_v0.5)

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

## v0.4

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

### Results at v0.4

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

![Exp 0](https://github.com/noah-1019/simQNT-experiments/raw/main/experiments/results/exp0_mse_vs_criterion.png)

**Exp 1/2 — A-/D-optimality vs. network size.** `tr(F⁻¹)` and `det(F⁻¹)^(1/N)` of the
optimal design, per probe, vs. channel count `N`, for six topology families and both noise
models. Every line reaches the end of its grid (`N = 64–65`; path 31); the slowest
depolarizing design solve takes 93 s. Bit-flip (shield, closed form) grows as `N²` (A) and
`N` (D); depolarizing is 1.26× bit flip on the star at every `N`, 1.9–2.6× on trees and random
graphs at `N = 64`, and grows exponentially on the path (×1.76 per edge).

![Exp 1](https://github.com/noah-1019/simQNT-experiments/raw/main/experiments/results/exp1_a_optimality.png)
![Exp 2](https://github.com/noah-1019/simQNT-experiments/raw/main/experiments/results/exp2_d_optimality.png)

**Exp 3 — empirical MSE of the optimal designs vs. network size.** Empirical MSE (A) and
Wishart-corrected generalized variance (D) against the CRB of the same protocol, with 95%
Monte-Carlo intervals (`exp3_ratio_*`). Bit flip attains the CRB out to `N = 64` (ratio
0.92–1.09). Depolarizing networks with weakly identifiable edges are not yet asymptotic at
20,000 shots (A ratio 1.51 random sparse, 1.33 tree at `N = 64`), and on the depolarizing
path the CRB exceeds the parameter range itself for `N ≥ 23`.

![Exp 3 A](https://github.com/noah-1019/simQNT-experiments/raw/main/experiments/results/exp3_mse_A.png)
![Exp 3 D](https://github.com/noah-1019/simQNT-experiments/raw/main/experiments/results/exp3_mse_D.png)

**Exp 4 — probes required for fixed per-edge precision vs. network size.** The shot budget
for mean per-edge MSE `≤ (0.01)²`, CRB-predicted and empirically extrapolated (validated by
the slope ≈ −1 check). Fitted `log M` vs. `log N` slopes (`exp4_slopes.csv`) are 1.00–1.07 for
all six bit-flip lines and 0.94–1.06 for depolarizing star, dumbbell and random graphs —
`M_req ∝ N`, as the theory predicts for mean-per-edge precision — 1.25 for the depolarizing
tree, and exponential growth for the depolarizing path.

![Exp 4](https://github.com/noah-1019/simQNT-experiments/raw/main/experiments/results/exp4_probes_required.png)
![Exp 4 check](https://github.com/noah-1019/simQNT-experiments/raw/main/experiments/results/exp4_mse_vs_M_check.png)
