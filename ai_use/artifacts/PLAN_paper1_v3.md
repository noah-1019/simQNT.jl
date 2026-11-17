# Plan: paper 1 (version 3), plots, outlier diagnosis and new experiments

Written 17 Nov 2026 from `QNT_paper/papers/paper_1/version3/CLAUDE_CODE_PROMPT.md` ("the prompt"). You are the agent
implementing it. The prompt is the specification and wins on *what* to compute. This plan sets the order, the files, the
functions, the checks and the points where you stop. Read the prompt, `version3/STORY.md` (sections "Section IX",
"Sections VII-B and VII-C", "Section VIII-B ... PLAN") and the **Rules** of `experiments/README.md` before starting.

Paths below are relative to `simQNT.jl/` unless they start with `QNT_paper/` (= `../QNT_paper/`).

---

## 0. Decisions (proposed; Noah to confirm the ones marked ASK)

| # | Topic | Decision |
|---|---|---|
| D1 | Clipping floor at low noise (Part 2.2) | **Decided (Noah, 17 Nov).** `θfloor = 1e-3 / scale`, i.e. 1e-4 for `0.005-0.03` and 1e-5 for `0.0005-0.003`. It is the standard floor's fraction of the range's lower end (1e-3 = 0.02 × 0.05), so the standard run is the special case `scale = 1` and is unchanged. Added as a keyword with default `1e-3`. Both first-stage variants (D2) use it. |
| D2 | The isolated first stage at low noise | **Decided (Noah, 17 Nov): run both variants.** The prompt's isolated probe has n_i = 2. At θ ≈ 0.001, P(outcome 1) ≈ 2θ ≈ 0.002, and at f = 0.02 a channel of an N = 16 network gets about 25 runs, so almost every first-stage estimate is exactly 0 and is clipped to the floor; the result would then mostly measure the floor. The **long isolated** variant crosses each channel alone `n_iso = 2·scale` times (20 at `0.005-0.03`, 200 at `0.0005-0.003`). That puts the total log-shrinkage u = n·(−ln q) in about 0.2-1.2, close to the 0.2-1.8 of n = 2 in the standard range, so the first stage carries as much information per run as it does there. Both variants are run on the same draws and seeds and reported side by side, with the clip fraction of each. |
| D3 | Flat guess at low noise | A keyword `flat_θ` (default `0.175`), set to `0.175 / scale` (0.0175, 0.00175) by the runner. Never hard-coded. |
| D4 | Seeds for the low-noise two-stage run | The Exp 7b keys `hash((family, N, r, noise, rep, T, f, tag))` without the scale, so the three ranges share random numbers, as Exp 5 does. Same draws: `draw(family, N, r)`, θ divided by `scale`. |
| D5 | Where the depolarizing routing factor lives | Computed by `QNT_paper/verification/routing_decomposition.jl` (as the prompt says) into `QNT_paper/verification/outputs/routing_factor_depol_by_N.csv`. The figure stays in Julia/Makie (`plot_exp6.jl`, same style as every other figure) and reads that CSV. `plot_exp6.jl` still never solves anything. |
| D6 | Two-hour rule | The prompt's "stop and report if over about 2 hours" applies to this work. The v0.5 "no time cap" permission in memory was for v0.5 runs only. |
| D7 | Fig. exp7 single-column rebuild (prompt, optional) | **Decided (Noah, 17 Nov): do it**, and move the figure back into Section IX-A. Step 1.5. |
| D8 | Table tab:exp6 depolarizing column (prompt 2.1 step 5) | **Decided (Noah, 17 Nov): do it.** Step 2.5. `paper_numbers.jl` already has an uncommitted one-line edit by Noah (`_fam_title` → "Complete binary tree"). The table output depends on it, so commit it together with your change and say so in the commit message. |
| D9 | Estimator fix (Part 3.1) | No change to `src/` until Noah approves the diagnosis report (Phase 3 ends with a STOP). |

## 1. Ground rules for this plan

- **Dirty trees.** Both repos have uncommitted work that is not yours. Before Phase 1, save
  `git status --short` and `git diff --stat` of `simQNT.jl` and of `QNT_paper` to
  `experiments/results/diagnostics/start_state.txt`. In `simQNT.jl`, `ai_use/artifacts/PLAN_v0.5.md`,
  `experiments/paper_numbers.jl` and ten result PDFs are already modified. **Commit only files you changed, with
  `git add <path>`, never `git add -A`.** If a phase regenerates a PDF that was already dirty, say so in the commit
  message.
- **QNT_paper:** edit only the files named here, never commit, never touch `papers/proofs/`.
- **Results:** never overwrite a CSV. Every new computation writes a new file. Diagnostics go to
  `experiments/results/diagnostics/` (new directory).
- **Baseline tests:** run `julia --project -e 'using Pkg; Pkg.test()'` once at the start and record the pass count.
  Run it again after any change to `src/` or to a file a test includes (`experiments/two_stage.jl` is included by
  `test/test_two_stage.jl`).
- **Commits** on `main`, "Paper v3, phase N: ...", once tests pass. Never push, never rewrite history.
- **Words**: use the prompt's table (runs, edge of the range, Hadamard shielding, routing factor, flat guess,
  networks, entanglement) in every label, legend, caption and report line you write.

---

## Phase 1. Plot labels and the f = 1 point (prompt Part 1)

Plot code only. No simulation.

### 1.1 Edits

| File | Location | Change |
|---|---|---|
| `experiments/plot_scaling.jl` | `plot_exp4`, line ~363 | `L"Shots required $M_{\mathrm{req}}$"` → `L"Runs required $M_{\mathrm{req}}$"` |
| `experiments/plot_scaling.jl` | `plot_exp4` legend, line ~415 | `"Limited by box"` → `"Limited by the parameter range"` |
| `experiments/plot_scaling.jl` | Exp 4 check, line ~310 | `L"Shots $M$"` → `L"Runs $M$"` (figure not in the paper; fix for consistency) |
| `experiments/plot_exp10.jl` | line 20 | y label → `"Fraction of estimates on the edge"`; title → `"Estimates on the edge of the range"`; any other "shots" → "runs" |
| `experiments/plot_exp7.jl` | `plot_exp7b`, lines ~85-95 | Add the f = 1 point to the isolated (aqua) lines from `protocol == "uninformed_isolated"`, exactly as lines 80-81 do for `"uninformed"`: `push!(xs, 1.0)`, ratio from `_mse_stats`, with its error bar. |
| `experiments/plot_exp7.jl` | legend, line ~105 | `"Nominal design (θ = 0.175)"` → `"Flat guess (θ = 0.175)"` |
| `experiments/plot_exp7.jl` | header comment, line 6 | Say that f = 1 is plotted for both first stages. |

Note: the prompt calls the isolated lines "green"; in the code they are `COLOR_AQUA`. Keep the colour; just add the point.

### 1.2 Audit of the other paper figures

Grep each plotting function for the old words (shot, box, shield, bypass, Euler / shield, nominal, cell, ancilla,
plug-in) in strings only, not comments or column names:
`exp0_mse_vs_criterion` (`plot_exp0.jl`), `exp1_a_optimality` and `exp3_ratio_A` (`plot_scaling.jl`, `panel_grid`,
`plot_exp3_ratio`), `exp5_gain_vs_theta` (`plot_exp5.jl`, `plot_exp5_vs_theta`), `exp7_robustness` (`plot_exp7.jl`),
`exp9_constants` (`plot_exp9.jl`). Already found while planning: `plot_exp5_lowtheta`'s legend says
`"Bit flip (shield)"` / `"Depolarizing (Euler)"`. That figure (`exp5_gain_lowtheta`) is not in the paper, but fix it
to `"Bit flip (Hadamard shielding)"` / `"Depolarizing (Euler routing)"` for consistency and list it. Open each
regenerated PDF and read the labels; a grep can miss a string built at run time.

### 1.3 Regenerate and copy

1. Regenerate with `plot_all.jl` or by calling each `plot_*` function on its CSV (check how `plot_all.jl` writes the
   PDF next to the PNG through `save_paper_figure`).
2. Look at every regenerated PDF.
3. Copy `exp4_probes_required.pdf`, `exp10_budget.pdf`, `exp7b_two_stage.pdf` and any audited figure you changed to
   `QNT_paper/papers/paper_1/figures/` (same names). `exp6_shield_gain.pdf` waits for Phase 2.

### 1.4 Check the numbers, then edit the paper text

1. From `exp7b_two_stage.csv`, T = 20,000, compute MSE(`uninformed_isolated`) / MSE(`oracle`) per family and N, using
   the same aggregation as `plot_exp7b` (`_mse_stats`). Expected (prompt): dumbbell 1.34/1.42, path 1.42/1.39,
   random sparse 1.33/1.38, star 1.36/1.40, tree 1.40/1.42, so 1.33-1.42. Check they match the plotted points. If any
   differs, report it and do not edit the sentence.
2. `QNT_paper/papers/paper_1/version3/unknown.tex`: the sentence in "How much the first stage buys" and the two
   caption changes of `fig:exp7b`, word for word as in the prompt.
3. `version3/results/netsize.tex`: read the caption of the runs-required figure against the new labels. Report any
   mismatch (edit only if it is a label word from the table).

### 1.5 Fig. exp7 as a single-column, two-panel figure (D7)

**Plot** (`experiments/plot_exp7.jl`):

- Rename the current six-panel function to `plot_exp7_by_family`. It keeps writing a by-family figure, saved as
  `exp7_robustness_by_family.pdf`, which the paper does not use. It stays so that the per-family claims in the text
  can still be checked.
- New `plot_exp7(df; save_path)`. It draws two panels side by side, `Figure(size = (COLUMN_WIDTH, ~170))`.
  - Add `const COLUMN_WIDTH` to `plot_style.jl` next to `PAPER_WIDTH`. Get its value from the paper: put
    `\showthe\columnwidth` in a scratch build, or read the IEEEtran default (about 252 pt). Do not guess.
  - **(a) Common error.** x = δ, y = efficiency.
    - One line per noise model, in the `NOISE_STYLE` colour and marker.
    - Each point is the mean of `eta` over **all** rows (every network and draw) with that noise, `kind == "common"`
      and `param == δ`. This is exactly the `pt` function of `paper_numbers.jl` (line ~170), so the plotted points
      at δ = ±0.25 and ±0.5 are the `\robustEta*Delta*` macros.
    - A light band from the lowest to the highest of the 10 per-network means. The path under Euler routing should
      show up as the low edge.
    - The dotted guarantee line: the mean of `1 / bound` over the bit-flip shielded rows at each δ, averaged the
      same way as the points.
  - **(b) Independent error.** x = σ. Same lines and band. The point at σ = 0.5 must equal `\robustEta*SigmaHalf`.
  - Shared y axis from 0 to 1.03, with the y label only on (a). The panel titles are "(a) Common error" and
    "(b) Independent error".
  - One legend below both panels: "Bit flip", "Depolarizing", "Proposition 6 guarantee". Add "Range over networks"
    for the band only if the legend still fits.
- Update the file's header comment. Point `plot_all.jl` at both functions.

**Check:** print the plotted values at δ = ±0.25, ±0.5 and σ = 0.5 next to the macros in
`generated/numbers.tex`. They must agree at the printed precision. If they don't, stop and find out why. Do not
adjust the plot until they agree.

**Paper edits** (`QNT_paper/papers/paper_1/`):

1. `version3/appendix_tables.tex`:
   - Delete the `figure*` block of `fig:exp7` (lines ~122-128).
   - In the "A wrong design point" paragraph, keep "Fig.~\ref{fig:exp7} compares it with the measured loss". Change
     "In the last panel every channel has its own error" to "In Fig.~\ref{fig:exp7}(b) every channel has its own
     error".
   - In the appendix's opening sentence (line 3), remove "and Fig.~\ref{fig:exp7}" from the list, leaving the
     reference to Table~\ref{tab:wrong} as it is.
   - Update the comment above the paragraph (lines 115-116) to say the figure moved back to Section IX-A on this
     date.
2. `version3/unknown.tex`, Section IX-A:
   - Change "(Fig.~\ref{fig:exp7} in Appendix~\ref{app:tables})" to "(Fig.~\ref{fig:exp7})".
   - Insert a single-column `figure` with `[t]` placement, `\includegraphics[width=\columnwidth]{exp7_robustness.pdf}`,
     right after that paragraph, with this caption: "Efficiency at the true parameters of a design computed at the
     wrong ones, averaged over all networks and draws. (a) A common relative error, $\vec{\theta}(1+\delta)$. (b)
     Independent errors with log-standard deviation $\sigma$. Bit flip uses Hadamard shielding and depolarizing uses
     Euler routing. Bands: the lowest and highest average over the draws of one network. Dotted: the efficiency that
     Proposition~\ref{prop:wrong} guarantees for the bit-flip designs, averaged in the same way."
   - Keep `\label{fig:exp7}`.
3. Check the sentence "Under Euler routing the efficiencies are similar, except on the path, where a wrong design
   point costs more" (appendix). Check it against the by-family figure. It no longer has a figure in the paper.
   Report this so Noah can decide whether it needs a pointer or a number. Do not reword it.

Copy `exp7_robustness.pdf` to `figures/`. In Phase 5, look at Section IX's pages for the float placement. The
figure should land on the same or the next page as its first reference.

**Commit** (simQNT only): "Paper v3, phase 1: figure labels, the isolated f = 1 point, single-column Fig. exp7".

---

## Phase 2. Depolarizing routing factor at every N; rebuilt Fig. exp6 (prompt 2.1)

### 2.1 The CSV

Extend `QNT_paper/verification/routing_decomposition.jl` with a part 4 (keep parts 1-3 unchanged):

- For every Depolarizing / EulerTrail / A row of `experiments/results/scaling.csv` whose status is good (use the same
  status set as `_GOOD_STATUS` in `plot_scaling.jl`): `edges, terminals, θ = draw(family, N, r)`,
  `A_free = closed_form_design(shrink.(Ref(Depolarizing()), θ); criterion = :A).value / fisher_scale(Depolarizing())`,
  `A_dep = row.value`, `ratio = A_dep / A_free`.
- Write `QNT_paper/verification/outputs/routing_factor_depol_by_N.csv` with columns
  `family, N, r, status, A_dep, A_free, ratio`. Rows with a timeout or failure are written with `status` and NaN
  values, never dropped silently.
- Part 3 of the script already asserts `ratio >= 1` on every row; keep that and print the count.

**Check (stop and report on a mismatch).** Reproduce the macros exactly as `paper_numbers.jl` lines 64-80 do: at
`N = maximum(N of the BitFlip A rows)` for the family, over the draws r where *both* the bit-flip and the depolarizing
rows exist, `mean(A_dep) / mean(A_free)`. Compare with `\routingFactor*` in `QNT_paper/papers/paper_1/generated/numbers.tex`
at the printed precision: star 1.01, dumbbell 1.02, random dense 1.48, random sparse 1.96, tree 2.07, path 3.5e5.
Print the comparison into `QNT_paper/verification/outputs/routing_decomposition.txt` (append a section).

### 2.2 The figure

Rewrite `plot_exp6(euler, shield, depol)` in `experiments/plot_exp6.jl`:

- Same 2×3 grid, `FAMILIES` order, `_xaxis`, log y, `outer_labels!`, dashed `hlines!` at 1 in `COLOR_REF`.
- Bit flip: `exp6_pairs` as now (`value_e / value_s`), colour `COLOR_BITFLIP`, marker as in `NOISE_STYLE`.
- Depolarizing: `ratio` from the new CSV, grouped by N, colour and marker of the Depolarizing entry of `NOISE_STYLE`.
- Mean over draws, ±1 s.d. band (`_band_lo`), hollow markers where fewer than half the draws solved, for both lines.
- Remove the simulated-MSE line, its legend entry and the `mse_gain` column use (drop `max_boundary` if unused).
- y label `"Routing factor"`. Legend: `"Bit flip"`, `"Depolarizing"`, `"Ratio of 1"` (use `noise_legend_entry`).
- Keep the decimal-tick branch for narrow ranges; check it still triggers sensibly with two lines on the star.
- Update the docstring and the header comment.
- `plot_all.jl`: pass the depolarizing DataFrame from
  `joinpath(@__DIR__, "..", "..", "QNT_paper", "verification", "outputs", "routing_factor_depol_by_N.csv")`; if the file
  is missing, warn and plot bit flip only.

Regenerate, look at it, copy `exp6_shield_gain.pdf` to `QNT_paper/papers/paper_1/figures/`.

### 2.3 The "same pattern" check

Print a table (family × N: mean bit-flip factor, mean depolarizing factor) into the report. The claim in
`version3/results/routing.tex` is: flat on the star and the dumbbell, growing with N on the tree and the random graphs,
exponential on the path. Judge each family from the table (for the path, say whether log(factor) is close to linear in
N). Also check the paragraph's last sentence ("These factors are larger than for depolarizing networks of the same
topology") at every N. **If either claim fails, report it; do not reword.**

### 2.4 Paper edits (`version3/results/routing.tex`)

1. Replace the caption of `fig:exp6` with the prompt's text, word for word.
2. After "...and \routingFactorPath{} on the path." add "(Fig.~\ref{fig:exp6})".
3. Remove or update the comment block at the top of the file (lines 1-5) that says Fig. exp6 is kept as it was.

### 2.5 Depolarizing column in Table tab:exp6 (D8)

`experiments/paper_numbers.jl`, the "Exp 6" block of `table_bodies` (around line 293):

- Keep the rows as they are: per family, the mid N and the largest N of the bit-flip Euler rows (`pick`).
- For each row, add the depolarizing routing factor at the same (family, N): over the draws r whose Depolarizing /
  EulerTrail / A row in `scaling.csv` has a good status (`d` is already that DataFrame), `mean(A_dep) / mean(A_free)`,
  with `A_free = closed_form_design(shrink.(Ref(Depolarizing()), θ); criterion = :A).value / fisher_scale(Depolarizing())`
  and `θ` from `draw(f, N, r)`. This is the ratio of means, the same definition as the `\routingFactor*` macros (lines
  64-80) and the bit-flip column. Compute it inside `paper_numbers.jl`; do not read the QNT_paper CSV from here.
- Row format: `Family & N & bit-flip factor & bit-flip draws & depolarizing factor & depolarizing draws \\`. If no
  depolarizing draw solved at that N, write `--` and `0`. Never interpolate.
- **Check:** each depolarizing value must equal the ratio of means of the same draws in
  `routing_factor_depol_by_N.csv` (Step 2.1) to the printed precision. At the largest N it must also equal the
  `\routingFactor*` macro, unless the draw sets differ (the macro also requires the bit-flip shielded row); if they
  differ, report both numbers and the draw counts.

`QNT_paper/papers/paper_1/version3/appendix_tables.tex`, table `tab:exp6` (lines 157-168):

- `\begin{tabular}{@{}lccccc@{}}`, two header rows:
  `Family & $N$ & \multicolumn{2}{c}{Bit flip} & \multicolumn{2}{c}{Depolarizing} \\`, `\cmidrule(lr){3-4}\cmidrule(lr){5-6}`,
  `& & Factor & Draws & Factor & Draws \\`.
- Caption: "Routing factor: the A value under Euler routing divided by the A value if every probe were feasible (ratio
  of means over the draws that solved). Bit flip: divided by the A value with Hadamard shielding. Depolarizing: divided
  by the closed form at the depolarizing $q$, eq.~\eqref{eq:factors}." Check that `eq:factors` is the right label in
  `routing.tex` before using it.
- The text in `routing.tex` that cites `tab:exp6` ("with values in Table~\ref{tab:exp6}") stays as it is.

Copy the new `table_exp6.tex` into `generated/` in Phase 5 (diff first; the only expected changes are the new columns).

**Commit** (simQNT: `plot_exp6.jl`, `plot_all.jl`, `paper_numbers.jl`, the PDF/PNG): "Paper v3, phase 2: routing
factor figure and table, both noise models".

---

## Phase 3. Diagnose the 26 outliers (prompt 3.1, 3.2). Ends with a STOP.

No change to `src/`, no grid rerun. Everything goes in one new script, `experiments/diagnose_outliers.jl`, which
writes to `experiments/results/diagnostics/`. Work on one cell at a time, in this order:
`(:tree, 2, 10, scale 10)`, `(:random_sparse, 12, 9, scale 10)`, `(:dumbbell, 17, 7, scale 100)`, all Depolarizing.

### 3.1 Reproduce the Exp 5 row exactly (gate for everything else)

Rebuild as `_exp5_cell` does (`run_exp5.jl`): `draw(family, N, r; grid = N_GRID[family])`, `θ = θ0 ./ scale`,
`net = network(edges, terminals, θ, Depolarizing())`, `design = _solve(net, :A)`, `pruned = prune(design)`,
`X, counts = protocol_matrix(pruned, 20_000)`, `rng = sim_rng(family, N, r, Depolarizing(), :optimal)`, then the loop
of `mse()` in `common.jl` (R = 30, `simulate` then `estimate`, same rng, same order).

Checks against the CSV row of `results/exp5_gain.csv`: `support_size`, `crb_a` (relative 1e-8), `mse_total` (exact,
since everything is seeded), `boundary_frac`. **If the design does not reproduce** (column generation with
`optimal_inaccurate` may not be deterministic), record the difference, continue with the rebuilt design, and say so in
the report: the diagnosis is then of a design like the outlier, not the outlier itself.

### 3.2 Per-repetition record (hypotheses 1 and 2)

To see inside the optimizer without changing `src/`, copy the body of `estimate` (`src/estimate.jl`) into a local
`estimate_traced(net, X, shots, zeros; θ0 = nothing, opts...)` that returns θ̂, the Optim result, the WLS start, and
`Optim.converged`, `Optim.iterations`, the gradient norm at θ̂ and the number of channels on the edge. First assert
that with default arguments it returns exactly `estimate(...)` on every repetition.

Write `diagnostics/outliers_reps.csv`, one row per (cell, rep): squared error, share of the cell's total squared error,
`L(θ̂)`, `L(θ_true)` (`simQNT.loglikelihood`), `ΔL = L(θ̂) - L(θ_true)`, the convergence fields, the worst channel and
its θ̂ and θ, and θ̂ as a string.

Reading: a bad repetition (one that dominates the sum) with `ΔL < 0` means the optimizer stopped at a worse point
than the truth (hypothesis 1). `ΔL >= 0` means the MLE itself is far off (hypothesis 2).

### 3.3 Restarts (hypotheses 1 and 2)

For each bad repetition (say, the ones that together make 90% of the squared error), maximize again from: θ_true; the
WLS start; the unweighted start (`init = :unweighted`); 20 uniform random starts in `(0, θmax)`, seeded by a hash of
(cell, rep, :restart, k); and once with tighter options (`iterations = 10_000`, `g_tol = 1e-14`). Also once in
log-shrinkage coordinates if it is quick to write (`ℓ = -log q`, box `[0, ℓmax]`), since θ-coordinates are badly
scaled when θ ~ 1e-3. Write `diagnostics/outliers_restarts.csv`: start, final θ, final L, squared error.

Reading: if some start reaches a much higher L near θ_true → hypothesis 1, and the fix is a multi-start or a
re-parametrization. If every start ends at the same far point with L ≥ L(θ_true) → hypothesis 2. For hypothesis 2, also
write a one-dimensional profile of L along the worst channel (others re-optimized, or held at θ̂ if that is too slow) to
`diagnostics/outliers_profile.csv`, and list which probes cross that channel and their Q(n) at the truth.

### 3.4 Simulator (hypothesis 4)

- Pool the 30 repetitions: for each row k of X, compare the observed zeros with `counts[k] · (1 + Q_k)/2` at θ_true;
  z-score per row, and the count of rows with `|z| > 4.5` (the repo convention).
- For the longest probe of each cell, simulate 10^6 runs with `PauliFrameBackend()` and 10^4 with the register backend
  and compare with (1 + Q)/2.
- Write `diagnostics/outliers_probe_freq.csv`.

### 3.5 Bound (hypothesis 3)

Compute F in BigFloat (precision 256) from the formula, independently of `a_crb`:
`F = Σ_k counts_k · Q_k² / (1 - Q_k²) · g_k g_kᵀ`, with `g_kμ = X_kμ · dshrink(θ_μ) / shrink(θ_μ)` and
`Q_k = Π_μ shrink(θ_μ)^X_kμ`. Then `tr(F⁻¹)`. First check on one Exp 5 row with a normal ratio that this matches
`a_crb` in units; if it does not, find the unit difference before going on. Record `a_crb`, the BigFloat value, their
relative difference and `cond(F)`. A bound that is too small (an ill-conditioned F inverted in Float64) would explain a
large measured/bound ratio by itself. Write `diagnostics/outliers_bound.csv`.

### 3.6 Budget (all hypotheses)

On the tree cell only (two channels, cheap): M = 2×10⁴, 2×10⁵, 2×10⁶, with R = 200 repetitions, seed
`hash((:tree, 2, 10, :Depolarizing, M, :budget))`. Record MSE/bound with its standard error, the median squared
error over the bound, and the fraction of repetitions whose squared error exceeds 100× the bound. Time M = 2×10⁶ for
one repetition first. Write `diagnostics/outliers_budget.csv`.

### 3.7 Spread to the other 23 (only if the first three agree)

If the three cells give the same cause and Steps 3.1-3.2 take under a minute per cell, run Steps 3.1 and 3.2 on all 26
(the list in the prompt's appendix) and tabulate how many bad repetitions are hypothesis 1 versus 2. Also run Steps
3.1-3.2 on 20 random *non*-outlier optimal depolarizing designs from the same ranges, to see whether the same
behaviour hides there at a smaller size.

### 3.8 Smaller checks (prompt 3.2)

- From `exp5_gain.csv`, list `boundary_frac` for the 26: how many are exactly 0, how many in (0, 1%], and the one
  above 1% (expected path N = 23, r = 7, 0.0145). The paper's "not on the edge" is wrong for the ones with nonzero
  values; report the counts for Noah's wording.
- Only if 3.2-3.3 show an optimizer problem: run 3.1-3.3 on the bit-flip Euler tree N = 64 and path N = 7 cells of
  `routing_mse_check.py` (seeds as `run_scaling.jl` uses for its `mse` call; read them from the code) and report
  whether the 1.68× and 1.79× excesses shrink when the repetitions are re-maximized.

### 3.9 STOP and report

Report per cell: reproduction check, the per-repetition table (the bad repetitions only), ΔL, restart outcome,
simulator z-scores, BigFloat bound vs `a_crb` and `cond(F)`, budget dependence. Then one paragraph: the cause, the
evidence, and the proposed fix (hypothesis 1 or 3) or the proposed text (hypothesis 2). **Wait for Noah.**

**Commit** the diagnosis script and its CSVs: "Paper v3, phase 3: outlier diagnosis (no src change)".

---

## Phase 4. Two-stage protocol at low noise (prompt 2.2)

Can run in the background while you do Phase 3, once its `--quick` check passes.

### 4.1 Code changes (`experiments/`, defaults keep the old behaviour)

- `two_stage.jl`, `two_stage_run`: new keyword `θfloor::Real = 1e-3`; replace `clamp.(raw, 1e-3, tmax - 1e-3)` with
  `clamp.(raw, θfloor, tmax - 1e-3)`. Update the header comment and docstring.
- `two_stage.jl`, `seed_protocol`: new keyword `n_iso::Integer = 2`, used only for `kind = :isolated`:
  `X = n_iso .* I(N)`. Must be even and ≥ 2 (`ArgumentError` otherwise): an isolated probe goes out and back over the
  channel, so its count is even. Pass `n_iso` through `uninformed_run` and `two_stage_run`.
- `run_exp7.jl`, `_exp7b_rep`: new keywords `baselines::Bool = !iso` (emit the oracle and flat-guess rows also for the
  isolated variant), `θfloor = 1e-3` and `n_iso = 2`, passed through; the protocol suffix is `"_isolated"` for
  `n_iso == 2` and `"_isolated_long"` otherwise. Within one (cell, draw, rep), run the oracle and flat-guess rows only
  once, not once per variant. Extra columns only in the new run (see 4.3).
- New `run_exp7c(; cells = EXP7_CELLS, scales = (10, 100), variants = (:isolated, :isolated_long), R_θ = 10, reps = 30,
  T = 20_000, fs = TS_FRACTIONS, path)` in `run_exp7.jl` (or `run_exp7c.jl` that includes it): bit flip,
  `HadamardShield` routing, `first_stage = :isolated` with `n_iso = 2` and `n_iso = 2·scale`, `θ = θ0 ./ scale` from
  `draw(family, N, r)`, `oracle = prune(design_at(net, θ))`, `flat = prune(design_at(net, fill(0.175 / scale, N)))`,
  `θfloor = 1e-3 / scale`. The rng keys of the long variant add the tag `:long` (e.g. `Symbol(:stage1, :long)`), so
  the two variants are independent of each other. Command line:
  `run_exp7.jl exp7c family N scale [r_max rep_max]` writing `results/hpc/exp7c_<family>_<N>_<scale>.csv`, and
  `exp7c --merge` writing `results/exp7c_two_stage_lowtheta.csv` (de-duplicate on the key as `merge_exp7b` does).
  Check how `network(...)` picks the routing for bit flip in Exp 7b and build the same.

### 4.2 Tests first (`test/test_two_stage.jl`)

- With `θdesign` forced to `fill(5e-4, N)` and `θfloor = 1e-5`, the design point is not clipped (`clip_events == 0`,
  `θdesign == 5e-4`); with the default floor it is clipped to 1e-3.
- `seed_protocol(net, T; kind = :isolated, n_iso = 20)` returns `20 .* I(N)`; `n_iso = 3` and `n_iso = 0` throw.
- With `n_iso = 20`, f = 1 reproduces `uninformed_run(...; n_iso = 20)` on the same seed (as the existing n = 2 test).
- Statistical check of the reason for the variant, from the formula and not the code: on a shielded star with
  θ = 0.001 on every channel, 25 runs per channel, the fraction of first-stage estimates equal to 0 is about
  `((1 + Q)/2)^25` with Q = (1 − 2θ)^n: ≈ 0.95 at n = 2 and ≈ 0.61 at n = 20 (a shrinking zero-fraction with n is
  the point). Test with a tolerance from the binomial standard error (|z| < 4.5).
- Default arguments: the existing tests still pass unchanged.
- Run the file, then the full suite.

**Regression check on real values:** rerun one standard-range Exp 7b cell (shield, isolated, one draw, two reps) with
the refactored code and compare with the rows in `exp7b_two_stage.csv` bit for bit. Save the comparison to
`results/validation_v05/exp7c_regression.csv`.

### 4.3 CSV

Same columns as `exp7b_two_stage.csv` plus `theta_range`, `scale`, `flat_theta`, `theta_floor`, `n_iso` (NaN or 0 for
the oracle and flat-guess rows). Protocols: `oracle`, `nominal` (the flat guess; the name is kept so the Exp 7b
analysis code applies), `uninformed_isolated`, `two_stage_isolated` (n = 2), `uninformed_isolated_long`,
`two_stage_isolated_long` (n = 2·scale). The CSV key adds `scale`. Never append to `exp7b_two_stage.csv`.

### 4.4 Quick run and timing

1. `--quick`: one cell (`:star, 16`), one draw, 3 reps, both scales, both variants.
2. Report from it the fraction of first-stage channel estimates that were clipped (`clip_events / N`), per f, scale
   and variant. This is a reported number, not a stop: Noah has chosen to run both variants. Stop only if the long
   variant also clips more than 20% at f ≥ 0.1, since that would mean the reason for the variant does not hold.
3. Time one full (cell, scale) line: 10 draws × 30 reps, both variants. Estimate the total for 10 cells × 2 scales.
   Expectation from Exp 7b: the isolated two-stage run averaged 0.016 s, so about 12 protocol runs × 6,000 (cell,
   draw, rep, scale) ≈ tens of minutes. Low noise and the longer probes may slow the MLE; measure it. **If the estimate
   is over 2 hours, stop and report (D6).**
4. Full run: one process per (cell, scale) line in parallel, `nice`, single-threaded BLAS (as for v0.5). Merge.

### 4.5 Analysis

A small read-only script `experiments/summarize_exp7c.jl` writing `results/exp7c_summary.csv`: per family, N, range,
f and variant, the MSE / oracle MSE with standard error (the same `_mse_stats` aggregation as `plot_exp7b`) for
the two-stage protocol, `nominal` and the uninformed (f = 1) run, and the fraction of clipped channels. Put the
standard-range numbers from `exp7b_two_stage.csv` (T = 20,000) next to them. Answer in plain words, for each variant:
is the two-stage protocol's gain over the flat guess at f = 0.1 larger than in the standard range (two-stage
1.02-1.3×, flat guess 1.31-1.41×)? Say which variant is better and by how much, and whether the n = 2 variant's
result is driven by clipping (compare its MSE with its clip fraction). If the gain is not larger, that is the finding.
No paper edit.

**Commit**: "Paper v3, phase 4: two-stage protocol at low noise (Exp 7c)".

---

## Phase 5. Bring results into the paper and rebuild (prompt Part 4)

1. `julia --project=experiments experiments/paper_numbers.jl`. Diff `experiments/results/paper/` against
   `QNT_paper/papers/paper_1/generated/` file by file. `table_exp4.tex`, `table_exp6.tex` and `table_exp12.tex` have
   uncommitted edits in QNT_paper (probably the "Complete binary tree" name, which `paper_numbers.jl` now writes
   itself); read those diffs first. Copy only what this work changed, and list every number that differs, old → new.
   Nothing in Phases 1-4 should change a number, so any difference is itself something to report.
2. Copy the regenerated PDFs (if not already copied).
3. `cd QNT_paper/papers/paper_1 && latexmk -g -pdf main_v3.tex`. Grep the log for undefined references and
   citations. Open every page with a changed figure (exp4, exp6, exp7b, exp10, any audited figure) and the two edited
   paragraphs.
4. Add a dated entry (17 Nov or the actual date) to `version3/STORY.md`: what was done, files changed in both repos,
   what is still open (outlier fix awaiting approval, the low-noise result for Noah's text, the Euler-path sentence
   of Step 1.5). Mention that Fig. exp7 moved back to Section IX-A as a single-column figure.
   Mention the Table tab:exp6 change (depolarizing column, new caption).
5. Do not commit in QNT_paper.

---

## Phase F. Only if Noah approves an estimator fix

1. Tests first in `test/test_estimate.jl`: a reproduction of one bad repetition from Phase 3 (stored as a fixture in
   `test/fixtures/`: X, shots, zeros, θ_true) where the current `estimate` returns the far point and the fixed one
   reaches the higher likelihood; plus the existing tests unchanged. Expected values come from the Phase 3 restarts,
   not from the new code.
2. Implement the approved fix in `src/estimate.jl` (e.g. a multi-start or log-shrinkage coordinates), with a keyword
   whose default is the agreed behaviour. Full test suite. `Project.toml` → `0.5.1`.
3. New script `experiments/run_exp5_remse.jl`: for every optimal and naive design in the two lower depolarizing
   ranges of Exp 5, rebuild the design as in 3.1, check `crb_a` against the old row (flag mismatches, do not drop
   them), rerun `mse` with the same `sim_rng` seeds, and write `results/exp5_gain_remse.csv`. Keep `exp5_gain.csv`.
   Time one line first; the original low-noise Euler arm took over two hours, so stop and report the estimate (D6).
4. Rerun `QNT_paper/verification/plot_bound_scatter.py`, `gain_measured_mse_depol.py` and `gain_measured_mse.py` on
   the new CSV (they may need a path argument; do not overwrite their old outputs, write `*_remse.txt`).
5. Report every changed paper number, old → new: the "11,434 pairs / median 1.008 / 93% within 2 s.e. / 26 outliers"
   paragraph of `bound_check.tex` and the measured ratios in `depol.tex`. Do not edit the paper text.

---

## Report to Noah (format from the prompt)

Short, plain language:
1. What was regenerated, and every label changed (old → new).
2. The routing-factor check against the six macros; whether the "same pattern" sentence and the "larger than for
   depolarizing" sentence hold.
3. The outlier diagnosis: cause, evidence (likelihoods, restarts, simulator, bound, budget), proposed fix or text,
   **waiting for approval**. The `boundary_frac` counts for the "not on the edge" wording.
4. The low-noise two-stage result for both first-stage variants, with clip fractions, or the runtime stop.
5. Every paper number that changed, old → new.
6. What is still open, including the unanswered ASK items.
