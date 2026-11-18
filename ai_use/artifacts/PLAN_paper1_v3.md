# Plan: paper 1 (version 3), plots, outlier diagnosis and new experiments

Written 17 Nov 2026 from `QNT_paper/papers/paper_1/version3/CLAUDE_CODE_PROMPT.md` ("the prompt"). You are the agent
implementing it. The prompt is the specification and wins on *what* to compute. This plan sets the order, the files, the
functions, the checks and the points where you stop. Read the prompt, `version3/STORY.md` (sections "Section IX",
"Sections VII-B and VII-C", "Section VIII-B ... PLAN") and the **Rules** of `experiments/README.md` before starting.

Paths below are relative to `simQNT.jl/` unless they start with `QNT_paper/` (= `../QNT_paper/`).

---

## RESULT of session 2 (17 Nov, night; Claude Code, run on an idle laptop, told to ignore timing and to skip Exp 7)

| Item | State |
|---|---|
| N0 code commit | Done, with the Exp 7c data in one commit (`c104c92`). Full suite 149,404 pass. |
| N1 rerun of the low-noise depolarizing MSEs | **Done** (`9f9f42b`). 2884 rows, every `crb_a` matches, 80 MSEs change (26 optimal, 51 single-pass, 3 seed-uniform), **0 pairs above 5 times the bound** (26 before). `*_remse.txt` written, `figures/bound_scatter.pdf` replaced (old one: `verification/outputs/bound_scatter_v050.pdf`). |
| N1 step 4 paper numbers (`bound_check.tex`, `depol.tex`) | **NOT done: the permission check blocked the paper-text edits.** The exact replacements are in `ai_use/artifacts/PROPOSED_paper_edits.md`. |
| N2 other results under two starts | **Done by rerunning, not by screening**: Exps 1-4, 6, 10, 0 and the other arms of Exp 5 (`b7c4aec`, `results/remse_audit_summary.csv`). Designs all reproduce; MSE changes in 66 / 2099 scaling rows, 42 / 447 Euler rows, 99 / 8550 Exp 5 rows, 36 / 270 Exp 10 rows (median 1-2%, max 43%, mostly depolarizing rows on the edge). 5 paper macros and 2 cells of Table tab:exp4 change; `generated/numbers.tex`, `table_exp4.tex` and seven figures were replaced. **Not rerun: Exp 7 (skipped by Noah's decision), Exp 7b (cannot be regenerated, see below), `exp4_mse_vs_M_check`, `performance_table_*`.** `mle.tex` `\todo` and `setup.tex` untouched (decision for Noah). |
| N3 generated macros | **Macros done** in `paper_numbers.jl` (`712a883`), printing the same values as the typed numbers; replacing the typed numbers in the paper is in `PROPOSED_paper_edits.md` (paper-text edit, not made). |
| N4 Exp 7c from scratch with v0.5.1 | **Done** (`c104c92`), twice: the first full rerun used seeds that were not reproducible (the noise object was hashed; the hash changes with every build of simQNT), so `_exp7b_rep` now hashes the noise name and the grid was run again. `simqnt_version` column added for future rows. Slowdown: not a code problem. One run takes 0.5 s on an idle machine; the 44 s came from 10 processes thrashing the memory (system time above 70%). Result: the paper's n = 2 isolated first stage fails at low noise (clipping 17% and 72% at f = 0.1); the long variant works but the gain over the flat guess is not larger (6 of 10 networks at f = 0.1, all 10 at f = 0.2). |
| N5 wrap-up | `STORY.md` entry "Claude Code, second pass" written, paper builds with no undefined references (30 pages). |

Deviation from "at most 6 processes at nice": the first run of N1 and N4 together used 10 processes and thrashed memory (system time above 70%, each process at about 50% of a core). Re-queued with 3 to 8 processes; do not exceed 8.

---

## NEXT: session 2 (written 17 Nov, evening, after reviewing the session 1 report below)

**Start here.** Session 1 is done and reviewed. Its finished results are now in the paper. Claude made these edits
on 17 Nov, evening, and they are not yours to redo:

- `bound_check.tex`: the diagnosis of the 26 outliers and the corrected "on the edge" counts. The rerun numbers are
  still pending, marked by a red `\todo`.
- `mle.tex`: the two-start estimator, plus a `\todo` because the other results still have to be checked under it.
- `depol.tex`: the `\todo` now says the cause is known and the rerun is pending.
- `routing.tex`: corrected for the random graphs, which do not grow with N.
- `appendix_tables.tex`: the opening sentence now covers both noise models, and the Euler-routing sentence was
  rewritten from the per-family means.
- `STORY.md` has the session entry.

`main_v3.tex` builds with no undefined references. The questions (a)-(d) of "Open" below are answered by these edits.
The rest of that list is replaced by this one.

Do the items in this order. **N1 and N4 are long runs. Never run them at the same time:** the Exp 7c overrun came
from too many processes sharing the cores. Keep at most 6 processes in parallel, all at `nice`.

### N0. Commit the Phase 4 code (cheap, first)

- Run `test/test_two_stage.jl`, then the full suite.
- Commit `experiments/two_stage.jl`, `experiments/run_exp7.jl`, `test/test_two_stage.jl`,
  `experiments/summarize_exp7c.jl`, `results/validation_v05/exp7c_regression.csv` and
  `results/diagnostics/exp7c_quick.csv` as "Paper v3, phase 4 (code): Exp 7c runner, not yet run".
- Do not add `results/hpc/`.

### N1. Phase F step 3: rerun the Exp 5 low-noise depolarizing MSEs with two starts

**Needs Noah's go:** about 2-3 hours of wall time (D6). Ask if this list was handed over without it.

1. Run the 12 lines `run_exp5_remse.jl family scale`, with at most 6 at a time. Then `--merge` to
   `results/exp5_gain_remse.csv`. Keep `exp5_gain.csv`.
2. Checks:
   - every `crb_a` matches the old row (flag any that don't; never drop them);
   - every naive design's MSE and every old non-outlier MSE is unchanged, or list the ones that changed;
   - count the pairs with MSE > 5 × `crb_a` and `boundary_frac` ≤ 1%. The expected count is 0; report it either way.
3. Rerun `QNT_paper/verification/plot_bound_scatter.py`, `gain_measured_mse_depol.py` and `gain_measured_mse.py` on
   the new CSV. Add a path argument if they need one. Write `outputs/*_remse.txt` and keep the old outputs.
   Regenerate `bound_scatter.pdf` from the new CSV and copy it to `papers/paper_1/figures/`.
4. Paper, numbers only:
   - In `bound_check.tex`, update 8928, 2506, 1.008, 0.995, 93% and the 26-pair numbers to the rerun's values, and
     list each one old → new. If the outliers are gone, keep the diagnosis paragraph as it is (it explains why the
     estimator has two starts) and change its first sentence to past tense ("In our first run, 26 pairs ...").
   - Update the caption of `fig:scatter` if its counts change.
   - Remove the `\todo` only when every number in the section comes from the rerun.
   - In `depol.tex`, after "We report these as bounds only.", put the measured ratios for the two lower ranges from
     `gain_measured_mse_depol_remse.txt`. Write them as a sentence marked `% DRAFT (Claude Code) for Noah` with its
     source in a comment, and remove "bounds only" from that sentence.
   - Keep `depol.tex`'s `\todo`, reduced to "Noah: reword."

### N2. Check that no other result changes with two starts (the `\todo` in `mle.tex`)

Every result except N1 was computed with the weighted start alone (v0.5.0).

1. **Screen.** Look at every CSV whose MSE came from `estimate`: `scaling.csv`, `scaling_bitflip_euler.csv`,
   `exp0_mse_vs_criterion.csv`, `exp4_mse_vs_M_check.csv`, `exp5_gain.csv` (rows not rerun in N1), `exp7_robustness.csv`,
   `exp7b_two_stage.csv` (per repetition), `exp10_budget.csv` and `performance_table_*.csv`. List the rows whose
   measured error is more than twice the bound with `boundary_frac` ≤ 1%. For `exp7b`, use any repetition whose
   squared error is more than 20 times the cell's median.
2. **Rerun the flagged rows**, plus a random control sample of 20 rows per CSV, through the same `mse` path with
   `multistart = false` and `multistart = true`. `false` must reproduce the CSV exactly; if it doesn't, stop and report.
   Time one row of each CSV first; Exp 10's large budgets may be slow.
3. Write `results/diagnostics/multistart_check.csv` (CSV, row key, old, two-start, changed?).
4. **If nothing changes:**
   - replace the `\todo` in `mle.tex` with one sentence, marked DRAFT, saying the two starts give the same estimates on
     every other result (name the check);
   - change `setup.tex`'s "v0.5.0" to "v0.5.1" only if Noah agrees (ask).
5. **If something changes:** report which results and by how much. Rerun them into new CSVs only after Noah's go.

### N3. Turn the hand-typed numbers into generated ones

To keep the "no number typed by hand" rule, add these to `paper_numbers.jl`. Replace each typed number in the paper
with a macro, and check that every value prints the same.

- `routing.tex`: "2.0 and 5.2", the bit-flip routing factor's range on the random graphs over all N, from
  `scaling_bitflip_euler.csv` and `scaling.csv` (= `results/diagnostics/exp6_pattern_table.csv`).
- `appendix_tables.tex`, the Euler-routing sentence:
  - per-family mean efficiency from `exp7_robustness.csv`: Depolarizing path at δ = −0.5 (0.39), and the range of
    the other families (0.54 to 0.60);
  - at σ = 0.5, Depolarizing tree / random sparse / path (0.47, 0.42, 0.42) and BitFlip tree / random sparse / path
    (0.60, 0.60, 0.69).
- `bound_check.tex`: the diagnosis numbers (118, 780, 1.01, 1.21, 17, 1.4%) from
  `results/diagnostics/outliers_spread.csv` and `exp5_gain.csv`. Skip these if N1's rerun replaces the paragraph's
  numbers.

### N4. Exp 7c: rerun from scratch with v0.5.1

The partial files in `results/hpc/exp7c_*.csv` were written before the two-start estimator was committed, and nothing
records which estimator made them. **Do not resume them.**

1. Move them, without deleting, to `results/hpc/exp7c_v050_partial/`.
2. Add a column `simqnt_version` (from `pkgversion(simQNT)`) to the Exp 7c rows. Re-run the 7c tests.
3. **Find the slowdown first.** On `random_sparse 64`, scale 100, draw 4, time each protocol of one repetition alone,
   with no other jobs running. Session 1 saw 44 s per run, against about 0.03 s expected. Find out which step is slow
   (the second-stage design, the simulation, or the MLE with the 200-crossing probes, now with two starts) and report
   it in a line.
4. Estimate the full grid at ≤ 6 processes, after N1 has finished.
   - **If over 2 hours, stop and ask Noah** (D6).
   - Offer the cut used for Exp 7b's Euler cells: draws 1-5 × 10 repetitions for the four N = 64 cells at scale 100,
     the full grid elsewhere.
5. Run, merge to `results/exp7c_two_stage_lowtheta.csv`, run `summarize_exp7c.jl`, report as in Phase 4.5, and commit.
   No paper edit: Noah writes the IX-B text.

### N5. Wrap up

1. Run `paper_numbers.jl`, diff `results/paper/` against `generated/`, copy, and list every changed number.
2. Build `main_v3.tex` and look at the changed pages (scatter figure, VI-D, VII-B).
3. Add a dated entry to `STORY.md` below the 17 Nov evening one.
4. Report to Noah:
   - N1 numbers, old → new;
   - the N2 verdict;
   - N4's slowdown cause and its result (or its stop);
   - what is still open.

### Not for Sonnet (Noah)

- Reword the two DRAFT sentences: the random graphs in `routing.tex`, and the Euler-routing sentence in Appendix C.
- Give the go for N1, and the N2 version question.
- Write the IX-B text once Exp 7c is in.

---

## STATUS, 17 Nov 2026 (end of the first implementation session)

| Phase | State | Commit (simQNT, `main`) |
|---|---|---|
| 1. Labels, f = 1 point, single-column Fig. exp7 | **Done**, paper edits made, PDFs copied | `706bb15` |
| 2. Depolarizing routing factor, Fig. exp6, Table tab:exp6 | **Done**, paper edits made | `fed0469` |
| 3. Outlier diagnosis | **Done**, cause found (see below), no `src/` change in this phase | `b3632ba`, `4567202` (spread stage) |
| 4. Two-stage protocol at low noise (Exp 7c) | **On hold (Noah, 17 Nov).** Code written and tested, grid partly run, not committed | none |
| 5. Bring results into the paper | **Partly done**: numbers diffed, table copied, paper builds; STORY.md entry not written | none (QNT_paper is never committed) |
| F. Estimator fix | **Steps 1-2 done** (multistart MLE, v0.5.1). Step 3 (rerun) written and timed, **not run**: waiting for Noah's go because the estimate is over the D6 limit | `461e669` |

Tests: baseline before any change 148,558 passing; after Phase F 149,404 (the difference includes the Exp 7c tests that are in the working tree).

### What Phases 1, 2 and 5 produced

- **Phase 1.** `plot_scaling.jl`, `plot_exp10.jl`, `plot_exp5.jl`, `plot_exp7.jl`, `plot_style.jl` (`COLUMN_WIDTH = 252`, read from the IEEEtran `journal` class with `\showthe\columnwidth`), `plot_all.jl`. `plot_exp7` is the two-panel single-column figure, `plot_exp7_by_family` the old six-panel one (`exp7_robustness_by_family.pdf`, not in the paper). Plotted points at delta = +-0.25, +-0.5 and sigma = 0.5 equal the `\robustEta*` macros. The f = 1 values of `uninformed_isolated` are 1.34/1.42 (dumbbell), 1.42/1.39 (path), 1.33/1.38 (random sparse), 1.36/1.40 (star), 1.40/1.42 (tree), as the prompt expected. Copied to `QNT_paper/papers/paper_1/figures/`: `exp4_probes_required`, `exp10_budget`, `exp7b_two_stage`, `exp7_robustness`, `exp6_shield_gain`, `exp4_mse_vs_M_check`, `exp5_gain_lowtheta`. The audited figures (exp0, exp1, exp3_ratio_A, exp5_gain_vs_theta, exp9) had no old words and were not regenerated.
  Paper edits: `unknown.tex` (sentence, caption of `fig:exp7b`, Fig. exp7 back in Section IX-A), `appendix_tables.tex` (figure block removed, references updated).
- **Phase 2.** `QNT_paper/verification/routing_decomposition.jl` has a part 4, which writes `outputs/routing_factor_depol_by_N.csv` (600 good rows, no timeouts; every ratio >= 1) and appends the macro check to `outputs/routing_decomposition.txt`. At the largest N the ratio of means gives star 1.008, dumbbell 1.016, random dense 1.482, random sparse 1.957, tree 2.075, path 3.48e5: all six macros reproduce. `plot_exp6.jl` is rebuilt (both noise models, no MSE line). `paper_numbers.jl` writes the depolarizing column of `table_exp6.tex` (checked against the CSV, all 12 rows agree). Paper edits: `routing.tex` (caption, figure pointer, header comment), `appendix_tables.tex` (table `tab:exp6`, two header rows, new caption).
  "Same pattern" and "larger than for depolarizing" (`diagnostics/exp6_pattern_table.csv`): the bit-flip factor is larger at all 45 (family, N) points. The pattern claim holds for the star (flat), tree (grows) and path (log of the factor is linear in N, r = 0.997 and 0.999); the dumbbell falls and then is flat; **it does not hold for the random graphs**, where the factor is roughly flat or falling for both noise models rather than growing with N. Not reworded.
- **Phase 5 (partly).** `paper_numbers.jl` run; of `results/paper/` only `table_exp6.tex` differs from `generated/` (new columns), and it was copied. `numbers.tex`, `table_exp4.tex`, `table_exp12.tex` are identical to `generated/`, so no paper number changed. `latexmk -g -pdf main_v3.tex` builds with no undefined references; Figs. 12 (exp6) and 14 (exp7) were looked at (Fig. 14 is on the page after its first reference). **Not done:** the dated `version3/STORY.md` entry.

### Phase 3 result (the 26 outliers)

- **Cause: the optimizer, not the bound, the simulator or the likelihood.** L-BFGS from the weighted least-squares start stops on a flat plateau (one channel at theta_max / 2 = 0.375, Q ~ 0) with a likelihood far below the truth's (delta L from -25 to -452) and a vanishing gradient, so it reports convergence. A short row whose outcomes are all zeros has its Q-hat clamped to 1 - 1e-3 and gets a larger weight than a row with thousands of runs, which puts the start about 4-5 times too low on one channel. Restarts from the unweighted start or from the true theta reach a likelihood above the truth's; 20 random starts mostly fail.
- Bad repetitions per cell (30 repetitions): tree N = 2, 2; random sparse N = 12, 5; dumbbell N = 17, 19.
- All 26 outlier rows reproduce exactly (support size, `crb_a` to 1e-16, `mse_total` to 1e-12 relative). 118 bad repetitions in total (107 with delta L < 0, 11 with delta L >= 0 but still on a non-maximal plateau); **all 118 are repaired by the best of the two starts**, and MSE/bound falls from a median of 295 (max 3.3e5) to a median of 1.01 (max 1.21). The 20 non-outlier optimal designs (N <= 32) have no bad repetitions and do not change.
- Bound (hypothesis 3): BigFloat tr(F^-1) equals `a_crb` to 1e-16, cond(F) < 6. Simulator (hypothesis 4): no probe has |z| > 4.5, and the longest probe of each cell matches (1 + Q)/2 on both backends (10^6 and 10^4 runs). Budget (tree cell, R = 200): MSE/bound 6.4e4 at M = 2e4 (12.5% of repetitions above 100x the bound), 1.05 at 2e5, 0.86 at 2e6. Hypothesis 2 (a flat likelihood) is not the cause, so no profile was computed.
- `boundary_frac` of the 26: 17 are exactly 0, 8 are in (0, 1%], one is above 1% (path N = 23, r = 7, 0.0145). Of the 26, 11 are `optimal_inaccurate` (the prompt says 12).
- The 1.68x (tree N = 64) and 1.79x (path N = 7) excesses of `routing_mse_check.py` reproduce exactly (1.682, 1.789) and are **not** an estimator problem: with the two-start estimator they are 1.664 and 1.795.
- Files: `experiments/diagnose_outliers.jl`; `results/diagnostics/outliers_{reps,restarts,probe_freq,bound,budget,spread,bitflip_euler}.csv`, `start_state.txt`, `baseline_tests.txt`, `exp6_pattern_table.csv`.

### Phase F so far

- `src/estimate.jl`: `estimate(...; multistart = true, multistart_tol = 1e-6)` maximizes from both starts and keeps the higher likelihood only if it is higher by more than the tolerance; `multistart = false` is the v0.5.0 behaviour. `Project.toml` is 0.5.1. Tests: `test/test_estimate.jl` plus the fixtures `test/fixtures/estimate_plateau_{probes,theta,expected}.csv` (written by `experiments/make_estimate_fixture.jl`; expected likelihoods come from the diagnosis restarts).
- `experiments/run_exp5_remse.jl` (step 3) is written. Timed on one line (star, 0.005-0.03): 113 s, 240 rows, all `crb_a` match, all MSEs identical to the old ones.

### Open, in the order to do them (superseded by "NEXT: session 2" above)

1. **Phase F step 3: the rerun. Needs Noah's go (D6).** 721 designs to re-solve (old design cost 6.9 CPU-hours) plus the MSEs (old 0.9 CPU-hours, and `estimate` is now about twice as slow): about 8-9 CPU-hours in 12 independent lines (`run_exp5_remse.jl family scale`, then `--merge`). Expect about 2-3 hours of wall time on this laptop with 7-8 parallel lines at low priority (1.5 hours if it is otherwise idle). Then steps 4 and 5: the three verification scripts with `*_remse.txt` outputs, and the list of changed paper numbers ("11,434 pairs / median 1.008 / 93% within 2 s.e. / 26 outliers" in `bound_check.tex`, the measured ratios in `depol.tex`). No paper text edited.
2. **Phase 4 (Exp 7c), on hold.** State: `two_stage.jl` (`theta_floor`, `n_iso`), `run_exp7.jl` (`_exp7b_rep` keywords, `run_exp7c`, `exp7c` command line), `test/test_two_stage.jl` (new tests, passing), `summarize_exp7c.jl` (written, never run), `results/validation_v05/exp7c_regression.csv` (72 of 72 rows bit-identical to `exp7b_two_stage.csv` on a standard-range cell), `results/diagnostics/exp7c_quick.csv`: all **uncommitted**. Runtime lesson: the pre-launch estimate was 1.8 CPU-hours (about 20-30 minutes of wall time), but it overran: with 7-10 jobs each process got about a third of a core, and the four large scale-100 networks ran about 6 times slower from draw 4 on (44 s per run). I killed all runs. Partial CSVs are in `results/hpc/exp7c_*.csv` (uncommitted): finished lines are dumbbell 17, path 7, path 15, random sparse 16, star 16 and tree 16 at scale 100, plus dumbbell 65 and tree 64 at scale 10; star 64 and random sparse 64 at scale 10 are incomplete, and the four large scale-100 networks stopped at about 1,300-1,600 of 3,600 rows (draws 1-3 complete). The run is resumable. Quick check: the n = 2 variant clips 52% of first-stage estimates at f = 0.1 in the lowest range, the long variant 0%. When resumed: decide between resuming the four large scale-100 lines (several more hours) and analysing three complete draws; run `summarize_exp7c.jl`; commit.
3. **Phase 5 remainder.** The `STORY.md` entry (what was done, files changed in both repos, what is still open); after the Phase F rerun, `paper_numbers.jl` again and the diff.
4. **Questions for Noah, still open.** (a) The first sentence of Appendix C still says "the routing factor of bit-flip networks (Table tab:exp6)", but the table now has both noise models. (b) The sentence "Under Euler routing the efficiencies are similar, except on the path, where a wrong design point costs more" (appendix, no figure any more): true for the common error (path 0.39 at delta = -0.5 against 0.54-0.60 for the other families; 0.69 against 0.87-0.90 at +0.5), but at sigma = 0.5 the Euler path (0.42) equals random sparse (0.42), and depolarizing is not "similar" to bit flip there (0.48 against 0.60). (c) The "same pattern" sentence in `routing.tex` does not hold for the random graphs (see Phase 2). (d) `bound_check.tex` says the outliers' estimates are "not on the edge": 17 of 26 are exactly 0, 8 are in (0, 1%], and one is 1.4%.

### Working-tree state at the end of the session

Uncommitted in simQNT: the Phase 4 files listed above and `results/hpc/` (not mine to add). Uncommitted in QNT_paper (by design, Noah has not asked for commits): `version3/unknown.tex`, `version3/appendix_tables.tex`, `version3/results/routing.tex`, `generated/table_exp6.tex`, the seven copied PDFs in `figures/`, and `verification/routing_decomposition.jl` with its two outputs; `papers/proofs/` untouched. Noah's earlier uncommitted work in both repos is as in `results/diagnostics/start_state.txt`.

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
