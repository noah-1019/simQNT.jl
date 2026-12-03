# Reproducing the paper

Every number and figure in the accompanying paper comes from a CSV file written by a script in
[`experiments/`](https://github.com/noah-1019/simQNT.jl/tree/main/experiments). No number in the
paper is typed by hand: `experiments/paper_numbers.jl` reads the CSVs and writes the LaTeX macros
and table bodies the paper includes.

The experiments are separated into three kinds of script:

- `run_*.jl` designs and simulates, and writes a CSV to `experiments/results/`. Runs are
  resumable: a killed run continues where it stopped.
- `plot_*.jl` only reads CSVs and draws figures. It never solves or simulates anything.
- `paper_numbers.jl` and `summarize_*.jl` only read CSVs and write numbers.

## Environment

The results were produced with **Julia 1.12.6** and the exact package versions pinned in
`Manifest.toml` (package) and `experiments/Manifest.toml` (experiments). Random seeds are derived
per cell from a hash of the cell's parameters, so results do not depend on thread count or run
order. Julia's `hash` can change between Julia versions, so the CSVs are reproduced bit-for-bit
only on Julia 1.12.6.

```sh
git clone https://github.com/noah-1019/simQNT.jl
cd simQNT.jl
julia --project -e 'using Pkg; Pkg.instantiate(); Pkg.test()'      # ≈ 3 minutes
julia --project=experiments -e 'using Pkg; Pkg.instantiate()'
```

## From committed results (minutes)

The result CSVs behind the paper are committed in `experiments/results/`. From them:

```sh
julia --project=experiments experiments/plot_all.jl         # every figure, < 1 minute
julia --project=experiments experiments/paper_numbers.jl    # results/paper/numbers.tex and the tables
```

## Smoke test of the whole pipeline (< 5 minutes)

```sh
julia --project=experiments experiments/run_all.jl --quick  # writes to experiments/results/quick/
```

This runs every stage on a much smaller grid. Its numbers are not the paper's; it only checks that
the pipeline runs end to end.

## Full rerun (hours to days)

`julia --project=experiments --threads=auto experiments/run_all.jl` reruns the main stages in
order. The Euler-routing cells of Exps 5, 7b and 10 take hours each. For those, the scripts accept
one line of the grid on the command line (one single-threaded process per line), and `--merge`
joins the pieces. Slurm scripts for a cluster are in
[`hpc/`](https://github.com/noah-1019/simQNT.jl/tree/main/hpc) (`bash hpc/submit.sh`). Design
solves have a CPU-time limit per cell. If parallel processes compete for the CPU, rerun a timed-out
cell on its own before treating it as a real limit.

## Experiments, scripts and outputs

All paths are relative to `experiments/`. Figures are written as `.png` and `.pdf` next to their CSV.

| Exp | Question | Script | Result | Figure |
|---|---|---|---|---|
| 0 | Does the Cramér–Rao bound predict the empirical MSE across many designs? | `run_exp0.jl` | `exp0_mse_vs_criterion.csv` | `exp0_mse_vs_criterion` |
| 1–3 | A- and D-optimal values, and empirical MSE against the bound, versus network size, six topology families, both noise models | `run_scaling.jl` | `scaling.csv` | `exp1_a_optimality`, `exp2_d_optimality`, `exp3_mse_*`, `exp3_ratio_*`, `exp_random_ensemble` |
| 4 | Probes needed for a fixed per-channel precision versus network size | `run_scaling.jl`, `run_exp4_check.jl`, `run_exp4_random30.jl` (30 draws of the random families) | `scaling.csv`, `exp4_mse_vs_M_check.csv`, `exp4_slopes.csv`, `scaling_random_draws30.csv` | `exp4_probes_required`, `exp4_mse_vs_M_check` |
| 5 | Gain of the optimal design over naive designs, at three noise levels | `run_exp5.jl`, `run_exp5_sweep.jl`, `run_exp5_remse.jl` (re-estimate with the v0.5.1 estimator) | `exp5_gain.csv`, `exp5_gain_sweep.csv`, `exp5_gain_remse*.csv` | `exp5_gain`, `exp5_gain_lowtheta`, `exp5_gain_vs_theta` |
| 6 | What the Hadamard shield buys: bit flip with and without it | `run_exp6.jl`, `run_exp6_draws40.jl` (40 draws) | `scaling_bitflip_euler.csv`, `exp6_routing_draws40_*.csv` | `exp6_shield_gain` |
| 7 | Robustness to designing at the wrong `θ` | `run_exp7.jl` | `exp7_robustness.csv` | `exp7_robustness`, `exp7_robustness_by_family` |
| 7b | A two-stage protocol that needs no prior on `θ` | `run_exp7b_v051.jl`, then `summarize_exp7b.jl` | `exp7b_two_stage_v051.csv` | `exp7b_two_stage` |
| 7c | The two-stage protocol at low noise | `run_exp7.jl exp7c …`, then `summarize_exp7c.jl` | `exp7c_two_stage_lowtheta.csv`, `exp7c_summary.csv` | none |
| 9 | The single-channel constants `Q* ≈ 0.451`, `P₀* ≈ 0.7254`, and a noise-strength sweep | `run_exp9.jl` (`dense` for the dense sweep) | `exp9_constants.csv`, `exp9_constants_dense.csv`, `exp9_noise.csv` | `exp9_constants` |
| 10 | Does MSE / bound approach 1 as the shot budget grows? | `run_exp10.jl` | `exp10_budget.csv` | `exp10_budget` |
| 11 | Unicast against multicast on stars (analytic, no simulation) | `run_exp11.jl` | `exp11_multicast.csv` | `exp11_multicast` |

Other scripts and folders:

- `results/paper/`: the numbers and table bodies the paper includes, written by `paper_numbers.jl`.
  `changed_vs_v04.csv` lists every number that differs from the v0.4 run.
- `results/v0.5.1_audit/`: the result CSVs as they would read with the two-start estimator of
  v0.5.1 (`run_remse_audit.jl`, `compare_remse_audit.jl`, `build_v051_results.jl`). Files not
  rerun are links to `results/`.
- `results/validation/`, `results/validation_v05/`: checks of the v0.4 and v0.5 changes
  (`validate_v04.jl`, `validate_v05.jl`). Every row has the expected value, the measured value, the
  tolerance and whether it passed.
- `results/diagnostics/`: the diagnosis of the estimator outliers that led to v0.5.1
  (`diagnose_outliers.jl`).
- `results/v0.3/`, `results/v0.4/`: results of earlier versions, kept for comparison.
- `exp7b_two_stage.csv`: the original Exp 7b run. Its seeds were hashed from the noise *object* and
  cannot be regenerated, which is why Exp 7b was rerun as `exp7b_two_stage_v051.csv` with fixed seeds.

## Cross-check against the Python reference solver

The experiment-design code ports an earlier Python solver by the author (numpy and cvxpy), which
is not part of this repository. The test suite checks `closed_form_design`, `solve_design` and
`certify` against that solver's saved output (`test/fixtures/`) to solver tolerance.
`column_generation` is not required to match it: since v0.4 it finds strictly better designs on
six of the eight reference instances. The test requires the new design to be no worse than the
reference and to be Kiefer–Wolfowitz optimal over every feasible probe in an exhaustively
enumerated box (`results/validation/V1_fixture_box.csv`).

Some tests port verification scripts from the paper's own repository and skip themselves when
that repository is not next to this one, so a fresh clone runs slightly fewer tests.

## Raw per-process output

The long runs write one CSV per grid line to `experiments/results/hpc/` and merge them into the
files above. These pieces (about 114 MB, including partial and superseded runs) are not in the
repository. They are archived on Zenodo: **TODO: Zenodo DOI**. They are needed only to rerun a
`--merge` step or `build_v051_results.jl` without recomputing.
