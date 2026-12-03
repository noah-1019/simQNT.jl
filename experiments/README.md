# Experiments

The scripts and results behind the paper. The full guide, with a table that maps each experiment to
its script, result file and figure, is in the documentation under "Reproducing the paper"
(`docs/src/reproducing.md`).

```sh
julia --project=experiments -e 'using Pkg; Pkg.instantiate()'
julia --project=experiments experiments/plot_all.jl            # every figure from the committed CSVs
julia --project=experiments experiments/paper_numbers.jl       # every number in the paper
julia --project=experiments experiments/run_all.jl --quick     # smoke test of the whole pipeline
```

- `run_*.jl` designs and simulates and writes a CSV to `results/` (resumable).
- `plot_*.jl` only reads CSVs and draws figures.
- `paper_numbers.jl`, `summarize_*.jl` and `compare_*.jl` only read CSVs and write numbers.
- `common.jl` holds the topology families, draws, seeds and helpers shared by every script.

`CLAUDE.md` in this folder is the set of instructions the AI worked from when it wrote and ran
these experiments (see "How AI was used" in the documentation).
