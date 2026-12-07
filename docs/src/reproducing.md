# Reproducing the paper

The experiments behind the accompanying paper are in a separate repository,
[simQNT-experiments](https://github.com/noah-1019/simQNT-experiments). It holds every script,
result CSV and figure, and its README maps each experiment to its script, result file and figure.
No number in the paper is typed by hand: `experiments/paper_numbers.jl` there reads the CSVs and
writes the LaTeX macros and table bodies the paper includes.

The results were produced with **Julia 1.12.6** and **simQNT.jl v0.5.1**. The experiments
environment uses a clone of this package next to the experiments repository:

```sh
git clone https://github.com/noah-1019/simQNT.jl
git clone https://github.com/noah-1019/simQNT-experiments
cd simQNT.jl && git checkout v0.5.1 && cd ..
cd simQNT-experiments
julia --project=experiments -e 'using Pkg; Pkg.instantiate()'
julia --project=experiments experiments/plot_all.jl         # every figure from the committed CSVs
julia --project=experiments experiments/paper_numbers.jl    # every number in the paper
```

Random seeds are derived per cell from a hash of the cell's parameters, so results do not depend
on thread count or run order. Julia's `hash` can change between Julia versions, so the CSVs are
reproduced bit-for-bit only on Julia 1.12.6.

## Cross-check against the Python reference solver

The experiment-design code ports an earlier Python solver by the author (numpy and cvxpy), which
is not part of this repository. The test suite checks `closed_form_design`, `solve_design` and
`certify` against that solver's saved output (`test/fixtures/`) to solver tolerance.
`column_generation` is not required to match it: since v0.4 it finds strictly better designs on
six of the eight reference instances. The test requires the new design to be no worse than the
reference and to be Kiefer–Wolfowitz optimal over every feasible probe in an exhaustively
enumerated box (`experiments/results/validation/V1_fixture_box.csv` in simQNT-experiments).

Some tests port verification scripts from the paper's own repository and skip themselves when
that repository is not next to this one, so a fresh clone runs slightly fewer tests. Three tests
use model code shared with the experiments (`test/helpers/`, copies of `multicast_star.jl`,
`naive_designs.jl` and `two_stage.jl` from simQNT-experiments).
