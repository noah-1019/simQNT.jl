# simQNT.jl v0.3 — scaling experiments (A/D-optimality, MSE, probe budget vs. network size)

This is the build plan for the experiment suite that turns the v0.2 package into figures.
Nothing here changes the simulator or the OED solver beyond three small additions (§2): a
convenience `Design` constructor, a fixed-edge-count random-graph builder, and a
truncated (complete) tree builder. Everything else lives under `experiments/` — run
scripts, plot scripts, and their outputs under `experiments/results/` (§3.0 fixes the
layout). Read the whole document before writing code; `OUTLINE_v2.md` and `CLAUDE.md`
remain authoritative for the package itself.

The sweep variable throughout is **`N`, the number of edges** (= number of channels =
number of unknown parameters). Node count `V` is derived from `N` per family and stored,
never swept.

Five experiments:

| Exp | Question | Figure |
|---|---|---|
| 0 | Does empirical MSE actually track the A-criterion, and empirical generalized variance the D-criterion? | scatter, predicted vs. empirical, one point per design |
| 1 | A-criterion of the optimal design vs. number of edges, per topology family | 6 panels × {BitFlip, Depolarizing} |
| 2 | Same for the D-criterion | 6 panels × 2 |
| 3 | Empirical MSE of those optimal designs vs. number of edges | 6 panels × 2, two figures (A-designs, D-designs) |
| 4 | Probes required to hit a fixed per-edge precision vs. number of edges — is it ∝ N or ∝ N²? | 6 log-log panels × 2, with N and N² reference lines and fitted slope |

---

## 0. Decisions already made (do not re-open)

| Topic | Decision |
|---|---|
| Sweep variable | **`N` = number of edges.** Every family is parameterized so that it realizes an exact requested `N` (§1.1). `V` is recorded in the CSV and printed in panel subtitles. |
| Exp 4 precision target | **Mean per-edge MSE ≤ ε²**, i.e. `M_req(ε) = min M : (1/N) Σ_i MSE_i(M) ≤ ε²`, with `ε = 0.01` (1 % RMSE in θ per edge). Under the unconstrained theory `tr M(ξ)⁻¹ = (Σ_i s_i^{-1/2})² ≈ N² s̄`, so mean-per-edge ⇒ `M_req ∝ N`; this is the target for which "∝ N, not N²" is the expected outcome on unconstrained families. Total-MSE and max-per-edge variants are *not* plotted (they can be recovered from the CSV columns). |
| Lines per panel | Exactly two: **BitFlip + HadamardShield** (closed-form design, every probe feasible) and **Depolarizing + EulerTrail** (column generation + Clarabel). Each noise model gets its best available protocol; the bit-flip line therefore extends to larger N. No BitFlip+Euler line. |
| θ sampling | `θ ~ U(0.05, 0.3)` i.i.d. per edge, **same range for both noise models** (both domains valid). Shrink factors then differ (`1−2θ` vs `1−4θ/3`); that is part of the comparison. `R_θ = 10` draws per (family, N, noise). Random families draw a fresh graph *and* fresh θ on every one of the 10 draws. |
| Random graphs | Drawn from **`G(V, N)`** (exactly `N` edges, uniformly among simple graphs on `V` nodes), conditioned on connectivity by rejection — never `G(V, p)`, whose edge count is random. `V` is set from `N` by the family's density rule (§1.1). |
| D metric | `det(F_θ⁻¹)^{1/N}` per probe = `exp(design.value / N) / fisher_scale(noise)` (geometric-mean per-parameter variance; `design.value = −logdet M(ξ)` in q-units). Comparable across N and directly matches the empirical `det(Cov θ̂)^{1/N}` used in Exp 0/3. |
| A metric | `tr(F_θ⁻¹)` per probe = `design.value / fisher_scale(noise)`. Multiply by `1/M` for the CRB of an M-probe experiment; `crb(net, X, counts)` already does this for the rounded protocol. |
| MSE definition (Exp 0, 3) | `mse_total = Σ_i [Var(θ̂_i) + bias_i²]` over `R_mse` repetitions, exactly as `experiments/shield_vs_euler.jl::_mse`. `mse_mean = mse_total / N` is the Exp 4 quantity. Both are stored. |
| "As high as feasible" | Automated, not hand-picked: each `(family, noise)` line walks its `N` grid upward and stops at the first `N` whose design solve exceeds `design_time_limit` (default 300 s) or fails; that `N` is recorded with `status = :timeout/:failed` and not plotted. Bit-flip lines never time out (closed form) — they are capped by the grid. |
| Averaging / bands | Arithmetic mean over the `R_θ` draws, shaded band = ±1 std, log-y axes. Points whose design `status ∉ (:optimal, :closed_form)` are excluded from the mean and drawn as hollow markers. |
| Plotting | `CairoMakie`, one `Figure` per experiment, 2 × 3 panel grid in the fixed family order `star, dumbbell, random_sparse, random_dense, tree, path`, one shared legend, saved as PNG (and PDF). Colors: BitFlip `:dodgerblue`, Depolarizing `:orangered` (as in `shield_vs_euler.jl`). Load the `dataviz` skill before writing plot code. |
| Compute vs. plot | Strictly separated. `run_*` functions compute and write CSV (appending one row per cell, resumable); `plot_*` functions read the CSV. Re-plotting never re-solves. |
| Dependencies | None new. `experiments/Project.toml` already has CSV, DataFrames, CairoMakie, Statistics. |

---

## 1. Shared conventions (`experiments/common.jl`)

### 1.1 Topology by edge count

```julia
const FAMILIES = (:star, :dumbbell, :random_sparse, :random_dense, :tree, :path)

# topology(family, N; rng) -> (edges, terminals)   -- N = number of edges, exactly
```

| family | builder | V (nodes) | terminals | admissible N |
|---|---|---|---|---|
| `:star` | `star(N)` | N+1 | the N leaves | N ≥ 2 |
| `:path` | `path(N+1)` | N+1 | both ends | N ≥ 2 |
| `:dumbbell` | `dumbbell(k, k)`, `k = (N-1) ÷ 2` | N+1 | the 2k leaves | N odd, ≥ 3 |
| `:tree` | `complete_tree(N; branching = 2)` (§2.3) | N+1 | root + leaves | N ≥ 2 |
| `:random_sparse` | `random_graph(V, m; ne = N, rng)`, `V = max(⌈2N/3⌉, V_min(N))` (mean degree ≈ 3) | V | `m = max(2, V ÷ 4)` uniform random | N ≥ 6 |
| `:random_dense` | `random_graph(V, m; ne = N, rng)`, `V = ⌈(1 + √(1 + 16N)) / 2⌉` (density ≈ ½) | V | same | N ≥ 4 |

`V_min(N)` is the smallest `V` with `V(V-1)/2 ≥ N` (a simple graph on `V` nodes can hold `N`
edges); connectivity additionally needs `N ≥ V-1`, which both density rules satisfy.
`topology` throws `ArgumentError` for an `N` the family cannot realize (even dumbbell).
The default grids (§1.4) only contain admissible values. Every `(edges,
terminals)` returned satisfies `length(edges) == N` — assert it.

### 1.2 Draws and seeds

```julia
# draw(family, N, r; θrange = (0.05, 0.3)) -> (edges, terminals, θ)
```
`rng = Xoshiro(hash((family, N, r)) % UInt32)`; graph drawn first (only consumes the rng for
random families), then `θ = θrange[1] .+ (θrange[2]-θrange[1]) .* rand(rng, N)`. The two
noise models therefore see the **same graph and the same θ** for a given `(family, N, r)`.
Simulation rngs are `Xoshiro(hash((family, N, r, noise, criterion, :sim)) % UInt32)`.

### 1.3 Metrics (θ-units)

```julia
network(edges, terminals, θ, noise)                 # Network(...; noise) — default routing, i.e. Shield / Euler
a_value(design, noise) = design.value / fisher_scale(noise)                          # tr F_θ⁻¹ per probe (A-designs only)
d_value(design, noise) = exp(design.value / size(design.X, 2)) / fisher_scale(noise)   # det(F_θ⁻¹)^{1/N} per probe (D-designs only)
a_crb(net, X, counts)  = crb(net, X, counts)                                        # tr F_θ⁻¹ of the rounded M-probe protocol
d_crb(net, X, counts)  = det(inv(qfim(X, counts, q)))^(1/N) / fisher_scale(noise)   # det(F_θ⁻¹)^{1/N} of the protocol
```
`a_value`/`d_value` read `design.value` and so must only be called on a design solved for
that criterion. `a_crb`/`d_crb` work for any protocol and are what Exp 0 compares against.

```julia
# mse(net, X, counts, θtrue; R, rng) -> (mse_total, mse_mean, mse_max, gen_var, bias_max, n_fail)
```
Runs `simulate(net, X, counts; rng)` → `estimate(net, X, shots, zeros)` `R` times, collects
`θ̂` in an `R × N` matrix, returns `mse_total = Σ_i var_i + bias_i²`, `mse_mean = mse_total/N`,
`mse_max = max_i`, `gen_var = det(cov(θ̂) + bias·biasᵀ)^{1/N}` (empirical generalized MSE
per parameter — the D counterpart), `bias_max = max_i |bias_i|`, and `n_fail` = number of
repetitions where `estimate` threw (those are dropped; if `n_fail > R/2` all metrics are
`NaN`). `gen_var` requires `R > N`; otherwise `NaN`.

### 1.4 Default grids (`N` values)

Chosen so the bit-flip line goes well past where the depolarizing line stops, and so that
Exp 3's simulation cost stays bounded (walk length × M × R). The timeout rule (§0) trims the
depolarizing lines automatically; a Phase 0 pilot (§5) confirms these before the full run.

```julia
const N_GRID = Dict(
    :star          => [2, 4, 8, 16, 32, 64],
    :dumbbell      => [3, 5, 9, 17, 33, 65],           # 2k+1, k = 1, 2, 4, 8, 16, 32
    :tree          => [2, 4, 6, 8, 12, 16, 24, 32, 48, 64],   # any N; 6, 14, 30, 62 coincide with full_tree(g, 2)
    :path          => [2, 3, 5, 7, 11, 15, 23, 31],
    :random_sparse => [8, 12, 16, 24, 32, 48, 64],     # V = 6, 8, 11, 16, 22, 32, 43
    :random_dense  => [4, 6, 10, 16, 24, 32, 48, 64],  # V = 5, 6, 7, 9, 11, 12, 15, 17
)
```

Expect the depolarizing `:path` line to stop early (N ≈ 10–15): the middle edge is reachable
only through an O(N)-long Euler route, `Q ~ q^N`, and `column_generation` warns once the
per-channel information spread exceeds 1e10. That is a *result* (the shield removes this
bottleneck), not a bug — keep those rows in the CSV with their status. With `N` as the sweep
variable, `:star`, `:random_sparse` and `:random_dense` share grid values, so their panels
are directly comparable point-for-point.

### 1.5 Resumable CSV writing

```julia
# withcsv(f, path; key) : loads existing rows (if any) into a Set of `key` tuples; f(push_row!)
#                          is called with a closure that skips keys already present and
#                          appends each new row to the file immediately.
```
Every `run_*` uses it with `key = (:family, :N, :r, :noise, :criterion)`. A killed multi-hour
run is restarted with the same call and continues. `overwrite = true` deletes the file first.

---

## 2. Package changes (three)

### 2.1 `Design` from explicit weights

`src/oed/design.jl`, right after the `Design` struct — a convenience constructor for
hand-built designs (Exp 0 needs random and mixed weight vectors on a fixed candidate set):

```julia
# Design from explicit weights on a candidate set; value/support computed, status :manual.
function Design(p::AbstractVector{<:Real}, X::AbstractMatrix{<:Integer}, q::AbstractVector{<:Real},
                criterion::Symbol = :A)
    p = Vector{Float64}(p) ./ sum(p)
    value = criterion_value(criterion, info_matrix(p, X, q))
    return Design(p, Matrix{Int}(X), collect(Float64, q), criterion, value, :manual, findall(>(1e-6), p))
end
```

Test (in the file that tests `Design`/`solve_design`): constructing one from
`solve_design`'s `p, X, q` reproduces `design.value` to `1e-12`; weights are renormalized;
`prune`/`protocol_matrix`/`certify` accept it.

### 2.2 Fixed-edge-count random graph

`src/topologies.jl` — a second `random_graph` method selected by the `ne` keyword so it
cannot be confused with the existing `(n, m, p)` positional form:

```julia
# random_graph(n, m; ne, rng, max_tries) -> (edges, terminals)
#
# G(n, ne): exactly `ne` edges, uniform over simple graphs on n nodes, conditioned on
# connectivity by rejection sampling (Graphs.erdos_renyi(n, ne; rng)). Same labelling,
# edge ordering and terminal draw as the (n, m, p) method. Requires n-1 <= ne <= n(n-1)/2.
function random_graph(n::Integer, m::Integer; ne::Integer,
                       rng::AbstractRNG = Random.default_rng(), max_tries::Integer = 10_000)
```

Share the body with the existing method through a private `_random_graph(n, m, draw; rng,
max_tries)` that takes the sampler closure (`() -> erdos_renyi(n, p; rng)` vs
`() -> erdos_renyi(n, ne; rng)`), so the two methods cannot drift. Tests: `length(edges) ==
ne`; connected; `ArgumentError` for `ne < n-1` and `ne > n(n-1)/2`; reproducible under a
fixed `Xoshiro`; `ne = n(n-1)/2` returns the complete graph. Update the README
"Conventions"/quickstart line that mentions `random_graph`.

### 2.3 Truncated (complete) tree

`full_tree(g, b)` only realizes `N = b + b² + … + b^g` edges, which leaves the tree line
with four or five points. `src/topologies.jl` gets a builder that realizes **every** `N`:
the complete `b`-ary tree with `N + 1` nodes in heap (BFS) order, i.e. the first `N + 1`
nodes of the infinite `b`-ary tree.

```julia
# complete_tree(N; branching = 2) -> (edges, terminals)
#
# Complete b-ary tree with N edges (N + 1 nodes, labels 0:N, root 0): node i's parent is
# (i - 1) ÷ b, so every level except the last is full and the last level is filled left to
# right. Edges are (parent, child) for child = 1:N -- BFS order, so channel i is the edge
# into node i. Terminals are the root plus every leaf (nodes with no children, i.e.
# i with b*i + 1 > N); leaves can sit on two adjacent levels.
# complete_tree(b + b^2 + ... + b^g; branching = b) == full_tree(g, b), edge for edge.
function complete_tree(N::Integer; branching::Integer = 2)
```

`N ≥ 1`, `branching ≥ 1` (`ArgumentError` otherwise; `branching = 1` is `path(N + 1)` with
both ends terminal). `full_tree` stays (tests and benchmarks use it). Export
`complete_tree`. Tests: `complete_tree(6) == full_tree(2, 2)` and `complete_tree(12;
branching = 3) == full_tree(2, 3)` — identical edge vectors *and* terminals; `N = 7`
gives edges `(0,1),(0,2),(1,3),(1,4),(2,5),(2,6),(3,7)` and terminals `[0, 4, 5, 6, 7]`;
`length(edges) == N` and the graph is connected for `N = 1:40`; `Network` accepts it and
`out_and_back_seed` spans `ℝᴺ` (every edge lies on a root-to-leaf path, so it is Euler
reachable). Under `EulerTrail` an interior edge is probed by bouncing from a terminal
leaf up through it and back, exactly as for `full_tree`.

Also export `fisher_scale`, `nnodes`, `nchannels` from `simQNT.jl` (the experiments call all
three). Bump `Project.toml` to `0.3.0` at the end (Phase 5).

---

## 3. Files and functions (exact signatures)

### 3.0 Where everything lives

Fixed layout; do not add files elsewhere (no `scripts/`, no `dev/`, nothing in the repo
root). Existing `experiments/performance_table.jl` and `shield_vs_euler.jl` stay untouched.

```
experiments/                          all experiment code; own Project.toml (already there)
├── common.jl                         §1 — shared by every run_* and plot_* file (`include`d, never a module)
├── run_exp0.jl                       run_exp0(...)        -> results/exp0_mse_vs_criterion.csv
├── run_scaling.jl                    run_scaling(...)     -> results/scaling.csv            (feeds Exp 1–4)
├── run_exp4_check.jl                 run_exp4_check(...)  -> results/exp4_mse_vs_M_check.csv
├── plot_exp0.jl                      plot_exp0(df)        -> results/exp0_mse_vs_criterion.{png,pdf}
├── plot_scaling.jl                   plot_exp1..4(df), panel_grid, slope fits -> the six Exp 1–4 figures + exp4_slopes.csv
├── run_all.jl                        every run_* in order, then `include("plot_all.jl")`
├── plot_all.jl                       every plot_* from the committed CSVs, no solving
└── results/                          every output, committed
    ├── exp0_mse_vs_criterion.csv
    ├── exp0_mse_vs_criterion.png / .pdf
    ├── scaling.csv
    ├── exp1_a_optimality.png / .pdf
    ├── exp2_d_optimality.png / .pdf
    ├── exp3_mse_A.png / .pdf
    ├── exp3_mse_D.png / .pdf
    ├── exp4_probes_required.png / .pdf
    ├── exp4_mse_vs_M_check.csv
    ├── exp4_mse_vs_M_check.png / .pdf
    ├── exp4_slopes.csv
    ├── performance_table_*.csv, shield_vs_euler.png      (pre-existing, untouched)
    └── quick/                        `--quick` smoke-test outputs, same names; add to .gitignore
```

Rules:

- **Run scripts** (`run_*.jl`) compute and write CSVs only. They never call a plot function
  and never `using CairoMakie`, so a headless multi-hour run has no plotting dependency.
- **Plot scripts** (`plot_*.jl`) read CSVs only and write figures. Each one is runnable on
  its own — `julia --project=experiments experiments/plot_scaling.jl` regenerates all six
  Exp 1–4 figures from the committed `scaling.csv` in seconds — and takes an optional
  `results_dir` argument (default `experiments/results`) so the same script draws the
  `quick/` outputs.
- **Naming**: every output is `exp<k>_<slug>.<ext>`; one CSV may feed several figures
  (`scaling.csv` feeds Exp 1–4) but a figure never mixes CSVs, except Exp 4's slope legend
  which reads `exp4_slopes.csv` written by the same script.
- **Figures** are saved as both PNG (`px_per_unit = 2`, for the README) and PDF (for the
  paper), same basename.
- **Commit** the CSVs and figures in `results/` with the phase that produced them; never
  commit `results/quick/`.
- Every file starts with the standard header (`using simQNT, Random, Statistics, ...;
  include("common.jl")`), has a docstring per public function in the style of
  `performance_table`, and ends with `if abspath(PROGRAM_FILE) == @__FILE__` running its
  default configuration. `plot_*` functions return the `Figure` and save it when
  `save_path !== nothing`.

### 3.1 `run_scaling` (feeds Exp 1, 2, 3, 4)

```julia
run_scaling(; families = FAMILIES, N_grid = N_GRID, noises = (BitFlip(), Depolarizing()),
              criteria = (:A, :D), R_θ = 10, R_mse = 30, M = 20_000,
              θrange = (0.05, 0.3), design_time_limit = 300.0,
              path = joinpath(@__DIR__, "results", "scaling.csv"), overwrite = false,
              verbose = true) -> DataFrame
```

Loop order: `family → noise → N (ascending) → r → criterion`. The `N` loop for a
`(family, noise)` pair breaks (for **all** remaining `N` and both criteria) as soon as any
cell of the current `N` records `status ∈ (:timeout, :failed)`; the remaining grid values are
*not* written (so a later run with a larger time limit can fill them in).

Per cell:
1. `edges, terminals, θ = draw(family, N, r; θrange)`; `net = Network(edges, terminals, θ; noise)`.
2. `t = @elapsed design = optimal_design(net; criterion)` inside `try`; the time limit is
   enforced by checking `t > design_time_limit` *after* the solve (no interrupt — a solve
   that takes 6 minutes still yields a row, with `status = :timeout`, and stops the line).
   An exception ⇒ `status = :failed`, `err = sprint(showerror, e)`.
3. `pruned = prune(design)`; `cert = certify(design)`; `X, counts = protocol_matrix(pruned, M)`.
4. `value = criterion == :A ? a_value(design, noise) : d_value(design, noise)`;
   `crb_a = a_crb(net, X, counts)`, `crb_d = d_crb(net, X, counts)`.
5. If `R_mse > 0` and `status` is good: `mse(net, X, counts, θ; R = R_mse, rng)`.
6. Push one row.

Columns:

```
family, N, V, n_terminals, r, noise (:BitFlip/:Depolarizing), routing, criterion,
status (design.status, or :timeout/:failed), design_seconds, support_size,
certificate_bound (cert.efficiency_bound), value,           # a_value or d_value per criterion
crb_a, crb_d,                                                 # of the rounded M-probe protocol
M, R_mse, mse_total, mse_mean, mse_max, gen_var, bias_max, n_fail, mse_seconds, err
```

### 3.2 `plot_scaling.jl` — Exp 1–4 figures from `scaling.csv`

All four share a helper `panel_grid(df, ycol; ...)` that builds the 2 × 3 figure, one panel
per family in `FAMILIES` order, title `"star  (V = N+1)"`, `"random sparse  (⟨deg⟩ ≈ 3)"`,
`"random dense  (density ≈ ½)"` etc., x = `N`, y = mean over `r` of `ycol` with a ±1 std band,
one series per noise, hollow markers for rows with a non-good status, `yscale = log10`,
`xscale = log10` on Exp 4 only. A `select` keyword filters rows (criterion, etc.).

```julia
plot_exp1(df; save_path)   # criterion == :A rows, y = value  ; ylabel "tr F⁻¹ per probe (θ units)"
plot_exp2(df; save_path)   # criterion == :D rows, y = value  ; ylabel "det(F⁻¹)^{1/N} per probe (θ units)"
plot_exp3(df; save_path_A, save_path_D)
    # Figure A: criterion == :A rows, solid = mse_total, dashed (thin, same color) = crb_a
    # Figure D: criterion == :D rows, solid = gen_var,   dashed = crb_d   (one quantity per axis)
plot_exp4(df; ε = 0.01, save_path, check_path)
```

Exp 4 detail (`criterion == :A` rows only):

- **CRB-predicted budget**: `M_crb = value / (N ε²)` (mean per-edge CRB = tr F_θ⁻¹ / N per
  probe, divided by M, set equal to ε²). Available for every cell, no simulation needed.
- **Empirical budget**: `M_emp = M · mse_mean / ε²`, extrapolating from the measured
  `mse_mean` at the run's `M` using the asymptotic `MSE ∝ 1/M` law. This is an
  extrapolation and the figure caption must say so; it is validated by the check figure
  below.
- Panel: log-log, x = N, y = M; solid line = mean `M_crb`, markers with error bars = mean
  `M_emp`; both noise colors. Two thin grey reference lines through the first plotted point
  of the bit-flip line: `∝ N` (dotted) and `∝ N²` (dash-dot). Legend entry per noise gives the
  least-squares slope of `log M_crb` vs `log N` (and of `M_emp` in parentheses), e.g.
  `"BitFlip  slope 1.02 (1.05)"`. Slopes are also written to `exp4_slopes.csv`
  (`family, noise, slope_crb, slope_emp, N_min, N_max, n_points`).
- **Check figure** `exp4_mse_vs_M_check.png`: for three cells — `(:star, 8)`, `(:dumbbell, 9)`,
  `(:random_sparse, 12)` — with `r = 1`, both noises, A-design, run `mse` at
  `M ∈ (M/4, M, 4M)` (`R_mse` reps each) and plot `mse_mean` vs `M` log-log with a slope −1
  reference. This is computed by `run_exp4_check(; ...)` (own small CSV
  `exp4_mse_vs_M_check.csv`, same resumable pattern), not by `run_scaling`. If any slope is
  outside `[-1.25, -0.75]` the extrapolation is not trustworthy at that `M`; raise `M`.

### 3.3 `run_exp0.jl` / `plot_exp0.jl`

```julia
run_exp0(; family = :dumbbell, N = 7, noises = (BitFlip(), Depolarizing()),
           M = 20_000, R_mse = 60, n_random = 30, λs = 0.1:0.1:0.9, θ = nothing,
           path = joinpath(@__DIR__, "results", "exp0_mse_vs_criterion.csv"),
           overwrite = false, seed = 0) -> DataFrame
```

Fixed θ: `θ === nothing ⇒ θ = collect(range(0.05, 0.3, length = N))` (deterministic, as in
`shield_vs_euler.jl`). `N = 7` ⇒ `dumbbell(3, 3)`, V = 8, so `R_mse = 60 > N` for `gen_var`.

Per noise model:

1. `net = Network(edges, terminals, θ; noise)`; `q = shrink.(Ref(noise), θ)`.
2. **Candidate set `Xc`** (rows deduplicated, zero rows dropped): `vcat(`
   `optimal_design(net; criterion = :A).X`, `optimal_design(net; criterion = :D).X`,
   `out_and_back_seed(net)`, and for every channel `i` the single-edge routes
   `n_i ∈ {1, 2, ⌈n*_i/2⌉, 2⌈n*_i⌉}` that are `feasible(net, ·)` (under Euler only the even
   ones on leaf edges are; drop infeasible rows silently). Under the shield the optimal `X` is
   just the N diagonal routes, so the extra rows are what give the design family any room.
3. **Design family** on `Xc` (every design is `Design(p, Xc, q, crit)`):
   - `:A_opt` — `solve_design(Xc, q, :A)`
   - `:D_opt` — `solve_design(Xc, q, :D)`
   - `:uniform` — `p = 1/K`
   - `:seed_uniform` — uniform on the `out_and_back_seed` rows only, zero elsewhere (the naive
     "one out-and-back per edge" baseline)
   - `:mix_λ` for λ in `λs` — `p = (1−λ) p_A + λ p_unif` (a path from optimal to uniform)
   - `:random_k`, k = 1..n_random — `p ~ Dirichlet(1, …, 1)` (`-log.(rand(rng, K))`, normalized)
4. Per design: `pruned = prune(d)`; `X, counts = protocol_matrix(pruned, M)`;
   `crb_a`, `crb_d` (§1.3); `mse(...)` ⇒ `mse_total`, `gen_var`.
5. Row: `noise, design (Symbol/String), λ (or NaN), K, support_size, crb_a, crb_d, mse_total, mse_mean, gen_var, n_fail`.

`plot_exp0(df; save_path)`: 2 × 2 grid, rows = noise, columns = criterion.
- Column A: x = `crb_a` (predicted `tr F⁻¹`), y = `mse_total`; both log; `y = x` reference
  line; `:A_opt` drawn as a large filled star, `:D_opt` as a large filled diamond, `:uniform`
  and `:seed_uniform` as labelled squares, `:mix_λ` as a connected line, `:random_k` as small
  grey dots.
- Column D: x = `crb_d`, y = `gen_var`, same styling.
- Each panel title carries the Pearson correlation of `log y` vs `log x` and the ratio
  `y/x` at the optimal design (should be ≈ 1). The A-optimal design must be the leftmost
  point of column A and the D-optimal the leftmost of column D — that is the visual claim.

### 3.4 `run_exp4_check.jl`

```julia
run_exp4_check(; cells = ((:star, 8), (:dumbbell, 9), (:random_sparse, 12)), r = 1,
                 noises = (BitFlip(), Depolarizing()), M = 20_000, factors = (1/4, 1, 4),
                 R_mse = 30, θrange = (0.05, 0.3),
                 path = joinpath(@__DIR__, "results", "exp4_mse_vs_M_check.csv"),
                 overwrite = false) -> DataFrame
```
Same `draw`/design/`mse` pipeline as `run_scaling` (A-criterion only), one row per
`(family, N, noise, M)`, columns `family, N, V, noise, M, mse_mean, mse_total, n_fail`. The
figure is drawn by `plot_exp4` (§3.2), which reads this CSV when it exists and otherwise
skips the check panel with a printed warning.

### 3.5 `run_all.jl` / `plot_all.jl`

```julia
# julia --project=experiments experiments/run_all.jl          # full run (hours): all CSVs, then plot_all
# julia --project=experiments experiments/run_all.jl --quick  # smoke test (< 5 min) into results/quick/
# julia --project=experiments experiments/plot_all.jl [dir]   # every figure from the CSVs in dir (default results/)
```
`run_all.jl` runs `run_exp0 → run_scaling → run_exp4_check`, printing wall-clock per stage,
then `include`s `plot_all.jl`. `--quick` uses `R_θ = 2, R_mse = 5, M = 5_000`, the first
three `N` of every grid, `n_random = 5`, and points every `path`/`results_dir` at
`results/quick/`. `plot_all.jl` is the only place that `include`s all the `plot_*.jl`
files; it never solves anything and must finish in well under a minute on the full CSVs.

---

## 4. Expected outcomes / sanity checks (what the figures should show if the package is right)

- **Exp 0**: points fall on or slightly above `y = x` (MLE at M = 20 000 is near the CRB;
  the CRB-validation test accepts `0.6 ≤ mse/crb ≤ 1.6`). Random designs spread over 1–2
  decades in `x`; the A-optimal star is the leftmost point in column A, the D-optimal
  diamond the leftmost in column D, and `:seed_uniform` is far to the right (single
  out-and-back probes are short ⇒ `Q ≈ 1` ⇒ small `w`). Pearson correlation > 0.95.
- **Exp 1**: `:star` bit-flip and depolarizing curves are both exactly the closed-form
  `(Σ_i s_i^{-1/2})² ∝ N²` (star is unconstrained under Euler too — every leaf is a
  terminal), so their ratio is a constant set by `fisher_scale` and the different `q`.
  `:path` depolarizing grows super-polynomially and stops early; `:path` bit-flip is
  again `∝ N²` (unconstrained total variance). Random-dense depolarizing is the slowest
  solve (V ≈ 17 nodes at N = 64 with many short cycles ⇒ large candidate sets).
- **Exp 2**: same ordering; the per-parameter D metric should be roughly flat in N for
  unconstrained families (it is a geometric mean) and rise for constrained ones.
- **Exp 3**: solid (empirical) hugs dashed (CRB) within the ±1 std band at every plotted N.
  Where they separate (large N at fixed M = 20 000, or path/dumbbell interior edges) the
  estimator is outside the asymptotic regime — note it, do not tune it away.
- **Exp 4**: fitted slopes ≈ 1 for `:star`, `:tree`, both random families and the bit-flip
  `:path`/`:dumbbell` lines (unconstrained ⇒ `M_req ∝ N` exactly for mean-per-edge);
  clearly > 1 for the depolarizing `:path` and `:dumbbell` lines. Check figure slopes ≈ −1.

---

## 5. Phases (each ends green; commit per phase on `main`)

0. **Pilot** — §2 package changes with tests, then `experiments/common.jl`. Then a
   throwaway loop (not committed) that times `optimal_design` for `Depolarizing()` at the
   *largest* `N` of every family with `r = 1`, both criteria. Adjust `N_GRID` so the
   largest depolarizing solve is ≲ 5 min and the next-smaller one ≲ 1 min; report the
   timings in the hand-off message. Also time one `mse` call at the largest bit-flip `N` per
   family (M = 20 000, R = 1) to bound Exp 3's cost.
1. **Exp 0** — `run_exp0.jl` + `plot_exp0.jl`, run at defaults, commit CSV + PNG/PDF.
2. **`run_scaling.jl` + Exp 1/2** — implement `run_scaling.jl` and `plot_scaling.jl` with
   `plot_exp1`/`plot_exp2`; run `--quick`, then the full run (background, resumable);
   commit `scaling.csv` + the two figures.
3. **Exp 3** — `plot_exp3` in `plot_scaling.jl` on the same CSV (the MSE columns were
   already computed in Phase 2 — keep `R_mse = 30` in the full run from the start so
   nothing is re-solved).
4. **Exp 4** — `plot_exp4` in `plot_scaling.jl`, `run_exp4_check.jl`, `exp4_slopes.csv`.
5. **Wrap-up** — `run_all.jl`, `plot_all.jl`, `.gitignore` entry for `results/quick/`,
   README section "Experiments" (one paragraph per figure with the PNG embedded and the
   key number: slopes for Exp 4, correlations for Exp 0; plus the two commands from §3.5),
   bump to `0.3.0`.

Budget guidance: full `run_scaling` = 6 families × ~6–8 N × 2 noises × 10 draws × 2 criteria
≈ 1 600 designs (half closed-form, half SDP) plus ≈ 1 600 × 30 simulate+estimate calls at
M = 20 000. Simulation is ≈ 20–150 ms per call (README benchmarks) ⇒ ≈ 1–2 h; the SDP side
is dominated by the largest random-dense and dumbbell cells and is what the pilot bounds.
Run it in the background with `nohup`, since it is resumable.

---

## 6. Definition of done

- `julia --project=experiments experiments/run_all.jl --quick` completes in < 5 min and
  writes every CSV and PNG listed in §3 under `results/quick/`.
- The full run has been executed once; every file listed in §3.0 under
  `experiments/results/` is committed (four CSVs, seven figures as PNG + PDF).
- `julia --project=experiments experiments/plot_all.jl` on a fresh clone regenerates every
  figure from the committed CSVs without solving anything.
- `exp4_slopes.csv` exists and the README states the slopes.
- Package tests still pass (`Pkg.test()`), including the new `Design` constructor,
  `random_graph(n, m; ne)` and `complete_tree` tests.
- No figure re-solves anything: `plot_*` on a committed CSV reproduces the committed PNG.

---

## 7. Assumptions the owner may want to veto

1. `ε = 0.01` for Exp 4. Only shifts every M_req line vertically; slopes are unaffected.
2. `M = 20 000` for Exp 3/4 and `R_mse = 30`. Larger N cells may be non-asymptotic at this
   M; the Exp 4 check figure is the guard.
3. Exp 0 topology `dumbbell(3, 3)` (N = 7); any N ≈ 7 graph would do. Chosen because it has
   both leaf edges (unconstrained-like) and a bridge (constrained), so the design family has
   structure under both routings.
4. Random-sparse density rule `V = ⌈2N/3⌉` (mean degree ≈ 3, so the graph stays close to a
   tree plus a few chords) and random-dense `V ≈ √(4N)` (density ≈ ½). Any other pair of
   `N ↦ V` rules is a one-line change in `topology`.
5. Terminals on random graphs: `max(2, V ÷ 4)` random nodes (as in `performance_table.jl`).
6. Exp 4 uses only the A-optimal design (its target is an A-type quantity). A D-design
   variant is a one-line filter change if wanted.
7. Timeout is checked after the solve, not by interruption — the last depolarizing cell of a
   line can overrun the 300 s limit by however long that single solve takes.
8. The tree family is the *complete* (heap-shaped, left-filled) binary tree. At N not of
   the form `2^(g+1) − 2` its leaves sit on two levels, so the terminal count and the
   longest root-to-leaf path change slightly between neighbouring N; the line will show a
   small sawtooth on top of the trend. A random-truncation variant (drop random leaves
   from the next full level) would smooth it but adds a second randomness source; not
   planned.
