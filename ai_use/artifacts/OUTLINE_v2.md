# simQNT.jl v0.2 — OED solver, Hadamard-shielded protocols, estimation, visualization

This is the build plan for the second phase of `simQNT`: migrating the owner's Python
optimal-experiment-design (OED) solver (`../SDP_solver/src/`, ~1000 lines of numpy +
cvxpy) into this package, making probes compile into *runnable protocols* (including the
Hadamard shield for bit-flip noise), closing the loop with a parameter estimator, and adding
visualization. Read this whole document before writing code. `OUTLINE.md` (v1) still
applies wherever this document does not override it; `CLAUDE.md` is authoritative.

Every library call named in §2 was executed on this machine on 2026‑09‑20 against the
versions listed there; the scripts that did so are in `dev/prototypes/` (see its README) and
can be re-run before starting. The reference numbers in §6 were produced by the Python solver
(`SDP_solver/.venv`, cvxpy 1.9.3, clarabel 0.11.1) on the same day.

Adaptive tomography (re-designing from a running estimate) is **out of scope** for this
version. Keep the seams in §10 clean; do not implement it.

---

## 0. Decisions already made (do not re-open)

| Topic | Decision |
|---|---|
| Language strategy | **Pure Julia port.** No PythonCall/PyCall. The Python package stays where it is, untouched, as a *frozen reference oracle*: its outputs become test fixtures (§6). Rationale: the logic is ~1000 lines of numpy that ports 1:1 to `LinearAlgebra`; the only real dependency (cvxpy) is replaced by JuMP + Clarabel.jl, and Clarabel is the *same solver* the Python code uses by default, so results agree to solver tolerance (verified: 10 significant digits on the A-criterion, §2.1). A single process / type system / RNG / test suite is what the future adaptive loop needs. |
| SDP backend | `JuMP` + `Clarabel` (both pure Julia). `solve_design` takes an `optimizer` keyword (any `MOI` optimizer factory) so SCS/Hypatia/COSMO can be swapped in without code changes. **Clarabel must be run with `chordal_decomposition_enable = false`** (§2.1 — it crashes otherwise). |
| Estimator | The MLE of the paper's §"Quantum Parameter Estimation": minimize `−L^total(θ)` over the box `[0, θmax)ᴺ` in **θ-coordinates** with the paper's analytic gradient (corrected by the factor of 2 noted in §2.4 and generalized to both noise families through `dshrink`). Backend `Optim.jl`, `Fminbox(LBFGS())`. |
| Visualization | `GraphMakie` on top of `Makie`, delivered as a **package extension** (`ext/simQNTMakieExt.jl`, weakdeps `Makie` + `GraphMakie`) so the core package never loads Makie. Both `CairoMakie` (files/notebooks) and `GLMakie` (interactive) work. |
| Routing strategy | A property of the `Network`: `routing::Routing` ∈ `EulerTrail()`, `HadamardShield()`. Default depends on the noise family: `BitFlip → HadamardShield()`, `Depolarizing → EulerTrail()`. `HadamardShield` on a depolarizing network is an `ArgumentError` (the depolarizing channel has no fixed pure state; the trick does not exist). |
| "Protocol" | The runnable object is still called `Walk` (v1 type). A `Walk` gains a per-hop `shielded` flag. `probe(w)` counts **sensing** hops only — that is the vector the OED math sees. No new `Protocol` type. |
| Fisher-information convention | The OED layer works in the paper's bit-flip convention: `w(n) = 4Q²/(1−Q²)`, `F = w(n)(D⁻¹n)(D⁻¹n)ᵀ`, `D = diag(q)`. For depolarizing, `dq/dθ = −4/3` instead of `−2`, so `F_θ = fisher_scale(noise) · F_formula` with `fisher_scale(BitFlip) = 1`, `fisher_scale(Depolarizing) = 4/9`. Designs, certificates and efficiencies are scale-invariant and never need it; only `crb` (absolute θ-variance) applies it. |
| Criteria | `Symbol`s: `:A`, `:D`, `:E` (Python used strings). `Design.value` keeps Python's convention: `tr M⁻¹`, `−logdet M`, `1/λ_min M` respectively (a number to *minimize*). |
| Naming | snake_case, same names as the Python functions and the paper's Appendix A, except: Python `H(u)` → `info_profile(u)` (`H` is the Hadamard gate in QuantumSavory), `qfim_exact(A, q)` → `qfim(X, counts, q)` (never materialize `M` repeated rows), `to_protocol_matrix` → `protocol_matrix`, `Soloution` → `Experiment`, `solve_qnt` → `design_experiment`. |
| Random topologies | `random_graph(n, m, p; rng)`: Erdős–Rényi `G(n, p)` **conditioned on connectivity** by rejection sampling (`Graphs.erdos_renyi` + `is_connected`), `m` terminals drawn uniformly without replacement. Exact conditional distribution, ~20 lines; a spanning-tree construction was rejected because it changes the edge distribution. |
| Apportionment | Two functions, both kept: v1 `apportion(p, M)` (Hamilton, may give 0 shots) stays behind `simulate(net, X, p, M)`; Python's `efficient_apportionment(p, M)` (Pukelsheim–Rieder, ≥ 1 shot per support point) is what `protocol_matrix` / `design_experiment` use. |
| Python leftovers not ported | `main.py` (scratch), `solver_metrics`/`render_*_table` matplotlib table rendering (§9.3 replaces it with CSV + a text table), the unused `n_starts`/`rng` arguments of `column_generation`. |
| Version | Bump `Project.toml` to `0.2.0` in the last phase. |

---

## 1. Vocabulary (use these words in code, docs and tests)

- **Channel `i`**: an edge; index = position in the edge list (v1). `θᵢ`, `qᵢ = shrink(noise, θᵢ)`.
- **Probe `n ∈ ℤ₊ᴺ`**: the *sensing* traversal counts. This is the object the OED math optimizes.
- **Sensing hop**: a traversal in the computational basis — it accumulates channel noise and counts toward `probe(w)`.
- **Shielded hop** (bit flip only): a traversal inside an `H … H` sandwich. `|+⟩` is a fixed point of the bit-flip channel (`HXH = Z` acts trivially on `|0⟩`), so the hop is information-free and does **not** count toward `probe(w)`; it counts toward `transit(w)`.
- **Walk**: node sequence + per-hop shield flags. Starts and ends at terminals. This is the runnable protocol.
- **Routing**: how `compile` turns a probe into a walk. `EulerTrail` = v1 behaviour (every hop senses; feasibility = Euler condition). `HadamardShield` = sensing bounces stitched together by shielded shortest-path transits (every non-zero `n` is feasible on a connected network).
- **Design `ξ = (X, p)`**: candidate probe matrix `X` (`K × N`, rows are probes) with weights `p` on the simplex. An *approximate* design.
- **Protocol matrix / exact design**: support rows of `X` with integer shot counts summing to `M`.
- **Experiment**: design + budget `M` + rounded counts + certificate + CRB numbers; what you hand to `simulate`.
- **Result**: `(shots, zeros)` per row — the sufficient statistic (v1).
- **Estimate**: `θ̂` from a result (MLE).

---

## 2. Verified library facts (gotchas — follow exactly)

Versions used: Julia 1.12.6, JuMP 1.31.2, MathOptInterface 1.53.0, Clarabel 0.11.1,
Optim 2.3.2, Makie 0.24.15, CairoMakie 0.15.15, GraphMakie 0.6.6, NetworkLayout 0.4.10,
Graphs 1.15.0, QuantumSavory 0.7.2, QuantumClifford 0.11.8.

### 2.1 JuMP + Clarabel (the SDP)

1. **Clarabel's chordal decomposition crashes** in post-processing on these problems
   (`MethodError: getindex(::OrderedSet{Int64}, ::Int64)` inside `psd_complete!`). Always:
   ```julia
   model = Model(optimizer)                       # optimizer = Clarabel.Optimizer by default
   verbose || set_silent(model)
   optimizer === Clarabel.Optimizer && set_attribute(model, "chordal_decomposition_enable", false)
   ```
   (Only Clarabel knows that attribute; guard it as shown so other optimizers still work.)
2. The following formulation was run for all three criteria on the `star3_sweep` point 1
   box (`K = 3199`, `N = 3`) and gave `Φ_A = 0.2711177803` vs the Python fixture
   `0.2711177802869482`, with the same support and weights to 4 decimals:
   ```julia
   using LinearAlgebra, JuMP, Clarabel
   @variable(model, p[1:K] >= 0)
   @constraint(model, sum(p) == 1)
   M = Gs' * Diagonal(w ./ s) * Diagonal(p) * Gs     # affine N×N JuMP expression; Gs = G*S
   M = (M + M') / 2                                  # symmetrize the expression
   if crit == :A
       @variable(model, t[1:N])
       for j in 1:N
           Sj = S[:, j]
           @constraint(model, [M Sj; Sj' t[j]] in PSDCone())      # Schur complement LMI
       end
       @objective(model, Min, sum(t))
   elseif crit == :D
       @variable(model, ld)
       @constraint(model, [ld; 1; [M[i, j] for j in 1:N for i in 1:j]] in MOI.LogDetConeTriangle(N))
       @objective(model, Max, ld)                    # ld = logdet(M); Design.value = -logdet computed afterwards
   elseif crit == :E
       @variable(model, lam)
       @constraint(model, M - lam * Matrix(I, N, N) in PSDCone())
       @objective(model, Max, lam)
   end
   optimize!(model)
   ```
   `MOI.LogDetConeTriangle` is bridged automatically to PSD + exponential cones, which
   Clarabel supports. The upper-triangle order above (column-major, `i ≤ j`) is the one MOI
   expects.
3. Wall time on that oversized instance including JIT: A 10.6 s, D 4.3 s, E 2.1 s. In column
   generation `K ≤ N + max_rounds`, so each re-solve is well under a second after warm-up.
   Note the first solve in a session pays JIT; benchmarks must warm up first.
4. Status mapping (`termination_status(model)` → `Design.status::Symbol`):
   `OPTIMAL → :optimal`; `ALMOST_OPTIMAL | ITERATION_LIMIT | SLOW_PROGRESS | TIME_LIMIT`
   with `primal_status(model) != MOI.NO_SOLUTION → :optimal_inaccurate`; anything else, or an
   exception thrown by `optimize!` → `:solver_failed` (caught; the multiplicative fallback
   takes over exactly as in the Python code).

### 2.2 QuantumSavory / QuantumClifford (the shield)

5. `QC.sHadamard(1)` applied through the v1 fast path is exact and cheap:
   ```julia
   @inline function _clifford!(slot::RegRef, op)     # rename of v1 `_pauli!`; same body
       sref = slot.reg.staterefs[slot.idx]
       sref.state[] = QC.apply!(sref.state[], op)
       nothing
   end
   ```
   Measured: `_clifford!(slot, QC.sHadamard(1))` **28 ns** median; symbolic
   `apply!(slot, H)` 4.6 µs. Never use the symbolic gate in the hot loop.
6. Verified on fresh `|0⟩` registers: `H·X·H` then `project_traceout!(slot, Z)` returned
   `1` in 10 000/10 000 shots; `H` then `X` w.p. 0.3 then `H` gave `P₀ = 1.0` over 10⁵
   shots; a bare `H` then `Z`-measurement gave `P₀ = 0.503` (sanity: `|+⟩` is 50/50 in `Z`).
7. Julia soft scope (v1 gotcha 9) bit the verification script — keep every shot loop inside
   a function.

### 2.3 GraphMakie (visualization)

8. `graphplot!(ax, g; layout, node_color, node_size, nlabels, nlabels_align, elabels,
   elabels_fontsize, edge_color, edge_width, arrow_show, arrow_shift, curve_distance,
   curve_distance_usage)` all work as named, on both `SimpleGraph` and `SimpleDiGraph`.
9. **Edge order.** GraphMakie iterates `Graphs.edges(g)` (sorted by `(src, dst)`), which is
   *not* channel order. Build `chan_of = [edge_index[(min(src,dst), max(src,dst))] for e in
   collect(Graphs.edges(g))]` once and index every per-edge attribute vector through it.
10. **Positions once.** Compute `pos::Vector{Point2f}` once from the *network* graph and pass
    the same `layout = pos` to every view (`graphplot!` accepts a vector of points). Computing
    a spring layout on the sparse walk digraph collapses the picture (observed).
11. Per-edge colors with alpha must be a homogeneous vector of colorants:
    `Makie.to_color(:firebrick)` / `Makie.to_color((:gray, 0.3))`. A mixed vector of
    `Symbol`s and `(Symbol, Float)` tuples throws `MethodError: color(::Float32)`.
12. `linestyle` is per-plot, not per-edge. To draw shielded hops dashed, overlay **two**
    `graphplot!` calls at the same `pos`: one digraph of sensing hops (`:solid`, red), one
    of shielded hops (`:dash`, gray).
13. A `SimpleDiGraph` collapses repeated hops between the same ordered pair; label each
    directed edge with the comma-joined list of its step numbers (e.g. `"1,4"`), with
    `arrow_show = true, arrow_shift = :end, curve_distance = 0.15,
    curve_distance_usage = true` so `u→v` and `v→u` curve apart.
14. `NetworkLayout` is reachable inside the extension as `GraphMakie.NetworkLayout`
    (no third weakdep). `Spring(seed = 1)(g)` returns the position vector.
15. Extension mechanics: `function visualize end` (and `visualize!`) live in `src/`; the
    extension adds the methods. Define a catch-all fallback in `src/`
    (`visualize(args...; kw...) = error("visualize needs a Makie backend: `using CairoMakie` (or GLMakie) and `using GraphMakie`")`).
    Extension methods are more specific and win when loaded.

### 2.4 Optim (the estimator)

16. `optimize(f, g!, lower, upper, x0, Fminbox(LBFGS()), Optim.Options(g_tol = 1e-10, iterations = 500))`
    with the θ-coordinate negative log-likelihood and gradient of §4.11 recovered
    `θ = [0.05, 0.175, 0.3]` on the constrained star(3) A-design (`M = 10⁵`): mean
    `θ̂ = [0.05002, 0.17537, 0.29992]`, empirical `MSE = 1.04e-5` vs `CRB = 1.17e-5` over 200
    repetitions (ratio 0.89; the 200-rep MSE estimate itself has ≈ 10 % relative error). The
    analytic gradient matched central finite differences to all printed digits
    (`[89.5449, −213.6352, 985.2217]`). Script: `dev/prototypes/mle_optim.jl`.
17. **Paper erratum (tell the owner; do not silently "fix" the paper).** `oed_derivation.tex`
    §"Quantum Parameter Estimation" writes `∂_μ p = ½ ∂_μ Q = −½ · n_μ/(1−2θ_μ) · Q`. But
    `Q = ∏ (1−2θ_i)^{n_i}` gives `∂_μ Q = −2 n_μ Q/(1−2θ_μ)`, so `∂_μ p = −n_μ Q/(1−2θ_μ)`: the
    paper's gradient is missing a factor of 2 (check: one edge, `n = 1`, `p = 1 − θ`,
    `dp/dθ = −1`). A constant factor does not move the argmin, but a line search that trusts
    the gradient does care, so the package uses the corrected form.

### 2.5 Graphs.jl (random topologies)

18. `Graphs.erdos_renyi(n, p; rng = rng)` returns a `SimpleGraph`; `is_connected(g)`;
    `edges(g)` iterates `(src, dst)` with `src < dst` in lexicographic order. Measured
    acceptance rates of the connectivity rejection loop (2000 draws): `n=10, p=0.2 → 0.21`;
    `n=10, p=0.3 → 0.65`; `n=20, p=0.1 → 0.05`; `n=20, p=0.15 → 0.37`; `n=20, p=0.25 → 0.93`.
    So a `max_tries = 10_000` cap is generous even for sparse graphs.

---

## 3. Package layout (additions in **bold**)

```
simQNT.jl/
├── Project.toml                 + JuMP, Clarabel, Optim, LinearAlgebra, Statistics, Printf; [weakdeps] Makie, GraphMakie; [extensions]
├── README.md                    rewrite (§9.4)
├── OUTLINE.md                   v1 (keep)
├── OUTLINE_v2.md                this file
├── examples.ipynb               append sections 6–9 (§9.5)
├── src/
│   ├── simQNT.jl                includes + exports (§3.1)
│   ├── noise.jl                 + shrink, unshrink, fisher_scale, _clifford!, Routing types
│   ├── network.jl               + routing field / type parameter
│   ├── topologies.jl            + random_graph(n, m, p; rng, max_tries)
│   ├── walk.jl                  Hop.shielded, Walk(net, nodes; shielded), transit(w), show
│   ├── compile.jl               feasible(net, n); compile dispatch on routing; _compile_euler (v1), _compile_shield (new)
│   ├── simulate.jl              H sandwich around shielded hops; simulate(net, X, counts)
│   ├── runner.jl                (renamed from design.jl) apportion, simulate(net, X, p, M)
│   ├── **oed/model.jl**         bloch_length, weights, directions, info_matrix, qfim, qcrb, n_star, best_length, U_STAR, info_profile
│   ├── **oed/candidates.jl**    box_routes, suggest_caps, ray_prune, out_and_back_seed, identifiability, price_local
│   ├── **oed/design.jl**        Design, multiplicative_design, solve_design (JuMP), column_generation
│   ├── **oed/certificate.jl**   Certificate, sensitivity, certify
│   ├── **oed/support.jl**       prune, caratheodory_reduce, symvec, reduce_support, efficient_apportionment, protocol_matrix, efficiency
│   ├── **oed/closedform.jl**    closed_form_design, closed_form_routes, certify_closed_form
│   ├── **oed/experiment.jl**    Experiment, optimal_design, design_experiment, simulate(net, ex), crb
│   ├── **estimate.jl**          estimate (MLE), loglikelihood, loglikelihood_grad!
│   └── **show.jl**              Base.show for Design, Certificate, Experiment, Walk
├── **ext/simQNTMakieExt.jl**    visualize / visualize! methods, tree layout
├── test/
│   ├── runtests.jl              + new testsets
│   ├── oracle.jl                (test-only closed forms; unchanged)
│   ├── **fixtures/**            star3_sweep_summary.csv (copied), star3_sweep_routes.csv (copied), constrained_reference.csv (§6)
│   ├── test_*.jl                v1 files, edited where §7 says
│   ├── **test_routing.jl**      shield compile + simulate
│   ├── **test_oed_model.jl**, **test_oed_candidates.jl**, **test_oed_design.jl**, **test_oed_certificate.jl**, **test_oed_support.jl**, **test_oed_closedform.jl**, **test_oed_experiment.jl**
│   ├── **test_estimate.jl**
│   └── **test_visualize.jl**
├── **experiments/**             Project.toml (simQNT, CSV, DataFrames, PrettyTables, CairoMakie, GraphMakie) + performance_table.jl, shield_vs_euler.jl
├── benchmark/                   + new keys (§8)
└── ../SDP_solver/experiments/**export_fixtures.py**   (the ONLY change to the Python package)
```

### 3.1 Project.toml additions

```toml
[deps]
Clarabel      = "61c947e1-3e6d-4ee4-985a-eec8c727bd6e"
JuMP          = "4076af6c-e467-56ae-b986-b466b2749572"
LinearAlgebra = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
Optim         = "429524aa-4258-5aef-a3af-852621145aeb"
Printf        = "de0858da-6303-5e67-8744-51eddeeeb8d7"
Statistics    = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"

[weakdeps]
GraphMakie = "1ecd5474-83a3-4783-bb4f-06765db800d2"
Makie      = "ee78f7c6-11fb-53f2-987a-cfe4a2b5a57a"

[extensions]
simQNTMakieExt = ["Makie", "GraphMakie"]

[compat]
Clarabel = "0.11"
GraphMakie = "0.6"
JuMP = "1"
Makie = "0.24"
Optim = "2"
# (keep the v1 entries)

[extras]
CairoMakie = "13f3f980-e62b-5c42-98c6-ff1f3baf88f0"
GraphMakie = "1ecd5474-83a3-4783-bb4f-06765db800d2"
Test = "8dfed614-e22c-5e08-85e1-65c5234f0b40"

[targets]
test = ["Test", "CairoMakie", "GraphMakie"]
```

Verify the stdlib UUIDs against `~/.julia/environments/v1.12/Manifest.toml` (or
`Pkg.dependencies()`), as v1 did. `Random` is already a dep.

### 3.2 Exports (final list — nothing else)

```julia
export Network, BitFlip, Depolarizing, EulerTrail, HadamardShield,
       Walk, compile, feasible, probe, transit,
       simulate, estimate, crb,
       star, path, dumbbell, full_tree, random_graph,
       InfeasibleProbeError,
       # OED
       Design, Certificate, Experiment,
       shrink, unshrink, bloch_length, weights, directions, info_matrix, qfim, qcrb, n_star,
       closed_form_design, out_and_back_seed, identifiability,
       solve_design, multiplicative_design, column_generation,
       certify, sensitivity, prune, reduce_support, protocol_matrix, efficiency,
       optimal_design, design_experiment,
       # visualization (methods live in the extension)
       visualize, visualize!
```

---

## 4. Types and functions (exact signatures)

### 4.1 `src/noise.jl` (additions)

```julia
shrink(::BitFlip, θ)        = 1 - 2θ            # scalar; broadcast for vectors
shrink(::Depolarizing, θ)   = 1 - 4θ/3
unshrink(::BitFlip, q)      = (1 - q) / 2        # inverse
unshrink(::Depolarizing, q) = 3(1 - q) / 4
dshrink(::BitFlip, θ)       = -2.0               # dq/dθ (constant for both families; keep the θ argument for future models)
dshrink(::Depolarizing, θ)  = -4/3
fisher_scale(noise)          = dshrink(noise, 0.0)^2 / 4     # BitFlip 1, Depolarizing 4/9 — see §0

abstract type Routing end
struct EulerTrail     <: Routing end
struct HadamardShield <: Routing end
default_routing(::BitFlip)      = HadamardShield()
default_routing(::Depolarizing) = EulerTrail()
supports_shield(::BitFlip) = true
supports_shield(::NoiseModel) = false
```

Move `shrink` out of `test/oracle.jl` into `src/` (v1 §9 said this is the seam);
`test/oracle.jl` keeps only `P0` and `zscore`, now written against `simQNT.shrink`.
Rename `_pauli!` → `_clifford!` (body unchanged; it was never Pauli-specific).

### 4.2 `src/network.jl`

```julia
struct Network{NM<:NoiseModel, R<:Routing}
    noise::NM
    routing::R
    # ... all v1 fields unchanged ...
end
Network(edges, terminals, θ; noise::NoiseModel = BitFlip(), routing::Routing = default_routing(noise))
```

Add one derived field `channel_reachable::BitVector` (channel `i` lies in a connected component that
contains a terminal; one BFS from the terminal set at construction). `feasible` under `HadamardShield`
and `identifiability` read it instead of re-running BFS. Extra validation: `routing isa HadamardShield && !supports_shield(noise)` →
`ArgumentError("HadamardShield requires bit-flip noise")`. `show`:
`Network{BitFlip, HadamardShield}: 5 nodes, 4 channels, 4 terminals`.
Accessor `routing(net) = net.routing`.

### 4.2b `src/topologies.jl` — random connected topologies

```julia
random_graph(n::Integer, m::Integer, p::Real; rng::AbstractRNG = Random.default_rng(), max_tries::Integer = 10_000)
    -> (edges::Vector{Tuple{Int,Int}}, terminals::Vector{Int})
```

- Nodes are labelled `0:n-1` like every other builder. Validation (`ArgumentError`):
  `n ≥ 2`, `1 ≤ m ≤ n`, `0 < p ≤ 1` (`p == 0` can never be connected).
- Loop up to `max_tries`: `g = erdos_renyi(n, p; rng)`; accept the first `is_connected(g)`.
  Otherwise `ArgumentError("no connected G($n, $p) in $max_tries draws; increase p")`.
  Rejection keeps the exact `G(n,p) | connected` law (§0).
- `edges = [(src(e) - 1, dst(e) - 1) for e in Graphs.edges(g)]` — lexicographic, `u < v`;
  the position in this vector is the channel index, as always.
- `terminals = sort(shuffle(rng, 0:n-1)[1:m])`. Draw the graph first, then the terminals,
  so the `rng` stream is documented and reproducible.
- Every returned pair constructs a valid `Network` for both noise families (connected ⇒
  every node appears in some edge, every channel is reachable from every terminal ⇒
  `identifiability(...).identifiable == true` and `channel_reachable` all true).

### 4.3 `src/walk.jl`

```julia
struct Hop
    from::Int; to::Int; channel::Int
    shielded::Bool
end
struct Walk
    nodes::Vector{Int}
    hops::Vector{Hop}
    probe::Vector{Int}      # SENSING counts per channel
    transit::Vector{Int}    # SHIELDED counts per channel
end
Walk(net::Network, nodes; shielded::AbstractVector{Bool} = falses(length(nodes) - 1))
probe(w) = w.probe;  transit(w) = w.transit;  Base.length(w) = length(w.hops)
nshielded(w) = count(h -> h.shielded, w.hops)
```

Validation adds: `length(shielded) == length(nodes) - 1`; any `true` requires
`supports_shield(net.noise)` (`ArgumentError("shielded hops need bit-flip noise")`). Shielded
hops are allowed on an `EulerTrail` network when the user builds the `Walk` by hand — routing
only governs what `compile` produces.

`show`: sensing hop `→`, shielded hop `⇢`:
`Walk: 1 → 0 ⇢ 5 ⇢ 0 → 1  (4 hops, 2 shielded)`. With zero shielded hops print exactly the
v1 string (existing tests match on it).

### 4.4 `src/compile.jl`

```julia
feasible(net::Network, n::AbstractVector{<:Integer}) -> Bool      # never throws on well-formed input; O(N + V)
compile(net::Network, n::AbstractVector{<:Integer}) -> Walk       # throws InfeasibleProbeError with a reason
```

Both dispatch on `net.routing`:

- `EulerTrail`: factor the v1 body into `_euler_check(net, n) -> (ok::Bool, start::Int, why::String)`
  (connectivity, parity, terminal conditions) used by both `feasible` (returns `ok`) and
  `compile` (throws `why`); Hierholzer unchanged. Every hop `shielded = false`.
- `HadamardShield`: `feasible` = the support is non-empty and every support edge is reachable
  from some terminal. `compile` = **sensing bounces stitched by shielded shortest-path
  transits**, deterministic:

  ```
  g = net.graph (internal vertices); dist/paths via dijkstra_shortest_paths(g, s) (unit
  weights) memoized per source s within the call; path(s,t) = enumerate_paths(state_s, t).
  1. Validate n as in v1 (ArgumentError for malformed; InfeasibleProbeError("probe has no traversals") for zero).
  2. S = support channels; ends(i) = (iu, iv) internal endpoints.
  3. Start: over all terminals t and all support endpoints a, pick (t, a) minimizing dist(t, a);
     ties → smaller label(t), then smaller label(a).  dist == typemax anywhere needed below →
     InfeasibleProbeError("channel i is not reachable from any terminal").
     cur = t; nodes = [t]; shielded = Bool[]
  4. remaining = S (Vector, sorted). while !isempty(remaining):
       pick (i, a) over i ∈ remaining, a ∈ ends(i) minimizing dist(cur, a);
       ties → smaller i, then smaller label(a).
       append path(cur, a)[2:end] to nodes, each flagged shielded = true
       b = other endpoint of i
       for k in 1:n[i]: append (isodd(k) ? b : a), flagged shielded = false      # bounce
       cur = last(nodes); remove i
  5. t_end = terminal minimizing dist(cur, t); ties → smaller label.
     append path(cur, t_end)[2:end], shielded = true   (empty if cur is already a terminal)
  6. return Walk(net, labels(nodes); shielded)
  ```
  Post-conditions (assert in tests): `probe(w) == n`; `sum(transit(w)) == nshielded(w)`;
  first/last node terminals. Consecutive shielded hops: the H between them cancels
  mathematically; do **not** optimize this away in `compile` — the simulator handles it
  (§4.5). Transit is free in information and costs ~0.5 µs/hop in simulation, so ordering
  heuristics beyond nearest-neighbor are not worth code.

`InfeasibleProbeError` and the `ArgumentError`/`InfeasibleProbeError` split are unchanged.

### 4.5 `src/simulate.jl`

`ops = (X = QC.sX(1), Y = QC.sY(1), Z = QC.sZ(1), H = QC.sHadamard(1))`. Hot loop:

```julia
@inbounds for h in hops
    if h.shielded
        _clifford!(slots[h.from], ops.H)                                   # node `from` rotates to |±⟩
        apply_channel!(rng, noise, slots[h.from], θ[h.channel], ops)       # channel still fires — it just has no effect
        QuantumSavory.swap!(slots[h.from], slots[h.to])
        _clifford!(slots[h.to], ops.H)                                     # node `to` rotates back
    else
        apply_channel!(rng, noise, slots[h.from], θ[h.channel], ops)
        QuantumSavory.swap!(slots[h.from], slots[h.to])
    end
end
```

Per-hop sandwich (2 H per shielded hop, ≈ 60 ns) is the implementation; do not add
enter/leave-shield bookkeeping. The closed form `P₀ = ½(1 + Q(probe(w)))` holds with
`probe(w)` = sensing counts, which is the test.

New method, exact per-row shot counts (no apportioning):

```julia
simulate(net::Network, X::AbstractMatrix{<:Integer}, counts::AbstractVector{<:Integer}; rng) -> (shots = counts, zeros)
```

`simulate(net, X, p, M)` (v1, `runner.jl`) becomes a one-liner over it via `apportion`.

### 4.6 `src/oed/model.jl` — port of `bit_flip.py` (topology-free; all take `q`)

```julia
const U_STAR = 1.5936242600400400                # root of u + 2exp(-u) = 2
info_profile(u) = u^2 / expm1(u)                 # Python H(u)
n_star(q) = U_STAR ./ (2 .* log.(1 ./ q))        # continuous optimum (vector); == 0.7968121 / -log(q)
best_length(qᵢ::Real; cap = nothing) -> Int      # integer maximizer of info_profile(2 n log(1/qᵢ)); cap as in Python
bloch_length(X, q) = exp.(X * log.(q))           # Q(n) per row; X is K×N (a single probe is a 1×N matrix or use bloch_length(n', q))
weights(X, q; eps = 1e-12)                       # 4Q²/(1−Q²); throw ArgumentError naming rows with Q² ≥ 1 − eps (Python raises)
directions(X, q) = X ./ q'                       # G, K×N
info_matrix(p, X, q) = (G = directions(X, q); u = p .* weights(X, q); Symmetric(G' * (u .* G)))
qfim(X, counts, q) = info_matrix(Float64.(counts), X, q)     # total QFIM of an exact design (Python qfim_exact on repeated rows)
qcrb(X, counts, q) = tr(inv(qfim(X, counts, q)))
```

`weights` on a `1×N` probe works because everything is row-wise; add a convenience
`weights(n::AbstractVector, q) = weights(reshape(n, 1, :), q)[1]` (same for `bloch_length`).

### 4.7 `src/oed/candidates.jl` — port of `probe_generation.py`

```julia
box_routes(caps::AbstractVector{<:Integer}; total_max = nothing) -> Matrix{Int}    # Iterators.product, drop zero row; row order = Python's itertools.product order (last index fastest)
box_routes(N::Integer, cap::Integer; kw...) = box_routes(fill(cap, N); kw...)
suggest_caps(q; safety = 2.5) = max.(1, ceil.(Int, safety .* n_star(q)))
ray_prune(X, q) -> Vector{Int}                   # indices to keep (sorted), gcd-primitive direction, keep max score s = w·‖g‖²
out_and_back_seed(net::Network) -> Matrix{Int}   # one row per channel reachable from a terminal; BFS from the terminal set to the nearer endpoint; every used edge +2; drop unreachable channels
identifiability(net::Network; q = fill(0.9, N)) -> (rank, identifiable::Bool, unreachable::Vector{Int}, null_basis::Matrix{Float64})
price_local(net::Network, q, M::AbstractMatrix, starts; iters = 400) -> (n::Union{Nothing,Vector{Int}}, ψ::Float64)
```

`out_and_back_seed`/`identifiability` take a `Network` (Python took `edges, terminals`);
BFS uses `net.graph` and `net.isterminal`. Seed rows are Euler-feasible by construction and
also shield-feasible, so they seed both routings.

`price_local` hill-climbs `ψ(n) = w(n)·nᵀBn`, `B = D⁻¹M⁻²D⁻¹` — the A-sensitivity. (Python
always uses the A-form here even for D; keep that, it is only a pricing heuristic.) Move set
depends on routing:

- `EulerTrail`: `±2eᵢ`, `±(eᵢ+eⱼ)` for `i<j` (Python's list, same order).
- `HadamardShield`: `±eᵢ` first, then the `EulerTrail` set. (With no parity constraint the
  unit moves are what reach odd counts such as `3e₃`.)

A move is accepted only if all entries stay `≥ 0`, `sum > 0` and `feasible(net, m)`.
First-improvement, `iters` outer sweeps, over every start; return the best `(n, ψ)`, or
`(nothing, -Inf)` if no start was feasible. Deterministic.

### 4.8 `src/oed/design.jl` — port of `convex_solver.py`

```julia
struct Design
    p::Vector{Float64}; X::Matrix{Int}; q::Vector{Float64}
    criterion::Symbol; value::Float64; status::Symbol
    support::Vector{Int}                          # indices with p > 1e-6 (Python)
end
info_matrix(d::Design) = info_matrix(d.p, d.X, d.q)
table(d::Design; tol = 1e-4) -> Vector{NamedTuple{(:probe, :p, :Q)}}    # heaviest first
criterion_value(criterion::Symbol, M) -> Float64   # :A tr(inv(M)), :D -logdet(M), :E 1/eigmin(M)   (Python's phi dict; one place)

multiplicative_design(X, q, criterion::Symbol; iters = 1000, tol = 1e-6, p0 = nothing) -> (p, gap)
solve_design(X, q, criterion::Symbol = :A; scale = true, verbose = false,
             optimizer = Clarabel.Optimizer, constraints = nothing) -> Design
column_generation(net::Network, q, seed::AbstractMatrix{<:Integer}, criterion::Symbol = :A;
                  max_rounds = 80, verbose = false, optimizer = Clarabel.Optimizer) -> (Design, rounds::Int)
```

Port the Python bodies line by line, including every comment block about preconditioning
(global trace scaling `s`, congruence `S = diag(M₀)^{-1/2}` from a 300-iteration
multiplicative warm start for `:A`/`:D`, identity for `:E`), the `cond(M0) > 1e6 → :sdp_skipped`
gate, the try/catch → `:solver_failed`, and the multiplicative polish/rescue with its
`gap > 1e-6` test. `constraints`, if given, is `f(model, p)` that adds JuMP constraints;
`rescue` is only allowed when `constraints === nothing` (as in Python).

`column_generation`: greedy rank-revealing selection of `N` seed rows by descending
`w·‖g‖²` (`rank` via `LinearAlgebra.rank(…; atol = 1e-9)`), `RuntimeError` → throw
`ArgumentError("seed routes span only k/N directions")`, the dynamic-range `@warn` at
`1e10`, then the pricing loop using `price_local(net, …)` with the Python `starts` update
(`last 20 rows of X` + first 20 of the previous starts). Use `@warn` where Python uses
`warnings.warn`.

### 4.9 `src/oed/certificate.jl` and `src/oed/support.jl`

```julia
struct Certificate
    criterion::Symbol; bound::Float64; max_sensitivity::Float64; gap::Float64; relative_gap::Float64
    efficiency_bound::Float64; certified::Bool; argmax_route::Vector{Int}; support_sensitivities::Vector{Float64}
end
sensitivity(p, X, q, criterion::Symbol = :A; X_scan = nothing) -> Vector{Float64}
certify(d::Design; tol = 1e-4, X_scan = nothing) -> Certificate        # :A and :D only (ArgumentError otherwise)

prune(d::Design; tol = 1e-4) -> Design                                  # never below identifiability (Python's add-back loop)
caratheodory_reduce(p_sup, atoms; tol = 1e-12) -> (p, idx)              # with the row-scaled SVD null vector and the projection step — port the two "learned the hard way" notes verbatim
symvec(mats) ; reduce_support(d; tol = 1e-4) -> Design
efficient_apportionment(p, M::Integer) -> Vector{Int}                    # Pukelsheim–Rieder; ArgumentError if M < length(p)
protocol_matrix(d::Design, M::Integer) -> (X = d.X[d.support, :], counts::Vector{Int})
efficiency(d::Design, X, counts) = (d.value / sum(counts)) / qcrb(X, counts, d.q)
```

### 4.10 `src/oed/closedform.jl` — port of `unconstrained.py`

```julia
closed_form_design(q; caps = nothing, criterion::Symbol = :A) -> Design   # status = :closed_form, support = 1:N, X = diag(best lengths)
closed_form_routes(q; caps = nothing) = closed_form_design(q; caps).X
certify_closed_form(q; caps = nothing, X = nothing) -> (max_ratio, argmax_route, lengths, certified)
```

Keep the proof comment from the Python docstring — it is the justification for skipping
the SDP under `HadamardShield`.

### 4.11 `src/oed/experiment.jl` and `src/estimate.jl` — the end-to-end API

```julia
optimal_design(net::Network; θ = net.θ, criterion = :A, kwargs...) -> Design
    # HadamardShield → closed_form_design(shrink.(net.noise, θ); criterion)     (no solver)
    # EulerTrail     → column_generation(net, q, out_and_back_seed(net), criterion; kwargs...)[1]
    # θ is the NOMINAL parameter the design is optimized at; defaults to the true θ (oracle design).
    # This keyword is the adaptive-tomography seam: a future loop passes θ = θ̂.

struct Experiment
    θ0::Vector{Float64}; criterion::Symbol; M::Int
    design::Design; pruned::Design; certificate::Certificate
    X::Matrix{Int}; counts::Vector{Int}          # exact design (rows of pruned.X on the support)
    crb_relaxed::Float64                          # design.value / M   (bit-flip-convention units, see crb below)
    crb_exact::Float64                            # qcrb(X, counts, q)
    efficiency::Float64                           # crb_relaxed / crb_exact
end
design_experiment(net::Network, M::Integer; θ = net.θ, criterion = :A, kwargs...) -> Experiment
    # optimal_design → prune → certify(design) → protocol_matrix(pruned, M) → efficiency; mirrors Python solve_qnt.
    # certify on the closed-form design: run certify_closed_form over box_routes(suggest_caps(q)) only when the
    # box has ≤ 10^5 rows (prod(caps .+ 1)); otherwise rely on the theorem and use certify(design) on its own
    # support. Store a Certificate either way (from the closed-form tuple: bound = 1, max_sensitivity = max_ratio,
    # gap = max_ratio - 1, efficiency_bound = min(1, 2 - max_ratio), argmax_route, support_sensitivities = ones).

simulate(net::Network, ex::Experiment; rng) = simulate(net, ex.X, ex.counts; rng)
crb(net::Network, X, counts; θ = net.θ) = qcrb(X, counts, shrink.(net.noise, θ)) / fisher_scale(net.noise)   # tr(F_θ⁻¹) in θ units
crb(net::Network, ex::Experiment; θ = net.θ) = crb(net, ex.X, ex.counts; θ)

estimate(net::Network, X, shots, zeros; ℓmax = 50.0) -> Vector{Float64}   # θ̂ (MLE)
estimate(net::Network, ex::Experiment, result) = estimate(net, ex.X, result.shots, result.zeros)
```

Estimator — the paper's MLE, in the paper's notation (`A` = protocol/probe matrix, `T_i` shots,
`k_i` zeros; here `X`, `shots`, `zeros`). Work in **θ-coordinates** (verified §2.4, script
`dev/prototypes/mle_optim.jl`):

```julia
q = shrink.(noise, θ);  Q = exp.(X * log.(q));  p = (1 .+ Q) ./ 2                       # per-probe P₀
loglikelihood(net, θ, X, shots, zeros) = Σᵢ zerosᵢ·log(pᵢ) + (shotsᵢ − zerosᵢ)·log(max(1 − pᵢ, 1e-300))   # binomial constant dropped
# paper eq. (gradient of L^total), with the factor-2 correction of §2.4 item 17 and q' = dshrink:
#   ∂_μ L = Σᵢ (X_iμ · q'_μ / q_μ) · Qᵢ · ( zerosᵢ/(1+Qᵢ) − (shotsᵢ − zerosᵢ)/(1−Qᵢ) )
loglikelihood_grad!(g, net, θ, X, shots, zeros):
    c  = @. Q * (zeros / (1 + Q) - (shots - zeros) / max(1 - Q, 1e-300))               # per-probe factor
    g .= (X' * c) .* (dshrink.(noise, θ) ./ q)
estimate minimizes f(θ) = −loglikelihood with g!(g, θ) = −loglikelihood_grad! over the box
    lower = zeros(N), upper = fill(θmax(noise) − 1e-9, N)         (q > 0 strictly)
    start θ₀: Q̂ᵢ = clamp(2·zerosᵢ/shotsᵢ − 1, 1e-3, 1 − 1e-3);  ℓ₀ = clamp.(X \ (−log.(Q̂)), 1e-6, 50);
              θ₀ = clamp.(unshrink.(noise, exp.(−ℓ₀)), 1e-6, θmax − 1e-6)        (least squares in log space, as a warm start only)
    Optim.optimize(f, g!, lower, upper, θ₀, Fminbox(LBFGS()), Optim.Options(g_tol = 1e-10, iterations = 500))
```

`estimate` returns `Optim.minimizer(res)`; expose `loglikelihood` and `loglikelihood_grad!`
(unexported) so tests can finite-difference the gradient. Rows with `shots == 0` are dropped
before fitting. `X` must have rank `N` (else `ArgumentError("design is not identifiable")`).
For a diagonal single-edge design the MLE has the closed form
`θ̂ᵢ = unshrink(noise, (2zᵢ/Mᵢ − 1)^{1/nᵢ})` — a test oracle, not a code path.

### 4.12 `src/show.jl`

`Base.show(io, ::MIME"text/plain", d::Design)` prints Python's `print_design` table (one
probe per row, `p`, `Q`), header `Design (:A, optimal): 3 support probes, value = 1.17396`.
`Certificate`: Python `print_certificate` two lines. `Experiment`: Python `print_sol` layout
(θ₀ · full design · pruned design · protocol counts · certificate · `M`, relaxed CRB, exact
CRB, efficiency). Use `Printf`.

### 4.13 `ext/simQNTMakieExt.jl`

```julia
visualize(net::Network; layout = :tree, size = (500, 400), kwargs...) -> Makie.Figure
visualize(net::Network, n::AbstractVector{<:Integer}; layout = :tree, kwargs...) -> Figure          # probe view
visualize(net::Network, w::Walk; layout = :tree, kwargs...) -> Figure                                # protocol view
visualize(net::Network, d::Design; tol = 1e-4, layout = :tree, ncols = 3, kwargs...) -> Figure       # small multiples of the support probes, titled "p = 0.569  Q = 0.160"
visualize!(ax::Makie.Axis, net, x...; kwargs...)                                                     # in-place versions; visualize builds a Figure/Axis and calls these
layout_positions(net::Network, layout) -> Vector{Makie.Point2f}
```

Views (all verified in §2.3; the three-panel prototype is `dev/prototypes/graphmakie_views.jl`, output `graphmakie_views.png`):

- **network**: terminals `:seagreen`, interior `:lightgray`, node labels = user labels,
  edge labels `"i: θ=0.05"`, edges `:steelblue`.
- **probe**: edges with `nᵢ > 0` in `:firebrick`, width `1 + 2nᵢ`, label `"n=nᵢ"`; other
  edges `(:gray, 0.3)`.
- **protocol**: faded network underneath, then two digraph overlays at the same positions:
  sensing hops solid `:firebrick`, shielded hops dashed `:gray`; every directed edge labelled
  with its step numbers; arrows at the end; curved so opposite directions separate.
- **design**: one probe view per support row (heaviest first) in a grid.

`layout` accepts `:tree` (default; port of Python `_tree_layout`: BFS tree from the smallest
label, `x` = leaf-counter average, `y = −depth` — identical to the Python picture for every
builder), any `NetworkLayout` algorithm instance (e.g. `GraphMakie.NetworkLayout.Spring(seed=1)`),
or a precomputed `Vector{Point2f}`. Hide decorations and spines. Return the `Figure` so
`save("x.png", fig)` works.

---

## 5. Reference values

### 5.1 Closed-form / unconstrained (from `../SDP_solver/data/star3_sweep_*.csv`, copy both into `test/fixtures/`)

Each row of `star3_sweep_summary.csv` is an A-optimal design over `box_routes([cap_1, cap_2, cap_3])`
for `θ = (θ_1, θ_2, θ_3)`; the `support` column lists `n:p` triples; `phi` is `Φ_A`. Because
the box is unconstrained, these are exactly what `closed_form_design(q; caps)` must reproduce.
Parse the CSV with `split(line, ',')` (no CSV.jl in the core test target); the `support`
column is quoted and contains commas — split on `" | "` after stripping the quotes.

### 5.2 Constrained (`EulerTrail`) references, produced by the Python solver on 2026‑09‑20

`θ = round.(range(0.05, 0.30, length = N), digits = 4)`, A-criterion, column generation from
`out_and_back_seed`, then `prune`; `qcrb` is for `to_protocol_matrix(pruned, 1000)`.

| instance | `θ` | `Φ_A` | pruned support `(n : p)` | `Φ_D` (−logdet) | `qcrb(M=1000)` |
|---|---|---|---|---|---|
| `star(3)` | `[0.05, 0.175, 0.3]` | `1.173960536` | `[0,0,2]:0.569406`, `[0,2,0]:0.321738`, `[8,0,0]:0.108856` | `−3.755464758` | `0.001173961349` |
| `path(4)` | `[0.05, 0.175, 0.3]` | `1.460714125` | `[0,0,2]:0.510465`, `[2,2,0]:0.369156`, `[8,0,0]:0.120379` | `−2.913520318` | `0.001460719503` |
| `dumbbell(2,2)` | `[0.05, 0.1125, 0.175, 0.2375, 0.3]` | `3.806277823` | `[2,0,0,0,2]:0.392163`, `[0,0,0,2,0]:0.234625`, `[0,0,2,0,0]:0.178681`, `[0,4,0,0,0]:0.128375`, `[8,0,0,0,0]:0.066157` | `−2.498389338` | `0.003806299547` |
| `full_tree(2,2)` | `[0.05, 0.1, 0.15, 0.2, 0.25, 0.3]` | `4.587294204` | `[0,0,0,0,0,2]:0.288052`, `[0,0,0,0,2,0]:0.226036`, `[0,0,0,2,0,0]:0.181497`, `[0,0,2,0,0,0]:0.145359`, `[0,4,0,0,0,0]:0.103988`, `[8,0,0,0,0,0]:0.055068` | `−2.454389892` | `0.004587305119` |

All four had `efficiency_bound = 1.00000000` and converged in 2–3 pricing rounds.

### 5.3 Shield (unconstrained) closed form on the same `θ`

| instance | `Φ_A` (closed form) | best lengths | `p` |
|---|---|---|---|
| `star(3)` / `path(4)` | `0.8552624938` | `[8, 2, 1]` | `[0.127535, 0.376946, 0.495519]` |
| `dumbbell(2,2)` | `2.547050763` | `[8, 3, 2, 1, 1]` | `[0.073903, 0.153885, 0.218429, 0.266645, 0.287138]` |
| `full_tree(2,2)` | `3.732609224` | `[8, 4, 2, 2, 1, 1]` | `[0.061048, 0.11528, 0.161144, 0.201206, 0.224127, 0.237194]` |

So on the dumbbell the shield lowers the A-optimal CRB by 33 % (3.81 → 2.55) — use this as
the README headline example.

### 5.4 Universal constants (paper)

`n_i* ≈ 0.7968121 / (−ln qᵢ)`; at the optimum `Q* ≈ 0.451`, `P₀* ≈ 0.7254` for every `θᵢ`.

### 5.5 Fixture export script (Python; the only edit to `SDP_solver/`)

`SDP_solver/experiments/export_fixtures.py`: for the four instances in §5.2 and criteria
`A`, `D`, write `simQNT.jl/test/fixtures/constrained_reference.csv` with columns
`instance,criterion,N,theta,phi,n_support,support,eff_bound,qcrb_1000` (`theta` and
`support` `|`-joined). Run it as `.venv/bin/python experiments/export_fixtures.py` from `SDP_solver/`
(`from src import *`, like `experiments/summary_table.py`). If the venv does not run, hard-code the §5.2 table in the tests instead
and say so in the commit message.

---

## 6. Test plan (every item is a `@test` / `@test_throws`; statistical tests use fixed `Xoshiro` seeds and `|z| < 4.5` as in v1)

### Edits to v1 tests
- Every v1 test that relies on Euler *infeasibility* on a bit-flip network
  (`test_compile.jl` lines 12–14, 23–24, 40; `test_design.jl` line 23; the random
  round-trip property) must construct the network with `routing = EulerTrail()`. Also add
  the mirror assertion: the same probes are `feasible` and `compile` on the default
  (`HadamardShield`) network.
- `test_walk.jl`: `show(w)` unchanged for unshielded walks; add a shielded case.
- `test/oracle.jl`: use `simQNT.shrink`; delete the local definitions.

### `test_topologies.jl` (additions)
- `random_graph(10, 3, 0.3; rng = Xoshiro(1))` is deterministic (call twice, equal); returns
  labels within `0:9`, every label present in some edge, `u < v` and lexicographic order,
  no duplicates, 3 sorted distinct terminals; `Network(edges, terminals, 0.1)` constructs for
  both noise families; `is_connected(net.graph)`; `identifiability(net).identifiable`.
- 50 seeded draws of `random_graph(8, 2, 0.35)`: all connected, `ne ≥ 7`.
- `@test_throws ArgumentError`: `n = 1`; `m = 0`; `m = n + 1`; `p = 0`; `p = 1.5`;
  `random_graph(20, 3, 0.01; max_tries = 5)` (fails to connect).
- `random_graph(4, 4, 1.0)` is `K₄` with all nodes terminals: `edges == [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]`.

### `test_routing.jl`
- `Network(...)` default routing: `BitFlip → HadamardShield`, `Depolarizing → EulerTrail`;
  `Network(…; noise = Depolarizing(), routing = HadamardShield())` → `ArgumentError`.
- `Walk(net, [0,1,2,3]; shielded = [true,false,true])` on `path(4)`: `probe == [0,1,0]`,
  `transit == [1,0,1]`, `nshielded == 2`, `show` contains `⇢`; wrong `shielded` length →
  `ArgumentError`; shielded hop on a depolarizing network → `ArgumentError`.
- `compile` under the shield, literal expectations:
  - `star(3)`, `[1,0,0]` → `nodes == [1,0,1]`, shielded `[false,true]`, `probe == [1,0,0]`.
  - `star(3)`, `[0,0,3]` → `[3,0,3,0,1]`, shielded `[false,false,false,true]` (after the third bounce the qubit is at hub `0`; terminals 1,2,3 tie at distance 1 → smallest label `1`).
  - `star(3)`, `[1,1,1]` → `[1,0,2,0,3]`, shielded `[false,false,true,false]`.
  - `path(4)`, `[0,1,0]` → `[0,1,2,3]`, shielded `[true,false,true]`.
  - `path(4)`, `[0,2,0]` → `[0,1,2,1,0]`, shielded `[true,false,false,true]`.
  - `dumbbell(2,2)`, `[0,0,0,0,1]` (the bridge once) → `[1,0,5,3]`, shielded `[true,false,true]`.
  - a disconnected network (`[(0,1),(2,3)]`, terminals `[0]`), `[0,1]` →
    `InfeasibleProbeError`; `feasible(...) == false`.
- Property (fixed seed, ≥ 200 random `n` with entries `0:4` over `star(5)`, `path(6)`,
  `dumbbell(3,2)`, `full_tree(2,3)` **and** `random_graph(12, 3, 0.25; rng)` for five seeds):
  `feasible == true`; `probe(compile(net, n)) == n`; endpoints terminals; `compile`
  deterministic; `Walk(net, w.nodes; shielded = …)` re-validates. Also extend the v1
  `EulerTrail` random-walk round-trip property in `test_compile.jl` to the same random graphs.
- Statistical (`M = 200_000`): `path(4)`, `θ = [0.3,0.1,0.2]`: all-shielded walk
  `Walk(net,[0,1,2,3]; shielded = trues(3))` → `zeros == M` exactly (deterministic);
  `n = [0,1,0]` compiled under the shield → `P₀ = ½(1 + 0.8)`; `star(3)`, `θ = 0.3` on all
  edges, `n = [0,0,3]` → `P₀ = ½(1 + 0.4³)`. Same `n` under `EulerTrail` on the same
  topology throws `InfeasibleProbeError` (documents what the shield buys).
- `simulate(net, X, counts)` returns `shots == counts` and runs each row exactly that many
  times (check `rng` consumption by comparing against a manual loop with the same seed).

### `test_oed_model.jl`
- `shrink`/`unshrink` round trip for both noise families; `fisher_scale` values.
- `bloch_length([8 0 0], [0.9,0.9,0.9]) ≈ 0.9^8`; `weights` throws on a zero row.
- `n_star([0.9]) ≈ 7.5628` (`0.7968121/−log 0.9`) and `best_length(0.9) == 8`;
  `best_length(0.9; cap = 5) == 5`.
- Magic numbers: for `θ ∈ (0.01, 0.05, 0.1, 0.2, 0.3)`, `Q = q^best_length(q)` lies in
  `[0.35, 0.52]` (integer rounding: `θ = 0.2` gives `n = 2`, `Q = 0.36`) and the *continuous* optimum gives `exp(−U_STAR/2) ≈ 0.4508`.
- `qfim(X, counts, q)` equals `info_matrix(counts, X, q)`; `qcrb` of the §5.2 star(3)
  protocol (`counts = efficient_apportionment(p, 1000)`) `≈ 0.001173961349` (rtol 1e-6).

### `test_oed_candidates.jl`
- `box_routes([1,1]) == [0 1; 1 0; 1 1]` (Python order); `total_max` filter; `suggest_caps`.
- `out_and_back_seed`: `star(3) → 2I`; `path(4) → [2 0 0; 2 2 0; 0 0 2]` (the BFS queue is seeded with all terminals in sorted order, so edge `(2,3)` is hit from terminal `3` directly — replicate Python's multi-source deque exactly); `dumbbell(2,2)`
  bridge row `== [2,0,0,0,2]`; a channel in a terminal-free component is omitted and
  `identifiability` reports it with `rank < N`.
- `ray_prune` on `box_routes([4,4])` keeps exactly one of `[1,1],[2,2],[3,3],[4,4]`.
- `price_local` on `star(3)`, `EulerTrail`, starting from `2I` with `M` from the uniform
  seed design, returns a feasible probe with `ψ ≥` the best start; under `HadamardShield`
  from start `[2,0,0]` with `θ = 0.3` on edge 1 it reaches an odd count (`[1,0,0]`).

### `test_oed_design.jl`
- `multiplicative_design` on `X = 2I`, `q = [0.9,0.65,0.4]`: `:A` weights `∝ sᵢ^{-1/2}`,
  `:D` uniform, `gap < 1e-9`, one step (K == N).
- `solve_design` `:A`/`:D`/`:E` on the `star3_sweep` point-1 box (caps `[19,19,7]`): `:A`
  value `≈ 0.27111778` (rtol 1e-6), support `{[8,0,0],[0,8,0],[0,0,3]}`; `:D` uniform on
  the same support; `:E` runs and returns `:optimal`. Mark this testset `@testset "sdp (slow)"`;
  it is a few seconds.
- `solve_design` with `constraints = (model, p) -> @constraint(model, p[1] <= 0.05)` respects it.
- `column_generation` on the four §5.2 instances (`EulerTrail`): `Φ_A` rtol `1e-4`,
  `certify(d).efficiency_bound ≥ 0.9999`, `rounds ≤ 6`; `:D` values rtol `1e-4`.
- `column_generation` on `star(3)` with `HadamardShield`: final `Φ_A` within rtol `1e-4` of
  `closed_form_design(q).value` (`0.8552624938`). If this fails, investigate the move set /
  starts before loosening the tolerance.
- Seed that does not span → `ArgumentError`.

### `test_oed_certificate.jl`, `test_oed_support.jl`, `test_oed_closedform.jl`
- `certify(closed_form_design(q))` on its own support: `certified`, `gap ≈ 0`.
- `certify(d; X_scan = box_routes([cap_1, cap_2, cap_3]))` with the caps from the same CSV row, for the
  §5.1 rows: `efficiency_bound` matches the CSV column (atol 1e-6).
- `prune` keeps identifiability (construct a design with a `1e-5` weight on the only row
  that spans direction 3; `prune` must keep it); `reduce_support` support size
  `≤ N(N+1)/2 + 1` and `info_matrix` unchanged (atol 1e-9).
- `efficient_apportionment([0.6,0.3,0.1], 10) == [6,3,1]`; `M < s` → `ArgumentError`;
  always sums to `M`; every entry `≥ 1`.
- `closed_form_design(q; caps)` reproduces every `star3_sweep_summary.csv` row: `phi`
  (rtol 1e-8), the support probes and `p` (atol 1e-5). Also `:D` uniform, `:E` `∝ 1/sᵢ`.
- `certify_closed_form(q; caps = suggest_caps(q)).certified` for random `θ` (seeded).

### `test_oed_experiment.jl` and `test_estimate.jl`
- `optimal_design(net)` dispatch: `HadamardShield → status == :closed_form`;
  `EulerTrail → status == :optimal`; `θ` keyword changes the design.
- `design_experiment(net, 1000)` on §5.2 `star(3)` (`EulerTrail`): `sum(counts) == 1000`,
  `crb_exact ≈ 0.001173961349`, `efficiency ∈ (0.99, 1]`, `certificate.certified`.
- Gradient check: `loglikelihood_grad!` vs central finite differences (`h = 1e-6`, rtol 1e-5)
  at a random interior `θ` for both noise families, on the §5.2 star(3) `X` with made-up counts.
- Estimator sanity, closed-form check: single-edge design `X = 8I₃`, `θ = 0.05`,
  `M = 10⁵` per row → `θ̂` within `3σ` of `θ` where `σ` from the CRB; and `θ̂` equals the
  per-edge closed form `unshrink((2z/M − 1)^{1/8})` to 1e-6.
- **CRB validation** (CLAUDE.md item 2): `star(3)` §5.2 design, `M = 20_000`, `R = 60`
  repetitions, seed `Xoshiro(11)`: `MSE / crb(net, ex) ∈ [0.6, 1.6]`, `|mean(θ̂) − θ| < 3σ/√R`.
  Same for `path(4)` under `Depolarizing` (exercises `fisher_scale`), and for
  `random_graph(8, 3, 0.35; rng = Xoshiro(3))` under `EulerTrail` (design via column generation).
- **Shield beats Euler** (CLAUDE.md item 4): `dumbbell(2,2)` §5.3 vs §5.2 — `crb` of the
  shielded experiment `< 0.75 ×` the Euler one at `M = 5000`, and the empirical MSE ratio
  over `R = 40` repetitions is `< 0.9`.
- Rows with `shots == 0` are ignored; non-identifiable `X` → `ArgumentError`.

### `test_visualize.jl`
`using CairoMakie, GraphMakie`; for each of the four views on `dumbbell(2,2)` (probe
`[2,0,0,0,2]`, its shielded walk, the §5.3 closed-form design): returns a `Makie.Figure`,
`save(tempname()*".png", fig)` succeeds; `layout = :tree`, a `Spring(seed=1)` instance and a
precomputed vector all work; wrong-length probe → `ArgumentError`. Without the extension
loaded (`Base.get_extension(simQNT, :simQNTMakieExt) === nothing` in a fresh process is
awkward to test — instead test that the fallback method exists and errors with a message
containing "Makie" when called with a `Nothing` argument).

---

## 7. Benchmarks (`benchmark/benchmarks.jl` additions; record numbers in README)

| Key | What | Guardrail |
|---|---|---|
| `["compile","shield","tree33"]` | `full_tree(3,3)`, `HadamardShield`, probe with 6 non-zero entries totalling 30 | ≤ 200 µs |
| `["simulate","shield","path20","1e4"]` | `path(20)`, `n = [0,…,0,3,0,…]` on the middle edge (36 shielded + 3 sensing hops), `M = 10⁴` | ≤ 0.4 s |
| `["oed","closed_form","N50"]` | `closed_form_design` on 50 random `q` | ≤ 50 µs |
| `["oed","column_generation","tree22"]` | §5.2 tree instance, `:A` (warm-up first) | ≤ 3 s |
| `["oed","solve_design","K60N6"]` | one SDP solve, `K = 60` random feasible rows, `N = 6` | ≤ 0.5 s |
| `["estimate","mle","N6"]` | `estimate` on the tree experiment, `M = 10⁴` | ≤ 20 ms |

---

## 8. Experiments folder (`experiments/`, own `Project.toml` like `benchmark/`)

- `performance_table.jl`: port of Python `performance_table` (exact vs relaxed QCRB,
  efficiency, certificate bound, support size) over `n_values × M_values` for a graph
  family, **plus** a `routing` column so the shield/Euler comparison is one call, and a
  `:random` family (`random_graph(n, max(2, n ÷ 4), p; rng)`, `p` a keyword, seed recorded in
  the CSV) that the Python version refused. Output a
  `DataFrame`, write CSV to `experiments/results/`, print with `PrettyTables`.
- `shield_vs_euler.jl`: for `dumbbell(n,n)`, `n = 2:6`: design both ways, run `R = 50`
  simulated experiments each at `M = 10⁴`, plot `MSE` and `CRB` vs `n` with CairoMakie;
  save PNG. This is the figure for the paper's "Unconstrained Static QNT" section.
- `solver_metrics` is **not** ported (Julia solver set differs; low value now). Note it in
  the README as future work.

---

## 9. Docs

### 9.1 README rewrite
Sections: What it is · Conventions (add routing, sensing/shielded, design/experiment
vocabulary from §1) · Quickstart (below) · End-to-end example · Visualization · Performance
(v1 table + §7 rows) · Scope / non-goals (remove "estimators, QFIM, SDP" from the exclusion
list; add "adaptive designs — planned") · Layout · Relationship to `../SDP_solver`
(frozen reference; fixtures).

Quickstart that must run as written:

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
rnd = Network(edges, terminals, 0.1; noise = Depolarizing())     # depolarizing ⇒ EulerTrail routing
design_experiment(rnd, 5_000)                                    # column generation on a random topology

using CairoMakie, GraphMakie
visualize(net, compile(net, [0, 0, 0, 0, 3]))               # dashed = shielded transit, solid = sensing bounces
visualize(rnd)                                               # :tree layout works on any connected graph
```

### 9.2 `examples.ipynb`
Append (do not rewrite) sections: 6 Hadamard shield (compile the same probe both ways, show
walks, verify `P₀`), 7 Designs (closed form vs column generation, `show` the `Design` and
`Certificate`), 8 End-to-end (design → simulate → estimate → CRB check, R repetitions),
9 Visualization (network / probe / protocol / design). Use `Pkg.activate(@__DIR__)` as the
existing first cell does; the notebook may add `CairoMakie`/`GraphMakie` with `Pkg.add` if
missing from the project's test target — prefer telling the reader to `] add` them.

---

## 10. Seams for adaptive tomography (do NOT implement now)

- `optimal_design(net; θ = …)` / `design_experiment(net, M; θ = …)` take the nominal `θ`
  explicitly. An adaptive loop is `θ̂ ← estimate(…)`; `ex ← design_experiment(net, M_batch; θ = θ̂)`; repeat.
- `estimate(net, X, shots, zeros)` accepts *concatenated* results from several batches (just
  `vcat` the `X` rows and the count vectors); do not build a special type for that.
- `Design` and `Experiment` are immutable value types — accumulate them in a `Vector`.
- `price_local(net, q, M, starts)` is the pricing oracle a learned policy would replace
  (Python comment); keep its signature.

---

## 11. Implementation phases (each ends green; commit per phase on `main`)

**Phase 6 — Routing, the Hadamard shield, random graphs.** `noise.jl`, `network.jl`,
`walk.jl`, `compile.jl`, `simulate.jl`, `random_graph` in `topologies.jl`, rename
`design.jl → runner.jl`; move `shrink` into `src/`; `test_routing.jl`; edit v1 tests per §6.
Nothing from `oed/` yet.

**Phase 7 — OED model, candidates, closed form (no solver).** `oed/model.jl`,
`oed/candidates.jl`, `oed/closedform.jl`, `oed/certificate.jl` (`sensitivity`/`certify` need
only `LinearAlgebra`), `oed/support.jl`; copy the `star3_sweep` CSVs into `test/fixtures/`;
their tests. Add the `Design`/`Certificate` structs here (in `oed/design.jl`, solver-free
part) so `closed_form_design` has a return type.

**Phase 8 — SDP and column generation.** Add JuMP + Clarabel deps; `solve_design`,
`multiplicative_design`, `column_generation`; `export_fixtures.py` + `constrained_reference.csv`;
`test_oed_design.jl`.

**Phase 9 — Experiment pipeline and estimator.** `oed/experiment.jl`, `estimate.jl`
(add Optim), `show.jl`; `test_oed_experiment.jl`, `test_estimate.jl` including the CRB
validation and shield-vs-Euler tests.

**Phase 10 — Visualization extension.** `ext/simQNTMakieExt.jl`, weakdeps, test target,
`test_visualize.jl`.

**Phase 11 — Experiments, benchmarks, docs, release.** `experiments/`, benchmark keys,
README, notebook sections, `CI.yml` unchanged except cache; bump to `0.2.0`; final
`Pkg.test()`; commit.

Run the full test suite after every phase; do not proceed with red tests. Never edit
`../SDP_solver/src/`.

---

## 12. Definition of done

- [ ] `Pkg.test()` green on Julia 1.12 locally (including the slow SDP testset and the plot smoke tests).
- [ ] All §5 reference values reproduced within the stated tolerances.
- [ ] CRB validation test passes for both noise families; shield-vs-Euler test passes.
- [ ] Public API is exactly §3.2.
- [ ] `src/` contains no symbolic `apply!`, no `time=`, no `uptotime!`, no `using QuantumClifford`, no Makie import outside `ext/`.
- [ ] Clarabel is always configured with `chordal_decomposition_enable = false`.
- [ ] README quickstart and notebook run top to bottom; benchmark numbers recorded.
- [ ] `git log` shows one commit per phase; `../SDP_solver/src/` untouched.

---

## 13. Assumptions the owner may want to veto (see the hand-off message)

Confirmed by the owner on 2026‑09‑20: the MLE estimator follows the paper's
§"Quantum Parameter Estimation" (Phase 9); `solver_metrics` is not ported; random connected
topologies (`random_graph`) are in scope.

Still open for veto:

1. `HadamardShield` is the **default** routing for bit-flip networks, which changes what
   `compile` does for a bit-flip `Network` compared with v1 (some previously infeasible
   probes are now feasible). Use `routing = EulerTrail()` to get v1 behaviour.
2. The Python package is frozen (reference oracle + fixture export only).
3. Makie/GraphMakie for visualization (heavy, but already installed here), not Plots.jl.
4. The estimator uses the factor-2-corrected gradient (§2.4 item 17); the paper itself is
   not edited by this plan.
