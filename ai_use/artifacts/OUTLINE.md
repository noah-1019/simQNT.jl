# simQNT.jl — Implementation Plan

This is the build plan for `simQNT`, a minimal stabilizer-formalism quantum network
simulator for unicast quantum network tomography (QNT). Read this whole document before
writing code. Every QuantumSavory / QuantumClifford call named here was executed and
verified against the installed versions (QuantumSavory 0.7.2, QuantumClifford 0.11.8,
Graphs 1.15, Julia 1.12.6) on 2026‑09‑19; the timing numbers are measured, not estimated.

Companion documents in this directory:

- `CLAUDE.md` — the owner's requirements. Treat it as authoritative.
- `oed_derivation.tex` — the physics and the optimal-experiment-design math. Section
  "Bit Flip Noise Model" gives the closed form used as the **test oracle**; Appendix A is
  the owner's Python solver (`../SDP_solver/src/`), whose probe matrix `X` and weight
  vector `p` are the inputs to the design runner below.

---

## 0. Decisions already made (do not re-open)

| Topic | Decision |
|---|---|
| Backend | QuantumSavory `Register`s with `CliffordRepr()` (QuantumClifford `MixedDestabilizer` tableaux). |
| Time / latency / decoherence | **None.** Never pass `time=`, never call `uptotime!`, never use QuantumSavory backgrounds (`Depolarization`, `PauliNoise`, `T1Decay`, `T2Dephasing` are Poisson-in-time models and are out of scope). |
| Noise | Exactly one noise *family* per network, with an independent parameter `θᵢ` per edge. Two families: `BitFlip`, `Depolarizing`. Noise is applied **once per edge traversal**, nowhere else. Gates and measurements are perfect. |
| Bit flip | `D_θ(ρ) = (1−θ)ρ + θ XρX`. Domain `θ ∈ [0, 1/2]`. |
| Depolarizing | `D_θ(ρ) = (1−θ)ρ + (θ/3)(XρX + YρY + ZρZ)`. Domain `θ ∈ [0, 3/4]` (so the Bloch shrink `1 − 4θ/3 ≥ 0`, mirroring the Python `shrink` guard). |
| Node memory | One qubit per node. |
| States / measurements | Prepare `|0⟩`, measure `Z`. No gates in v1. |
| Terminals | Only terminal nodes may `initialize!` or `project_traceout!`. Non‑terminals only relay. |
| Input | Edge list + terminal list + `θ` vector → `Network`. A *probe* is an integer vector `n ∈ ℤ₊ᴺ` (traversal count per edge, index = position in edge list). The package compiles `n` into a walk and runs it. Explicit walks (node sequences) are also accepted. |
| Output | `simulate(net, probe, M)` returns the **number of `|0⟩` outcomes** as an `Int`. |
| Design runner | `simulate(net, X, p, M)` apportions `M` shots across the rows of `X` by weights `p` and returns per-probe `(shots, zeros)`. |
| Deliberately **excluded** from v1 | Estimators, QFIM / Fisher-information utilities, analytic `P₀`/`Q`/`w` helpers, SDP/OED code, gates, multi-qubit memories, entanglement, Documenter docs, Aqua/JET. The owner will add end-to-end tomography later — keep the seams described in §9 clean, but **do not implement any of it now.** |
| Infra | Full Julia package: `Project.toml` with `[compat]`, `test/` suite, `benchmark/` with BenchmarkTools, `git init` + GitHub Actions CI. |
| Module name | `simQNT` (matches the directory `simQNT.jl`). Julia convention would be `SimQNT`; only rename if the owner asks. |

---

## 1. Conventions (used everywhere; put them in the README too)

- **Node labels** are arbitrary `Int`s supplied by the user. `0`‑indexed labels from the
  Python builders are fine. Internally they are mapped to Graphs.jl vertices `1:V` by
  sorting the unique labels; the public API always speaks in user labels.
- **Edges** are `Vector{Tuple{Int,Int}}`, undirected. The **position of an edge in this
  vector is its channel index `i`** and therefore the index of `θᵢ` and of `nᵢ` in a probe.
  This matches `oed_derivation.tex` and the Python solver. Self-loops and duplicate edges
  (in either orientation) are errors.
- **Terminals** are a non-empty `Vector{Int}` of node labels, each of which must appear in
  some edge.
- **θ** is `Vector{Float64}` of length `N = length(edges)`. A scalar `θ` is broadcast.
- **Probe** `n`: `AbstractVector{<:Integer}` of length `N`, all entries `≥ 0`, not all zero.
- **Walk**: a sequence of node labels `[v₀, v₁, …, v_L]` with `L ≥ 1`, `v₀` and `v_L`
  terminals, and every consecutive pair an edge. Traversal `k` crosses edge `(v_{k−1}, v_k)`.
- **Measurement outcome**: QuantumSavory's `project_traceout!(slot, Z)` returns a
  one‑based `Int`: `1 ⇒ |0⟩`, `2 ⇒ |1⟩`. "Number of zeros" = number of shots returning `1`.
- **RNG**: every stochastic function takes `rng::AbstractRNG` as a keyword argument
  (default `Random.default_rng()`). Tests use `Xoshiro(seed)`.

---

## 2. Verified QuantumSavory / QuantumClifford facts (gotchas)

These were all hit while prototyping. Follow them exactly.

1. **`swap!` is not exported.** Call `QuantumSavory.swap!(slotA, slotB)`. It moves the
   state reference between two registers; the source slot becomes unassigned. With no
   `time=` argument and untouched `accesstimes` it never calls `uptotime!` (verified in
   `src/baseops/subsystemcompose.jl`).
2. **Do not `using QuantumClifford`.** It clashes with QuantumSavory on `Register`, `X`,
   `Y`, `Z`, … Use `import QuantumClifford` and qualify, e.g.
   `const QC = QuantumClifford`.
3. **Symbolic gates are slow in the hot loop.** Measured per call:
   `apply!(slot, X)` (symbolic `XGate`) ≈ 6 µs; `apply!(slot, QC.P"X")` ≈ 28 µs;
   `apply!(slot, QC.sX(1))` throws `MethodError`. The fast path (≈ 0.1–0.5 µs) is to apply
   the pre-built Clifford operator directly to the slot's tableau:
   ```julia
   @inline function _pauli!(slot::RegRef, op)               # op::QC.sX / QC.sY / QC.sZ
       sref = slot.reg.staterefs[slot.idx]
       sref.state[] = QC.apply!(sref.state[], op)
       return nothing
   end
   ```
   Build `SX, SY, SZ = QC.sX(1), QC.sY(1), QC.sZ(1)` **once per `simulate` call** (every
   node holds a 1‑qubit state, so the qubit index inside the tableau is always 1; assert
   `slot.reg.stateindices[slot.idx] == 1` in a test, not in the hot loop). Add a test that
   this path agrees with the symbolic `apply!(slot, X)` (see §6).
4. **State preparation.** `s0 = express(Z1, CliffordRepr())` returns a
   `QC.MixedDestabilizer`. Per shot do `initialize!(slot, copy(s0))`. (`initialize!(slot, Z1)`
   works too and costs the same ≈ 1 µs, but the explicit copy makes the hot loop obvious.)
   `initialize!` on an already-assigned slot **throws** — every shot must end with a
   measurement so the slot is emptied.
5. **Measurement removes the qubit.** `project_traceout!(slot, Z)` returns `1`/`2` and
   leaves the slot unassigned. That is exactly what we want between shots.
6. **Registers:** `Register([Qubit()], [CliffordRepr()])` is a 1‑qubit Clifford register.
   `RegisterNet(g::SimpleGraph, registers)` requires `nv(g) == length(registers)`;
   `net[v]` is the `Register` at vertex `v` and `net[v, 1]` is its slot (`RegRef`).
   `neighbors(net, v)` forwards to the graph. That is the *only* part of `RegisterNet` we
   use; ignore its channels, delays and messagebuffers.
7. **Graphs.jl vertices must be `1:V`** — hence the label map in §1.
8. **`express` is available** from `using QuantumSavory` (it re-exports QuantumSymbolics,
   including `X, Y, Z, Z1`).
9. Julia soft scope: keep all shot loops inside functions. A top-level `for` that mutates a
   global counter silently creates a local and errors.

Measured cost per shot with the fast path (init + hop×(noise, swap) + measure):
**≈ 1.0 µs fixed + ≈ 0.45 µs per hop.** A 20‑hop probe ⇒ ≈ 10 µs/shot ⇒ 10⁵ shots ≈ 1 s.
The benchmark in §7 guards this.

---

## 3. Package layout

```
simQNT.jl/
├── Project.toml                 name = "simQNT", uuid (generate with `using UUIDs; uuid4()`), version = "0.1.0"
├── README.md                    conventions (§1), 15-line quickstart, benchmark table
├── CLAUDE.md                    (existing — leave as is)
├── OUTLINE.md                   (this file)
├── oed_derivation.tex           (existing — reference only)
├── .gitignore                   Manifest.toml, *.jl.cov, *.jl.*.cov, *.jl.mem, .DS_Store, benchmark/Manifest.toml, benchmark/results/
├── .github/workflows/CI.yml
├── src/
│   ├── simQNT.jl                module, `using`/`import`s, includes, exports
│   ├── noise.jl                 NoiseModel, BitFlip, Depolarizing, θ domain, apply_channel!
│   ├── network.jl               Network struct, constructor + validation, accessors, show
│   ├── topologies.jl            star, path, dumbbell, full_tree  (ports of ../SDP_solver/src/graph_builders.py)
│   ├── walk.jl                  Hop, Walk, Walk(net, nodes) validation, probe(walk), show
│   ├── compile.jl               compile(net, probe) → Walk  (feasibility + Hierholzer)
│   ├── simulate.jl              simulate(net, walk|probe, M; rng) — the hot loop
│   └── design.jl                apportion(p, M), simulate(net, X, p, M; rng)
├── test/
│   ├── runtests.jl              `using Test, simQNT, Random`; includes each test_*.jl in a @testset
│   ├── oracle.jl                TEST-ONLY closed forms (never move into src/)
│   ├── test_noise.jl
│   ├── test_network.jl
│   ├── test_topologies.jl
│   ├── test_walk.jl
│   ├── test_compile.jl
│   ├── test_simulate.jl
│   └── test_design.jl
└── benchmark/
    ├── Project.toml             BenchmarkTools + simQNT (as `[sources] simQNT = {path = ".."}` or `Pkg.develop(path="..")` in the script)
    └── benchmarks.jl            defines `SUITE::BenchmarkGroup`; runnable as a script
```

### Project.toml

```toml
name = "simQNT"
uuid = "<uuid4>"
authors = ["Noah Plant"]
version = "0.1.0"

[deps]
Graphs = "86223c79-3864-5bf0-83f7-82e725a168b6"
QuantumClifford = "0525e862-1e90-11e9-3e4d-1b39d7109de1"
QuantumSavory = "2de2e421-972c-4cb5-a0c3-999c85908079"
Random = "9a3f8284-a2c9-5f02-9a11-845980a1fd5c"

[compat]
Graphs = "1"
QuantumClifford = "0.11"
QuantumSavory = "0.7"
julia = "1.12"

[extras]
Test = "8dfed614-fdb2-5c17-b1a4-7ae05f0ad1e2"

[targets]
test = ["Test"]
```

Double-check the three package UUIDs against `~/.julia/environments/v1.12/Project.toml`
and `~/.julia/packages/*/*/Project.toml` before committing; do not trust them from memory.
Tests use only `Test` and `Random` (stdlib) — no `Distributions`, `Statistics` is fine if
needed but the z-score formula below does not need it.

### Exports

```julia
export Network, BitFlip, Depolarizing,
       Walk, compile, probe,
       simulate,
       star, path, dumbbell, full_tree,
       InfeasibleProbeError
```

Nothing else. Accessors like `nchannels(net)`, `nnodes(net)`, `terminals(net)` may exist
unexported (or export `nchannels`/`nnodes` if the tests want them — keep the surface small).

---

## 4. Types and functions (exact signatures)

### `src/noise.jl`

```julia
abstract type NoiseModel end
struct BitFlip      <: NoiseModel end
struct Depolarizing <: NoiseModel end

θmax(::BitFlip)      = 0.5
θmax(::Depolarizing) = 0.75

# Called once per edge traversal, BEFORE the swap to the next node.
# `ops` is a NamedTuple (X=QC.sX(1), Y=QC.sY(1), Z=QC.sZ(1)) built once per simulate call.
@inline function apply_channel!(rng::AbstractRNG, ::BitFlip, slot::RegRef, θ::Float64, ops)
    rand(rng) < θ && _pauli!(slot, ops.X)
    nothing
end
@inline function apply_channel!(rng::AbstractRNG, ::Depolarizing, slot::RegRef, θ::Float64, ops)
    if rand(rng) < θ
        k = rand(rng, 1:3)
        _pauli!(slot, k == 1 ? ops.X : k == 2 ? ops.Y : ops.Z)
    end
    nothing
end
```

Adding a third noise family later = one struct + `θmax` + one `apply_channel!` method.

### `src/network.jl`

```julia
struct Network{NM<:NoiseModel}
    noise::NM
    edges::Vector{Tuple{Int,Int}}        # user labels; index = channel index
    terminals::Vector{Int}               # user labels, sorted, unique
    θ::Vector{Float64}                   # length N
    graph::SimpleGraph{Int}              # vertices 1:V
    label2vertex::Dict{Int,Int}
    vertex2label::Vector{Int}
    edge_index::Dict{Tuple{Int,Int},Int} # (min(u,v), max(u,v)) in INTERNAL vertices → channel index
    isterminal::BitVector                # indexed by internal vertex
end

Network(edges, terminals, θ; noise::NoiseModel = BitFlip())
```

Constructor validation (throw `ArgumentError` with a message that names the offending
item):

- `length(edges) ≥ 1`; no self-loops; no duplicate edges in either orientation.
- `length(terminals) ≥ 1`; every terminal appears in some edge; duplicates are collapsed
  (sort+unique) — not an error.
- `θ` scalar → `fill(Float64(θ), N)`; `length(θ) == N`; every `0 ≤ θᵢ ≤ θmax(noise)`.

Accessors: `nchannels(net) = length(net.edges)`, `nnodes(net) = nv(net.graph)`,
`terminals(net)`, `edges(net)`. `Base.show` one-liner:
`Network{BitFlip}: 5 nodes, 4 channels, 4 terminals`.

`Network` is **pure data**. Registers are created inside `simulate`, so a `Network` can be
shared freely (and used from multiple tasks with separate RNGs).

### `src/topologies.jl`

Straight ports of `../SDP_solver/src/graph_builders.py`, **same 0-indexed labels** so
results are comparable with the Python outputs. Each returns `(edges, terminals)`.

```julia
star(n)          # center 0, terminals 1:n, edges (0,i)
path(n)          # nodes 0:n-1, terminals [0, n-1], edges (i-1,i)
dumbbell(n, m)   # hubs 0 and n+m+1, terminals 1:n and n+1:n+m, edges hub1–i, hub2–j, (hub1,hub2) LAST
full_tree(g, n)  # g generations, n children; terminals = root 0 + leaves; BFS edge order
```

Match the Python edge *ordering* exactly (it defines channel indices).

### `src/walk.jl`

```julia
struct Hop
    from::Int       # internal vertex
    to::Int         # internal vertex
    channel::Int    # channel index
end

struct Walk
    nodes::Vector{Int}   # user labels, length L+1
    hops::Vector{Hop}    # length L
    probe::Vector{Int}   # traversal counts, length N (derived, cached)
end

Walk(net::Network, nodes::AbstractVector{<:Integer})   # validates per §1 "Walk"
probe(w::Walk) = w.probe                              # (also: probe(net, nodes) convenience)
Base.length(w::Walk) = length(w.hops)
Base.show(io, w::Walk)  →  "Walk: 1 → 0 → 2  (2 hops)"
```

Validation errors (`ArgumentError`): unknown label, first/last not terminal, consecutive
pair not an edge, fewer than 2 nodes.

### `src/compile.jl`

```julia
struct InfeasibleProbeError <: Exception
    msg::String
end

compile(net::Network, n::AbstractVector{<:Integer}) -> Walk
```

Algorithm — Eulerian trail on the multigraph with edge multiplicities `nᵢ`:

1. Validate: `length(n) == N`, all `nᵢ ≥ 0`, `sum(n) > 0` (zero probe →
   `InfeasibleProbeError("probe has no traversals")`).
2. Support `S = {i : nᵢ > 0}`; support vertices = endpoints of `S`.
3. **Connectivity:** BFS over support edges from any support vertex; if not all support
   vertices are reached → infeasible ("support is disconnected").
4. **Degrees:** `deg(v) = Σ_{i∈S, v∈edge i} nᵢ`. Let `odd = {v : deg(v) odd}`. Always an
   even count.
   - `|odd| == 0` → closed walk. `start` = smallest-label **terminal** among support
     vertices; none → infeasible ("closed walk touches no terminal").
   - `|odd| == 2` → open walk. Both must be terminals, else infeasible ("walk would have
     to start/end at non-terminal v"). `start` = the smaller label of the two.
   - `|odd| ≥ 4` → infeasible ("more than two odd-degree nodes").
5. **Hierholzer (iterative, deterministic):**
   ```
   remaining = copy(n)
   adj[v] = sorted list of (channel i, other endpoint) for i ∈ S     # sorted by i for determinism
   ptr[v] = 1
   stack = [start]; out = Int[]
   while !isempty(stack)
       v = stack[end]
       advance ptr[v] past channels with remaining == 0
       if ptr[v] ≤ length(adj[v])
           (i, u) = adj[v][ptr[v]]; remaining[i] -= 1; push!(stack, u)
       else
           push!(out, pop!(stack))
       end
   end
   reverse!(out)      # node sequence (internal vertices), length sum(n)+1
   ```
   Convert to `Hop`s via `edge_index[(min,max)]`, map to labels, build `Walk`.
6. Post-condition (assert in tests, not production): `probe(compile(net, n)) == n`.

`compile` must be deterministic: same `(net, n)` → identical `Walk`.

### `src/simulate.jl`

```julia
simulate(net::Network, w::Walk, M::Integer; rng::AbstractRNG = Random.default_rng()) -> Int
simulate(net::Network, n::AbstractVector{<:Integer}, M::Integer; rng = ...) = simulate(net, compile(net, n), M; rng)
```

Body of the `Walk` method:

```julia
function simulate(net::Network, w::Walk, M::Integer; rng::AbstractRNG = Random.default_rng())
    M ≥ 0 || throw(ArgumentError("M must be non-negative"))
    regs  = [Register([Qubit()], [CliffordRepr()]) for _ in 1:nnodes(net)]
    rnet  = RegisterNet(net.graph, regs)                  # routing substrate; no delays used
    s0    = express(Z1, CliffordRepr())
    ops   = (X = QC.sX(1), Y = QC.sY(1), Z = QC.sZ(1))
    start = net.label2vertex[w.nodes[1]]
    stop  = net.label2vertex[w.nodes[end]]
    θ, hops, noise = net.θ, w.hops, net.noise
    zeros = 0
    for _ in 1:M
        initialize!(rnet[start, 1], copy(s0))
        @inbounds for h in hops
            apply_channel!(rng, noise, rnet[h.from, 1], θ[h.channel], ops)   # channel noise on traversal
            QuantumSavory.swap!(rnet[h.from, 1], rnet[h.to, 1])              # arrive at next node
        end
        zeros += project_traceout!(rnet[stop, 1], Z) == 1
    end
    return zeros
end
```

Notes:
- Hoist everything type-unstable out of the shot loop. If profiling shows `rnet[v, 1]`
  allocating, pre-build `slots = [rnet[v, 1] for v in 1:V]` and index that.
- The `Walk` already guarantees start/stop are terminals, so no per-shot terminal check.
- `M = 0` returns `0` without allocating registers is acceptable but not required.

### `src/design.jl`

```julia
apportion(p::AbstractVector{<:Real}, M::Integer) -> Vector{Int}
    # Hamilton / largest-remainder: m = floor.(M .* p); hand out the M - sum(m) leftover
    # shots one each to the largest fractional parts, ties → lower index. Σm == M exactly.
    # Requires all p ≥ 0 and sum(p) > 0; p is normalised internally (the Python solver
    # emits weights that sum to 1 to ~1e-12).

simulate(net::Network, X::AbstractMatrix{<:Integer}, p::AbstractVector{<:Real}, M::Integer;
         rng::AbstractRNG = Random.default_rng()) -> NamedTuple{(:shots, :zeros), Tuple{Vector{Int}, Vector{Int}}}
```

- `X` is `K × N`, **rows are probes** (same layout as the Python `X`). Validate
  `size(X, 2) == N`, `length(p) == K`.
- Compile **all** rows first (fail fast on an infeasible row, before any shots run).
- `shots = apportion(p, M)`; `zeros[k] = simulate(net, walks[k], shots[k]; rng)`.
- Return `(shots = shots, zeros = zeros)` — this is the sufficient statistic a future
  estimator needs; do not add anything else to it now.

---

## 5. Test oracle (`test/oracle.jl`, test-only)

From `oed_derivation.tex` §"Bit Flip Noise Model", extended to the depolarizing convention
in §0. For a probe `n` on a `|0⟩` state measured in `Z`:

```
qᵢ = 1 − 2θᵢ          (BitFlip)       # X flips |0⟩ w.p. θ
qᵢ = 1 − 4θᵢ/3        (Depolarizing)  # X or Y flips |0⟩, each w.p. θ/3 → flip prob 2θ/3
Q(n) = ∏ᵢ qᵢ^{nᵢ}
P₀(n) = ½ (1 + Q(n))
```

```julia
shrink(::BitFlip, θ)      = 1 - 2θ
shrink(::Depolarizing, θ) = 1 - 4θ/3
P0(net, n) = (1 + prod(shrink.(Ref(net.noise), net.θ) .^ n)) / 2
zscore(zeros, M, p0) = (zeros/M - p0) / sqrt(p0 * (1 - p0) / M)
```

Statistical tests use a fixed `Xoshiro` seed, `M = 200_000`, and assert `abs(z) < 4.5`.
With a fixed seed they are deterministic; the bound is loose enough that a correct
implementation cannot flake. Prototype runs gave `z = 0.19` (bit flip) and `z = −0.45`
(depolarizing) on a 3‑hop path.

---

## 6. Test plan (every item is a `@test` or `@test_throws`)

### `test_noise.jl`
- `θmax(BitFlip()) == 0.5`, `θmax(Depolarizing()) == 0.75`.
- Direct-Pauli fast path equals the symbolic path: on fresh `|0⟩` registers,
  `_pauli!(slot, QC.sX(1))` then `project_traceout!(slot, Z) == 2`; same with symbolic
  `apply!(slot, X)`; `sY` → `2`; `sZ` → `1`.
- `apply_channel!` with `θ = 0` never flips (100 shots); with `θ = θmax` for `BitFlip`
  the result is `|1⟩` w.p. 1/2 (statistical); for `Depolarizing` at `θ = 0.75` the flip
  probability is 1/2 (statistical).

### `test_network.jl`
- Construction from `star(3)` with vector and scalar `θ`; `nchannels == 3`, `nnodes == 4`,
  `terminals == [1,2,3]`, labels round-trip (`vertex2label[label2vertex[l]] == l`).
- `edge_index` maps each edge (both orientations, via min/max) to its position.
- `@test_throws ArgumentError` for: empty edges; self-loop `(1,1)`; duplicate `(0,1),(1,0)`;
  terminal not in any edge; `length(θ) != N`; `θ < 0`; `θ > θmax` for each noise family;
  empty terminals.
- `show` output contains "nodes" and "channels".

### `test_topologies.jl`
Assert edge lists and terminals **literally**, matching the Python builders:
- `star(3) == ([(0,1),(0,2),(0,3)], [1,2,3])`
- `path(4) == ([(0,1),(1,2),(2,3)], [0,3])`
- `dumbbell(2,2) == ([(0,1),(0,2),(5,3),(5,4),(0,5)], [1,2,3,4])`
- `full_tree(2,2) == ([(0,1),(0,2),(1,3),(1,4),(2,5),(2,6)], [0,3,4,5,6])`
- Each builder's output constructs a valid `Network`.

### `test_walk.jl`
- `Walk(net, [1,0,2])` on `star(3)`: `length == 2`, `probe == [1,1,0]`, `hops[1].channel == 1`.
- `Walk(net, [1,0,1])`: `probe == [2,0,0]`.
- `@test_throws ArgumentError`: `[1]` (too short); `[0,1]` (starts at non-terminal);
  `[1,2]` (not an edge); `[1,0,7]` (unknown label); `[1,0]` (ends at non-terminal).
- `probe(w)` is a fresh vector of length `N` with `sum == length(w)`.

### `test_compile.jl`
On `star(3)` (terminals 1,2,3; center 0):
- `[2,0,0]` → nodes `[1,0,1]`.
- `[1,1,0]` → nodes `[1,0,2]` (open walk; smaller odd terminal starts).
- `[2,2,0]` → closed walk, starts at `1`, uses each edge twice, `probe(w) == [2,2,0]`.
- `[1,0,0]` → `InfeasibleProbeError` (odd vertex `0` is not a terminal).
- `[0,0,0]` → `InfeasibleProbeError`.
- `[1,1,1]` → `InfeasibleProbeError` (four odd vertices).

On `path(4)` (terminals 0,3):
- `[1,1,1]` → `[0,1,2,3]`; `[2,2,2]` → closed from `0`; `[1,1,0]` → infeasible (odd
  vertex 2 non-terminal); `[0,2,0]` → infeasible (support touches no terminal).

On `dumbbell(2,2)`:
- `[2,0,0,0,2]` (out from terminal 1 to hub 5 and back) → feasible, closed.
- `[1,0,1,0,1]` → `[1,0,5,3]` open walk between terminals 1 and 3.

Disconnected support: `full_tree(2,2)` with `[2,0,0,0,0,2]` — channels 1 `(0,1)` and 6 `(2,6)`
don't share a vertex → infeasible ("disconnected").

Generic properties (fixed seed, ≥ 200 random cases over `star(5)`, `path(6)`,
`dumbbell(3,2)`, `full_tree(2,3)`):
- Generate a random walk of length 1–12 from a random terminal, rejecting if it doesn't end
  at a terminal; `n = probe(Walk(net, nodes))`; then `probe(compile(net, n)) == n`, the
  compiled walk is valid (`Walk(net, compile(net,n).nodes)` doesn't throw), and
  `compile(net, n) == compile(net, n)` (determinism — compare `nodes`).
- Wrong length probe / negative entry → `ArgumentError` (or `InfeasibleProbeError` — pick
  one, document it, test it).

### `test_simulate.jl`
- `θ = 0` (both families): `simulate(net, n, 1000) == 1000` for several probes.
- `M = 0` returns `0`.
- After `simulate`, no register is left assigned (build registers via the same helper and
  check, or check by running `simulate` twice on the same `Network` — must not throw).
- Statistical vs oracle (`M = 200_000`, seed `Xoshiro(1234)`, `|z| < 4.5`):
  - `path(4)`, `BitFlip`, `θ = [0.3,0.1,0.2]`, `n = [1,1,1]` → `P₀ = 0.596`.
  - same network, `n = [2,2,2]`.
  - `path(4)`, `Depolarizing`, same `θ`, `n = [1,1,1]` → `P₀ = 0.69067`.
  - `star(3)`, `BitFlip`, `θ = [0.05,0.05,0.05]`, `n = [8,0,0]` → `P₀ = ½(1+0.9⁸)` (this
    is row 0 of `../SDP_solver/data/star3_sweep_routes.csv`, `Q = 0.4305`).
  - `dumbbell(2,2)`, `BitFlip`, mixed `θ`, an open walk between the two sides.
- Reproducibility: same seed → same count; different seeds → (almost surely) different.
- `simulate(net, Walk(...), M)` and `simulate(net, probe(walk), M)` agree in distribution
  (just check both run and the closed form holds for each).
- Walk on a **non-terminal** endpoint is rejected before simulation (`ArgumentError`).

### `test_design.jl`
- `apportion([0.5,0.5], 7)` sums to 7 and is `[4,3]` (tie → lower index).
- `apportion([0.2,0.3,0.5], 10) == [2,3,5]`; `apportion([1/3,1/3,1/3], 100)` sums to 100.
- `apportion` with a zero weight gives `0` shots; negative weight → `ArgumentError`;
  `sum(p) == 0` → `ArgumentError`.
- `simulate(net, X, p, M)`: `sum(shots) == M`, `all(zeros .<= shots)`, `length == K`.
- An infeasible row raises `InfeasibleProbeError` **before** any shots (verify by passing
  an rng and confirming its state is unchanged — or simply that it throws).
- Statistical: `star(3)` with `X = [8 0 0; 0 8 0; 0 0 8]`, `p = fill(1/3, 3)`,
  `M = 300_000`: each row's `zeros/shots` within `|z| < 4.5` of `½(1+0.9⁸)`.
- Wrong `size(X,2)` or `length(p)` → `ArgumentError`.

### `runtests.jl`
```julia
using Test, Random, simQNT
import QuantumClifford, QuantumSavory   # only if a test needs to reach the fast path
include("oracle.jl")
@testset "simQNT" begin
    @testset "noise"      begin include("test_noise.jl")      end
    ...
end
```
`julia --project=. -e 'using Pkg; Pkg.test()'` must pass with zero warnings from our code.

---

## 7. Benchmarks (`benchmark/benchmarks.jl`)

Use `BenchmarkTools`. Define `const SUITE = BenchmarkGroup()` and also make the file
runnable (`julia --project=benchmark benchmark/benchmarks.jl`) so it prints a table.

Targets (the owner's stated goal is *large networks, single qubit, many shots*):

| Key | What | Guardrail (M2-class laptop) |
|---|---|---|
| `["simulate","path20","19hops","1e4"]` | `path(20)`, `BitFlip`, `θ = 0.05`, `n = ones(19)`, `M = 10⁴` | ≤ 0.2 s (≈ 10 µs/shot) |
| `["simulate","star19","outback","1e5"]` | `star(19)`, edge 1 out-and-back `n = [2,0,…]`, `M = 10⁵` | ≤ 0.3 s |
| `["simulate","path20","depol","1e4"]` | as row 1 with `Depolarizing` | ≤ 0.25 s |
| `["compile","tree","3gen"]` | `compile` on `full_tree(3,3)` with a 30-traversal probe | ≤ 100 µs |
| `["design","star19","K19","1e5"]` | design runner, `X = 2I₁₉`, uniform `p`, `M = 10⁵` | ≤ 0.5 s |

Record the numbers you get in the README ("Performance" section) with the machine and
Julia version. If the per-shot cost exceeds ~20 µs on the 19‑hop case, profile before
moving on — the usual culprits are allocation in `rnet[v,1]`, type instability from
`net.noise`, or accidentally using a symbolic `apply!`.

---

## 8. CI and repo hygiene

- `git init -b main` in `simQNT.jl/`; commit at the end of every phase in §9 with a short
  imperative message.
- `.github/workflows/CI.yml`:
  ```yaml
  name: CI
  on: [push, pull_request]
  jobs:
    test:
      runs-on: ${{ matrix.os }}
      strategy:
        fail-fast: false
        matrix:
          julia-version: ['1.12', '1']
          os: [ubuntu-latest]
      steps:
        - uses: actions/checkout@v4
        - uses: julia-actions/setup-julia@v2
          with: { version: '${{ matrix.julia-version }}' }
        - uses: julia-actions/cache@v2
        - uses: julia-actions/julia-buildpkg@v1
        - uses: julia-actions/julia-runtest@v1
  ```
  QuantumSavory 0.7.2 declares `julia = "1.12"`, which is why our `[compat]` and the CI
  matrix start at 1.12 (verified in `~/.julia/packages/QuantumSavory/QRdwD/Project.toml`).
- README sections: What it is (3 sentences) · Conventions (§1 verbatim, condensed) ·
  Quickstart · Design runner example using `X`/`p` from the Python solver · Performance ·
  Scope / non-goals (from §0) · Layout.

Quickstart to put in the README (it should run as written):

```julia
using simQNT, Random

edges, terminals = star(3)                      # center 0, terminals 1,2,3
net = Network(edges, terminals, [0.05, 0.10, 0.20]; noise = BitFlip())

n = [8, 0, 0]                                   # traverse channel 1 eight times
w = compile(net, n)                             # Walk: 1 → 0 → 1 → 0 → … → 1
zeros = simulate(net, n, 100_000; rng = Xoshiro(1))   # number of |0⟩ outcomes

X = [8 0 0; 0 8 0; 0 0 8]                       # rows = probes (from the SDP solver)
p = fill(1/3, 3)
res = simulate(net, X, p, 300_000; rng = Xoshiro(2))  # (shots = [...], zeros = [...])
```

---

## 9. Implementation phases (do them in order; each ends green)

**Phase 0 — Scaffold.** `Project.toml` (fresh UUID, deps, compat), `src/simQNT.jl` with
`using QuantumSavory, Graphs, Random; import QuantumClifford; const QC = QuantumClifford`,
empty includes, `test/runtests.jl` that passes trivially, `.gitignore`, CI file,
`git init` + first commit. Verify: `julia --project=. -e 'using simQNT'` and `Pkg.test()`.

**Phase 1 — Data model.** `noise.jl`, `network.jl`, `topologies.jl` + their tests.

**Phase 2 — Walks and compilation.** `walk.jl`, `compile.jl` + tests including the random
round-trip property. This is the only non-trivial algorithm; get determinism right.

**Phase 3 — Simulation.** `simulate.jl` with the fast Pauli path + `test/oracle.jl` +
`test_simulate.jl` (statistical tests against the closed form). Also the fast-path-vs-
symbolic equivalence test in `test_noise.jl`.

**Phase 4 — Design runner.** `design.jl` + tests.

**Phase 5 — Benchmarks, README, final pass.** `benchmark/`, README with measured numbers,
run `Pkg.test()` one last time, commit.

After each phase run the full test suite; do not proceed with red tests.

### Seams to keep clean for the owner's future tomography work (do NOT implement now)

- `NoiseModel` is the single dispatch point; a future `shrink(::NoiseModel, θ)` in `src/`
  would slot next to `θmax`. Today it lives only in `test/oracle.jl`.
- `simulate(net, X, p, M)` returns `(shots, zeros)` — the exact sufficient statistic an
  estimator consumes. Keep its shape; don't fold in θ or X.
- `Hop` is a struct so per-hop gate lists can be added later without touching call sites.
- Node-level `Register`s already exist per node; multi-qubit memories would change the
  `[Qubit()]` trait vector and the fixed qubit index `1` in `ops` — those are the only
  two places that assume one qubit per node (add a comment at each).

---

## 10. Definition of done

- [ ] `Pkg.test()` green on Julia 1.12 locally; CI file present and valid YAML.
- [ ] All items in §6 implemented as tests; statistical tests pass with the fixed seeds.
- [ ] Benchmarks run and numbers recorded in README; 19‑hop shot ≤ 20 µs.
- [ ] Public API is exactly the export list in §3 (plus at most `nchannels`, `nnodes`).
- [ ] No `time=` arguments, no `uptotime!`, no QuantumSavory backgrounds anywhere in `src/`.
- [ ] No estimator / QFIM / analytic helpers in `src/`.
- [ ] `git log` shows one commit per phase on `main`.
