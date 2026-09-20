# simQNT

This package will be a quantum network, that will support general network topologies, and performs simulations using the stabilizer formalism. These are the capabilities I want the simulator to have:

- Uses QuantumSavory.jl
  - Specifically uses the QuantumClifford.jl backend that utilizes the stabilizer formalism to efficienctly simulate many qubit systems.
  - Uses custom channel error models. I would like to have the simulator support bit flip and depolarizing noise.
  - The circuits / operations that will be ran will only be clifford.
  - Even though quantum savory has sophisticated latency / real world limitations that it is able to simulate I do not want any of that. I want the simulator to be a basic qubit routing simulator, the nodes don't need memories larger then 1 qubit to start, I do not need to handle latency or simulate real world server communication, I do not want decoherence or noisy gates. I simply want to route qubits and have either depolarizing or bit flip channel noise.   
- Supports arbitrary network topologies.

  - I want to basically hand the simulator an edge list and a list of terminal nodes and have the network be made, and simulated. 
  - Terminal nodes are nodes where states can be initialized and measured, any node that is not a terminal can still apply quantum operations but cannot perform measurements or create new states.
- The focus of this package is to allow for unicast quantum network tomography protoocols. I would like to have the input be a "probe" vector and the simulator compiles it into a path + gates. and runs them. 
  - For know we don't have to worry about gates, we will just initialized every state in the computational basis and measure in the computational basis.

  - This package should still allow for other qnt protocols, but out of the box I would like to focus on the unicast protocols 
- The simulator should be easy to read / understand I want it to be as minimal as possible, just enter in the topology, the probe, and the number of measurements and then return the number of 0 measurements. 
- The simulator needs to be optimized not to run many qubits at the same time, but rather large (20 node) networks with a single qubit many times.



## QNT Probe Model

This project simulates Quantum Network Tomography (QNT) experiments to test the
Optimal Experiment Design (OED) theory derived in `QNT_paper/oed_derivation.tex`.
This section describes the core "probe" abstraction the theory is built on.

## Network

A quantum network is a graph `G = (V, E)` with a subset of **terminal nodes**
`V' ⊆ V` where measurements can be performed. Interior nodes only relay/operate
on qubits — they cannot measure. Every node can perform arbitrary *local*
operations, so an `n`-qubit gate requires all `n` qubits physically present at
that node. Each edge `E_i ∈ E` is a noisy channel with an error parameter
`θ_i`. The one noise model implemented so far is **bit flip**:

```
D_θ(ρ) = (1-θ) ρ + θ X ρ X,   θ ∈ [0, 1/2]
```

`θ` is the network's unknown parameter to be estimated (per edge). I would like depolarizing noise to be added as well.

## What a probe is

A **probe** is one full round of the experiment: prepare a qubit, route it
across the network (possibly re-crossing edges), measure it at a terminal
node. Formally it's a composition of per-step operations `S_i` acting on a
state `ρ`:

```
ρ' = S_n ∘ S_{n-1} ∘ ... ∘ S_1 (ρ)
```

where each `S_i` is either a local gate or traversal of a channel.

### Why a probe reduces to a single integer vector

Bit-flip channels commute and compose by parity (XOR of independent Bernoulli
error events), so **any** route — no matter the order or path taken — has an
effect on the qubit's state that depends *only* on how many times each edge
was crossed, not on the order of crossings or the path shape. So a probe is
fully specified by an integer count vector:

```
n = (n_1, n_2, ..., n_N) ∈ Z_{≥0}^N      (N = number of edges/parameters)
```

`n_i` = number of times the probe traverses edge `i`. This vector is the
entire object the OED math optimizes over — routing/path-finding only matters
insofar as it determines which `n` vectors are *feasible* given the topology
(a probe must correspond to an actual walk starting and ending at terminal
nodes).

### Effect of a probe on the qubit

Define the per-edge shrink factor `q_i = 1 - 2θ_i` (Bloch vector shrinkage per
crossing). A probe `n` shrinks the Bloch vector by:

```
Q(n) = ∏_i q_i^{n_i} = exp(-⟨n, ℓ⟩),   ℓ_i = -log(q_i) ≥ 0   ("log-shrinkage")
```

Preparing `|0⟩`, running probe `n`, then measuring in the computational basis
gives a classical Bernoulli outcome with:

```
P_0 = (1 + Q(n)) / 2,   P_1 = (1 - Q(n)) / 2
```

So simulating a probe is: compute `Q(n)` from the true `θ`, flip a biased
coin, record the outcome. Repeating a probe many times lets you estimate
`Q(n)`, and thus lets you extract information about `θ`.

## Information content of a probe (QFIM)

Each probe contributes a **rank-1** Quantum Fisher Information matrix:

```
F_n = w(n) · (D^{-1} n)(D^{-1} n)^T,   D = diag(q_1, ..., q_N)
w(n) = 4 Q(n)^2 / (1 - Q(n)^2)
```

`w(n)` is a scalar "how much information does this probe carry" weight. It
vanishes for `Q → 1` (probe too short — no accumulated shrinkage, e.g. `n=0`)
and also vanishes for `Q → 0` (probe too long — Bloch vector fully collapsed,
measurement outcome is coin-flip noise with no signal left). This tradeoff
means **every edge has a finite optimal number of self-crossings**, not "more
is better."

For independent (non-entangled) probes, QFIM is additive:
`F_total = Σ_γ F_{n_γ}` across all probes fired.

### Single-edge optimum (closed form, universal constants)

For a probe that only traverses one edge `i`, `n_i` times, there's a closed-
form optimal repetition count (via Lambert W, or a very accurate closed-form
approximation):

```
n_i* ≈ -0.7968121 / ln(q_i)
```

At this optimum, regardless of which edge or how noisy it is, the resulting
measurement statistics hit universal magic numbers:

```
Q*  ≈ 0.451
P_0* ≈ 0.7254
```

This is a useful simulator sanity check: sweep `θ_i`, compute `n_i*`, run the
single-edge probe that many times, and confirm the empirical `P_0` converges
to `≈0.7254` regardless of `θ_i`.

## Designs (multi-probe experiments)

An experiment isn't one probe — it's a budget of `M` probes drawn from some
distribution `ξ` (a **design**) over the feasible probe set `χ`. The total
information matrix is:

```
F_total = M · M(ξ),   M(ξ) = D^{-1} E_{n~ξ}[w(n) n n^T] D^{-1}
```

OED means choosing `ξ` to maximize `F_total` under some scalar criterion:
- **A-optimal**: minimize `tr(F_total^{-1})` (average estimator variance)
- **D-optimal**: maximize `det(F_total)` (generalized information volume)
- **E-optimal**: maximize the smallest eigenvalue of `F_total` (worst-case variance)

Finding `ξ` is a convex program (SDP) over probabilities on a finite candidate
probe set `χ_f`; the topology only enters through which probe vectors `n` are
feasible (there's a walk realizing them) — everything else is generic convex
optimization. Two structural results worth knowing when building test cases:

- **Unconstrained topology** (any edge reachable any number of times, e.g. a
  bit-flip-only network with no routing bottlenecks): the optimal design is
  just "probe each edge in isolation `n_i*` times," with edge `i` selected
  with probability `p_i ∝ s_i^{-1/2}` (A-optimal) or uniformly (D-optimal),
  where `s_i = w(n_i* e_i)(n_i*)^2 / q_i^2`.
- **Constrained topology** (routing/connectivity restricts feasible probes):
  the candidate set `χ` is built incrementally — seed with `N` linearly
  independent "out-and-back" probes (shortest path from each edge to its
  nearest terminal, there and back), then grow via a Fedorov exchange step
  that only ever uses two feasibility-preserving moves: (1) add 2 to any
  nonzero entry of an existing probe (there-and-back on that edge), or (2)
  concatenate two probes that share a terminal node. A candidate is only added
  if its sensitivity score `ψ(n, ξ)` exceeds the current design's certificate
  bound (`tr(M^{-1})` for A-optimality, `N` for D-optimality) — this is the
  Kiefer–Wolfowitz equivalence-theorem check.

## What the simulator needs to validate

1. Given true `θ` and a probe `n`, sampling measurement outcomes matches the
   closed-form `P_0 = (1+Q(n))/2` (Monte Carlo vs. formula).
2. A design `ξ` (weights over `χ`), when actually sampled `M` times and fed
   through a parameter estimator (e.g. MLE on the per-edge `θ_i`), achieves
   variance approaching the Cramér–Rao bound `tr(F_total^{-1})` as `M` grows.
3. The single-edge optimal-repetition magic numbers (`Q* ≈ 0.451`,
   `P_0* ≈ 0.7254`) hold regardless of `θ_i`.
4. Optimal designs found via the SDP solver actually outperform naive designs
   (e.g. uniform probing, single-shot probes) at the same probe budget `M`.
