# simQNT.jl

`simQNT` is a small quantum network simulator for **unicast quantum network tomography
(QNT)**: estimating the noise on every channel of a quantum network from measurements made only
at its end nodes.

You give it a topology (an edge list), the terminal nodes and the noise strength of each channel.
It then

- **routes** single qubits over the network through independent per-channel **bit-flip** or
  **depolarizing** channels, simulated in the stabilizer formalism (QuantumClifford.jl, through
  QuantumSavory.jl), and reports computational-basis measurement counts;
- **designs** the experiment: which probes to send and how often, as an A-, D- or E-optimal design
  (in closed form for bit-flip networks, by column generation otherwise), with a
  Kiefer–Wolfowitz certificate of optimality;
- **estimates** the per-channel noise from the counts by maximum likelihood, and compares the result
  with the Cramér–Rao bound.

It is deliberately minimal. There is no latency, no decoherence, no noisy gates and no multi-qubit
memories: one qubit is prepared in `|0⟩` at a terminal, routed, and measured in `Z` at a terminal.
It is optimized for running one qubit through networks of tens of nodes many times, not for many
qubits at once.

!!! note "AI assistance"
    This package was co-developed by the author and Claude (Anthropic), an AI model, through
    Claude Code. A large share of the package code, the experiment scripts and the planning
    documents was written by the AI under the author's direction. The author directed the design
    and validated the results. See [How AI was used](@ref) for the full statement.

## Where to go next

- [Getting started](@ref): installation, a first simulation and the conventions.
- [The probe model](@ref): the physics and statistics behind a probe, and what a design is.
- [API reference](@ref): every exported function and type.
- [Reproducing the paper](@ref): how each result of the accompanying paper is regenerated.
- [How AI was used](@ref): what the AI did and how the results were checked.

## Citing

If you use simQNT, please cite the accompanying paper and the archived version of this software.
The citation will be filled in once the paper is public; see `CITATION.cff` in the repository.

```bibtex
@misc{simqnt,
  author = {Plant, Noah},
  title  = {simQNT.jl: a simulator for optimal experiment design in unicast quantum network tomography},
  year   = {2026},
  note   = {Version 0.5.1. TODO: Zenodo DOI},
  url    = {https://github.com/noah-1019/simQNT.jl}
}
```

## License

MIT. See `LICENSE` in the repository.
