# simQNT.jl

[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://noah-1019.github.io/simQNT.jl/dev/)
[![CI](https://github.com/noah-1019/simQNT.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/noah-1019/simQNT.jl/actions/workflows/CI.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24956996.svg)](https://doi.org/10.5281/zenodo.24956996)

A minimal quantum network simulator for **unicast quantum network tomography**: estimating the
noise on every channel of a network from measurements made only at its end nodes. simQNT routes
single qubits through per-channel bit-flip or depolarizing channels in the stabilizer formalism
(QuantumClifford.jl through QuantumSavory.jl), designs the experiment as an A-, D- or E-optimal
design with an optimality certificate, and estimates the channel noise by maximum likelihood.

It is the code behind the paper *TODO: title, authors, arXiv identifier*.

> [!IMPORTANT]
> **AI disclosure.** This repository was co-developed by the author and **Claude** (Anthropic), an
> AI model, used through Claude Code (models Claude Sonnet 5, Sonnet 5.5 and Opus 5.5). The AI
> wrote a large share of the package code, most of the experiment scripts and the planning
> documents, and drafted this README and the documentation. The author set the research questions,
> directed the design and validated the results, and is responsible for the content. The full
> statement, part by part, is in the documentation under
> [How AI was used](https://noah-1019.github.io/simQNT.jl/dev/ai_use/). The AI's plans and
> instructions are kept in [`ai_use/`](ai_use/), [`CLAUDE.md`](CLAUDE.md) and
> [`experiments/CLAUDE.md`](https://github.com/noah-1019/simQNT-experiments/blob/main/experiments/CLAUDE.md)
> in the experiments repository.

## Installation

Julia 1.12 or later:

```julia
using Pkg
Pkg.add(url = "https://github.com/noah-1019/simQNT.jl")
```

## Quick example

```julia
using simQNT, Random

edges, terminals = dumbbell(2, 2)                       # 4 terminals, 5 channels
net = Network(edges, terminals, [0.05, 0.1125, 0.175, 0.2375, 0.3])   # bit flip by default

ex  = design_experiment(net, 10_000; criterion = :A)    # optimal design, rounded to 10,000 shots
res = simulate(net, ex; rng = Xoshiro(1), backend = PauliFrameBackend())
θ̂   = estimate(net, ex, res)                            # maximum-likelihood estimate
crb(net, ex)                                            # Cramér–Rao bound on Σᵢ MSE(θ̂ᵢ)
```

See the [documentation](https://noah-1019.github.io/simQNT.jl/dev/) for a tutorial, the model,
and the full API.

## Reproducing the paper

The experiments behind the paper, with every script, result CSV and figure, are in a separate
repository: [simQNT-experiments](https://github.com/noah-1019/simQNT-experiments). Its README
maps each experiment to its script, result file and figure, and explains how to rerun them. The
results were produced with simQNT.jl v0.5.1.

## Repository layout

| Path | Contents |
|---|---|
| `src/`, `ext/` | The package (`ext/` is the Makie plotting extension) |
| `test/` | Test suite: `julia --project -e 'using Pkg; Pkg.test()'` |
| `docs/` | Documentation source (Documenter.jl) |
| `benchmark/` | Timing benchmarks |
| `ai_use/` | Plans, outlines and run logs written by the AI (see the disclosure above) |
| `CLAUDE.md` | Instructions given to the AI (the experiment rules are in simQNT-experiments) |
| `examples.ipynb` | An early example notebook |
| `CHANGELOG.md` | Changes by version |

## Citing

Please cite the paper and the archived version of simQNT.jl you used. Version 0.5.1, the one
behind the paper, is [doi:10.5281/zenodo.24956997](https://doi.org/10.5281/zenodo.24956997); all
versions are under [doi:10.5281/zenodo.24956996](https://doi.org/10.5281/zenodo.24956996). See
[`CITATION.cff`](CITATION.cff), or use GitHub's "Cite this repository" button.

## License

[MIT](LICENSE)
