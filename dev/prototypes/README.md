# Verified prototypes for OUTLINE_v2.md

Standalone scripts executed on 2026-09-20 (Julia 1.12.6) while writing the v0.2 plan.
They are *not* part of the package; they exist so the implementer can re-run the exact
calls the plan relies on. Run each with `julia --project=dev/prototypes <file>` after
`Pkg.instantiate()` in that environment.

| File | What it verifies | Plan section |
|---|---|---|
| `sdp_jump_clarabel.jl` | A/D/E-optimal design SDP in JuMP + Clarabel (with `chordal_decomposition_enable = false`), preconditioning and multiplicative polish; reproduces the Python `star3_sweep` point-1 value `Φ_A = 0.2711177803` | §2.1, §4.8 |
| `graphmakie_views.jl` | network / probe / protocol views with GraphMakie + CairoMakie; positions computed once and reused; output in `graphmakie_views.png` | §2.3, §4.13 |
| `mle_optim.jl` | The paper's MLE in θ-coordinates (`oed_derivation.tex` §Quantum Parameter Estimation) with Optim `Fminbox(LBFGS())`; finite-difference check of the (factor-2-corrected) gradient; empirical MSE vs CRB on the constrained star(3) design | §2.4, §4.11 |

Delete this directory once Phase 11 is done, or keep it as scratch — it is excluded from
the package by not being under `src/`.
