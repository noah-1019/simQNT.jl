# How AI was used

This page says which parts of this repository were written with an AI system, what the author
did, and how the results were checked. It covers the code, scripts and documents in this
repository and in [simQNT-experiments](https://github.com/noah-1019/simQNT-experiments), the
separate repository that holds the experiments behind the paper. Paths below that start with
`experiments/` or `hpc/` are in simQNT-experiments. The accompanying paper has its own statement.

## Summary

simQNT was **co-developed by the author, Noah Plant, and Claude** (Anthropic), a large language
model, used mainly through Claude Code, Anthropic's coding agent, between September and
December 2026. The models were Claude Sonnet 5, Claude Sonnet 5.5 and Claude Opus 5.5. The author and the AI both wrote substantial parts of the code. The author set the
research questions and the requirements, directed the design, and validated the results. The AI
wrote a large share of the package code, most of the experiment scripts and the planning
documents, and ran many of the experiment campaigns. The author is responsible for the content of
this repository.

## What the AI did, part by part

| Part of the repository | What the AI did | What the author did |
|---|---|---|
| Package code and tests: `src/`, `test/`, `ext/` | Wrote a large share of the code and tests, phase by phase, from written specifications | Set the requirements and scope (`CLAUDE.md`), chose the design and API, wrote parts of the code, decided on changes, checked the results |
| Experiment, plotting and cluster scripts: `experiments/` and `hpc/` in simQNT-experiments, `benchmark/` here | Wrote most of the scripts and ran many of the long experiment campaigns on the author's laptop, keeping run logs | Chose the experiments and their parameters, decided how to run them, reviewed the results and figures |
| Planning documents: `ai_use/artifacts/` | Drafted the outlines, implementation plans, run logs and proposed edits, at the author's request | Asked for them, reviewed and edited them, and decided what was implemented |
| Documentation: this site, `README.md`, the docstrings | Drafted them from the source code | Decided what the documentation should contain, including this statement |

`ai_use/artifacts/` also contains documents written for an **earlier draft of the paper**
(`PLAN_paper1_v3.md`, `PROPOSED_paper_edits*.md`, `RUN_STATUS_paper1_v3.md`). They are kept as a
record of how the experiments were planned and run. They are not the text of the published paper.

## How the work was done

The usual cycle was:

1. The author wrote down what was needed: the project brief in `CLAUDE.md`, or a request in a
   Claude Code session.
2. The AI drafted a detailed plan (`ai_use/artifacts/OUTLINE*.md`, `PLAN_*.md`), and the author
   reviewed and corrected it.
3. The AI implemented the plan one phase at a time, writing tests first, and committed each phase
   once its tests passed.
4. The author reviewed the results and decided what to do next.

The instructions given to the AI are part of the repository: `CLAUDE.md` (the project brief) and
`experiments/CLAUDE.md` (the rules for the experiment work, including "never invent or estimate a
result", "report negative results plainly" and "do not change a seed, grid or threshold to make a
result look better").

## How the results were checked

AI-written code can be wrong in ways that look right, so the results do not rest on reading the
code alone:

- **Tests.** The package has a test suite of about 150,000 checks (`test/`; 149,404 pass on
  Julia 1.12.6), run by continuous integration on every push. Many of them compare simulations with closed-form predictions, such
  as the measured `P₀` of a probe against `(1 + Q(n))/2`.
- **Theory against simulation.** The experiments check the simulator against results that are
  known independently: the single-channel constants `Q* ≈ 0.451` and `P₀* ≈ 0.7254` (Exp 9), the
  convergence of the estimator's error to the Cramér–Rao bound (Exps 0, 3 and 10), and the
  Kiefer–Wolfowitz optimality certificates of the designs.
- **Recorded validations.** Every validation of a change writes its expected value, measured
  value and tolerance to a CSV (`experiments/results/validation*/`).
- **No hand-typed numbers.** The numbers in the paper are written by a script from the result CSVs
  (`experiments/paper_numbers.jl`).
- **Negative findings were kept.** For example, the estimator outliers found in Exp 5 were
  diagnosed and fixed in v0.5.1, and the results before and after the fix are both kept
  (`experiments/results/diagnostics/`, `experiments/results/v0.5.1_audit/`).

## Where to see the AI's contribution

- **Commit history.** Commits made with Claude carry a `Co-Authored-By: Claude …` trailer that
  names the model: 47 of the first 56 commits (September to November 2026), 16 with Claude
  Sonnet 5, 23 with Claude Sonnet 5.5 and 8 with Claude Opus 5.5. The documentation and the
  reorganization for publication (December 2026) were done with Claude Opus 5.5.
- **`ai_use/artifacts/`**: the AI-drafted plans, outlines and run logs, with the author's edits.
- **`CLAUDE.md`** and **[`experiments/CLAUDE.md`](https://github.com/noah-1019/simQNT-experiments/blob/main/experiments/CLAUDE.md)**: the instructions the AI worked from.
