# From today to submission: step-by-step guide

Draft v1, written 2026-11-10. Target: the paper is on arXiv and submitted to an IEEE journal by
**Monday 2026-11-30**. This guide covers the paper, not the code: the code work is in
`PLAN_v0.5.md` (Track A), and each day below says which phase to launch.

## Assumptions to confirm

These shape every date below. Change them here first if they are wrong.

| # | Assumption | If it is wrong |
|---|---|---|
| 1 | **Two papers.** This submission is the static paper: formulation, closed form, column generation, scaling, robustness and a two-stage protocol. The adaptive solver comparison (Exp 8, OPAL) is a second paper. | The combined paper needs Track B (Phases 6-8) as well. That does not fit before Nov 30 at the quality the plan demands, so move the date, not the standard. |
| 2 | **An IEEE journal**, most likely IEEE Transactions on Quantum Engineering (TQE). | A different journal changes the template, the page limit and the fees in Gate 0, nothing else. |
| 3 | **Your advisor is a co-author** and can return comments within five days of getting a full draft on Nov 20. | The advisor's turnaround is the critical path. If it is longer, the arXiv date moves with it. |
| 4 | About **2 to 3 focused hours on weekdays** and a longer block on each weekend day, around classes. | With less, drop the optional items marked (opt) first. |
| 5 | The Track A runs happen in Claude Code on your Mac (or on the cluster through `hpc/`). | |

## The critical path

| Date | Gate | Passes when |
|---|---|---|
| Wed Nov 11 | **Gate 0: decisions** | Advisor has answered on split, venue, authors and review window. arXiv route is known. |
| Tue Nov 17 | **Gate 1: results freeze** | Track A is reported and committed. No experiment starts after this. |
| Fri Nov 20 | **Gate 2: full draft out** | A complete PDF with no `\todo` is with every co-author. |
| Wed Nov 25 | **Gate 3: comments in** | Every co-author's comments are resolved or answered. |
| Fri Nov 27 | **Gate 4: arXiv** | Submitted to arXiv before the weekday cutoff, with written approval from every author. |
| Mon Nov 30 | **Gate 5: journal** | Submitted through the journal's portal. |

Thursday Nov 26 is Thanksgiving. It is a buffer day and nothing is scheduled on it.

## Rules that outrank the date

1. **No number without a CSV.** Every number in the PDF comes from `results/paper/numbers.tex` (plan A7)
   or from a verification script with a saved output.
2. **No citation you have not opened.** Every entry in `refs.bib` is checked against the publisher or
   arXiv page. `REVIEW_NOTES.md` §6 lists about 20 entries that were written from memory. arXiv and IEEE
   both hold authors responsible for fabricated references.
3. **No proof you cannot redo by hand.** Much of this draft's text and several proofs were written with
   an AI system. You are the author, so you must be able to derive Theorem 2, Proposition 6 and
   Proposition 1 at a whiteboard. Two sessions below are reserved for this.
   The six lessons in the PU vault (`lectures/network-information/`, about six hours) are the material
   for it, with their own day-by-day schedule from Nov 11 to Nov 16.
4. **No submission without written approval from every author**, for arXiv and for the journal.
5. **If a gate slips, cut scope in the order given under "If you fall behind". If Gate 3 slips, the
   arXiv date slips.** Posting to arXiv is what establishes priority, and the journal has no deadline, so
   "arXiv by Nov 30, journal the week after" is an acceptable outcome. A rushed paper is not.

---

## Gate 0. Tonight and Wednesday Nov 11: decisions and unblockers

- [ ] **Review and commit the plan changes.** In `simQNT.jl`: `git diff`, then commit
      `PLAN_v0.5.md` and `experiments/README.md` ("Plan: Track A / Track B and amendments A1-A8").
- [ ] **Email your advisor today.** Ask for answers by Wednesday night. Template at the end of this file.
      The six questions: split into two papers, venue, author list and order, a review window of
      Nov 20-25, how the open-access fee would be paid, and the arXiv route.
- [ ] **arXiv route.** Since January 2026 a first-time submitter needs an endorsement from an established
      arXiv author in the same field. An institutional email is no longer enough on its own
      (https://blog.arxiv.org/2026, https://info.arxiv.org/help/endorsement.html). Create your arXiv
      account now, start a submission to `quant-ph` to see whether it asks for an endorsement, and ask your
      advisor either to endorse you or to submit from their account. Do not leave this for Nov 27.
- [ ] **ORCID.** Create one if you do not have it. IEEE's submission portal asks for it.
- [ ] **Pick the venue with your advisor.** What I found on 2026-11-10 is in the table below. Check each
      journal's own page before relying on it.

| Venue | Length | Cost | Fit |
|---|---|---|---|
| IEEE Trans. on Quantum Engineering | I did not find a stated page cap. Check the author guide. | Open access only, with an article processing charge of about US$2,100 after acceptance. DOAJ lists a waiver policy (https://www.doaj.org/toc/2689-1808) | Closest in subject |
| IEEE Transactions on Networking | 16 pages, and a charge for each page over 10 (https://www.comsoc.org/publications/journals/ieee-tnet/policies-guidelines) | Page charges; open access is optional | Where network tomography lives |
| IEEE Trans. on Network Science and Engineering | 12 pages at first submission; the appendix can be supplemental (https://comsoc.org/publications/journals/ieee-tnse/ieee-transactions-network-science-and-engineering-information) | Page charges over 10 pages | Possible |
| IEEE QCE 2027 (conference) | About 10 pages (from memory, not checked) | Registration | The star-network QNT papers appeared at QCE. Its deadline is in spring, so it does not fit Nov 30 |

- [ ] **Start Track A.** In Claude Code, from `simQNT.jl/`, with the prompt below. Use the same prompt with
      the next phase each day, and read each report before launching the next phase.

> Read `ai_use/artifacts/PLAN_v0.5.md`, `experiments/README.md` and `CLAUDE.md`. Do Phase 0 and Phase 1
> only (C1, C2 and A1). Stop and report in the README's "Reporting back" format.

---

## Stage 1. Nov 11 to Nov 17: results (agent) and restructuring (you), in parallel

The agent runs one phase a day. While it runs, you reshape the paper. Work on a new branch of
`QNT_paper`: `git checkout paper-restructure && git checkout -b paper1`.

### Target structure of paper 1 (aim for 14 to 16 journal pages; it is 24 now)

| # | Section | From the current draft | Pages |
|---|---|---|---|
| I | Introduction | Four contributions, not five. The adaptive bullet becomes "a bound on the cost of a wrong design point and a two-stage protocol that needs no prior knowledge" | 1.25 |
| II | Related work | Keep, tighten. Reword Table I (see "Reviewer-proofing") | 0.75 |
| III | System model | As is. Shorten the Bernoulli derivation of `P_even` | 1.5 |
| IV | Probe information and the design problem | Merge Sections IV and V. The SDP becomes one sentence. Cite the equivalence theorem instead of proving it | 2.5 |
| V | Optimal designs | Closed form with its proof, column generation, rounding. After C1 the paragraph about the pruning loss goes | 3 |
| VI | Designing without knowing θ | The MLE (Section VII now), Proposition 6 with its table of worst-case costs, and the two-stage protocol. Replaces "Adaptive Protocol Design" | 1.25 |
| VII | Numerical results | Setup with half a column on the simulator and its validation, then the six results below | 4.5 |
| VIII | Discussion and limitations | Keep. Add the per-probe versus per-channel-use statement and the multicast table | 0.75 |
| IX | Conclusion | Rewrite last | 0.25 |
| | Appendix | Only what is not textbook: support size can be cited, Corollary 2 stays, the Monte-Carlo estimators shrink to half a column | 0.5 |

Figures: at most seven, down from ten full-width ones. (1) bound versus error on the dumbbell, (2) A value
versus N with the bit-flip Euler lines of Exp 6 added, (3) MSE/CRB ratio, (4) probes required versus N,
(5) gain over naive designs by θ range, (6) robustness and two-stage efficiency, (7) `P0` at the optimum
versus θ. The D-criterion results become table rows.

Move to `QNT_paper/paper2/` (do not delete): Algorithm 3, the regret definitions, the solver paragraphs,
the solver table, Lemma 5 and `results/adaptive.tex`. The simulator's code listing and module table go to
the simQNT README.

### Day by day

**Wed Nov 11.** Agent: Phases 0 and 1.
- [ ] Create the `paper1` branch. Switch `main.tex` to the journal's template (for a generic IEEE journal,
      `\documentclass[journal]{IEEEtran}`; TQE has its own template). Build and note the page count.
- [ ] Move the paper 2 material into `paper2/`. Build again.

**Thu Nov 12.** Agent: Phase 2 (Exp 6, bit flip with Euler routing).
- [ ] Merge Sections IV and V. Cut the SDP to one sentence, Appendix A to citations, and the simulator
      section to half a column inside the results setup.
- [ ] Read the Phase 1 report: which paper numbers changed against v0.4?

**Fri Nov 13.** Agent: Phase 3 (Exp 5 with the low-noise arm, A2).
- [ ] Read in full: Wang et al. arXiv:2511.01074 and arXiv:2504.21549, and De Andrade et al.
      arXiv:2307.05854. Also read "A benchmarking procedure for quantum networks" (arXiv:2103.01165) and
      "Optimized experiment design and analysis for fully randomized benchmarking" (arXiv:2312.15836).
      The last two are not cited yet. They concern sequence-length design for exponential decays, which
      bears on how new `n*` and `Q*` are. I saw only search excerpts of them, so judge them yourself.
- [ ] Adjust Related Work and the wording of the `Q*` claim to what you find.

**Sat Nov 14 (long block).** Agent: Phase 5 (Exps 7 and 7b).
- [ ] **Own-the-math session 1.** Without the draft open, derive: the QFIM of a probe (eq. for
      `F_n`), `u*` and `Q*`, Lemmas 1 to 4 and Theorem 2. Then compare with the paper line by line.
      Anything you cannot reproduce is either rewritten in your words or flagged for your advisor.
- [ ] Write Section VI's skeleton (MLE, Proposition 6, the two-stage protocol).

**Sun Nov 15 (long block).** Agent: Phase 4 (Exps 9 and 10).
- [ ] **Own-the-math session 2.** Proposition 1 (identifiability), Proposition 6 (Kantorovich),
      Corollary 2, and the efficiency bound.
- [ ] Draft the proposition for plan item A5(a): `|0⟩` with a Z measurement is optimal among single-qubit
      inputs without an ancilla. (Corrected 2026-11-12: an idle ancilla gives no gain for bit flip, but it does
      for depolarizing noise, by a factor 3(1+Q)/(1+3Q) between 1.5 and 3. State the scope as "no ancilla".) The derivation is five lines once the output Bloch vector
      is written down.

**Mon Nov 16.** Agent: Phase T and Phase 9a.
- [ ] Write the per-probe versus per-channel-use paragraph and its small table from A5(c).
- [ ] Read the Exp 5 and Exp 7b reports and decide the headline numbers for the abstract.

**Tue Nov 17. Gate 1: results freeze.** Agent: Track A wrap-up (A7, A8).
- [ ] Look at every figure at print size.
- [ ] Confirm `results/paper/numbers.tex` exists and the paper builds with it.
- [ ] Decide what is in and what is out. After tonight no new experiment starts.

### If you fall behind in Stage 1

Cut in this order, and say in the paper what was not done: A5(b) certificate radius, Phase 9a (keep one
discussion paragraph with the closed-form numbers already in `REVIEW_NOTES.md` §8), the largest M of
Exp 10, the Euler half of the low-noise arm. Do **not** cut Exp 6, Exp 5 under the shield, or Exp 7b:
they carry the three claims the paper most needs.

---

## Stage 2. Nov 18 to Nov 20: write the results in

**Wed Nov 18.**
- [ ] Results VII-A to VII-C: setup, bound versus error, scaling with the shield comparison (Exp 6).
      Every number is a macro from `numbers.tex`.

**Thu Nov 19.**
- [ ] Results VII-D to VII-F: gain over naive designs (Exp 5), budget and constants (Exps 4, 9, 10),
      robustness and two-stage (Exps 7, 7b). Add the multicast table to the discussion.
- [ ] `grep -rn '\\todo' main.tex version2/` returns nothing except the author block.

**Fri Nov 20. Gate 2: full draft out.**
- [ ] Rewrite the abstract (150 to 200 words: problem, formulation, closed form with `Q*`, routing versus
      noise, the two-stage result) and the contributions, discussion and conclusion.
- [ ] Build. Check the page count against the target.
- [ ] Send the PDF to every co-author with three specific asks: (1) is the positioning against Wang et al.
      and De Andrade et al. fair, (2) are Theorem 2 and Proposition 6 stated at the right generality,
      (3) anything that must change before it is public. Ask for comments by Wed Nov 25.

---

## Stage 3. Nov 21 to Nov 25: audits while the draft is in review

**Sat Nov 21. Citation audit.**
- [ ] Open the publisher or arXiv page of every entry in `refs.bib`. Check authors, title, venue, year,
      volume and pages. Start with the list in `REVIEW_NOTES.md` §6. Replace arXiv entries with the
      published version where one exists. Remove uncited entries.
- [ ] For each citation in the text, confirm the cited paper says what the sentence claims.

**Sun Nov 22. Number and reproducibility audit.**
- [ ] Run every script in `QNT_paper/verification/` and compare with `outputs/`.
- [ ] Pick 15 numbers from the PDF at random and trace each to a CSV row.
- [ ] Clone `simQNT.jl` into a fresh folder, run `Pkg.test()` and `run_all.jl --quick`.

**Mon Nov 23. Release and front matter.**
- [ ] Make `simQNT.jl` public, tag `v0.5.0`, archive it on Zenodo and cite the DOI in the paper.
      Add a "Reproducing the paper" section to its README.
- [ ] Author block, affiliations, funding footnote, acknowledgments.
- [ ] **AI disclosure.** IEEE requires AI-generated text, figures and code to be disclosed in the
      acknowledgments, naming the system, the sections, and the level of use
      (https://open.ieee.org/author-guidelines-for-artificial-intelligence-ai-generated-text/).
      Draft at the end of this file. Agree the wording with your advisor.

**Tue Nov 24. Cold read.**
- [ ] Print the PDF and read it start to finish with a pen. Check notation (one symbol, one meaning),
      every figure caption, every cross-reference, and that each claim in the abstract appears with a
      number in the results.
- [ ] Apply the "Reviewer-proofing" list below.

**Wed Nov 25. Gate 3: comments in.**
- [ ] Resolve every co-author comment. Send the revised PDF back and ask for written approval to post.

**Thu Nov 26.** Thanksgiving. Buffer.

---

## Stage 4. Nov 27 to Nov 30: arXiv, then the journal

**Fri Nov 27. Gate 4: arXiv.**
- [ ] Written approval from every author is in your inbox.
- [ ] Package the source: `main.tex`, `version2/`, `figures/` (PDF), `numbers.tex`, the `.bbl` file, and no
      build products. Remove the `\todo` macro. Compile the package in a clean folder with `pdflatex`
      only, since arXiv does not run with shell escape.
- [ ] Submit to `quant-ph`, cross-list `cs.NI`. Choose the arXiv license with your advisor, and check that
      it is compatible with the journal's own license.
- [ ] Submit before arXiv's weekday cutoff. It was 14:00 US Eastern, noon in Phoenix, when I last knew it.
      Confirm the cutoff and the holiday schedule on arxiv.org. A first submission can also be held for
      moderation, which is why this is Friday and not Monday.

**Sat Nov 28 and Sun Nov 29. Journal package.**
- [ ] Create the account on the journal's submission portal. Enter the metadata and keywords.
- [ ] Cover letter: what the paper shows in three sentences, why it fits the journal, the arXiv
      identifier, that it is not under review elsewhere, and the planned companion paper on adaptive
      solvers so the editor sees the two do not overlap.
- [ ] Check the journal's formatting checklist against the PDF once more.

**Mon Nov 30. Gate 5: journal.**
- [ ] Submit. Save the confirmation.
- [ ] If the journal's preprint policy asks for a notice on the arXiv version once the paper is submitted
      (IEEE's subscription journals do: https://comsoc.org/electronic-posting-policy), post a v2 with it.
- [ ] Tell your co-authors. Then start Track B.

---

## Reviewer-proofing: apply on Nov 24

1. **Scope of "globally optimal".** State it once, precisely: optimal over single-qubit, unentangled
   probes, per probe sent. Add the input-state proposition (A5a) and the channel-use table (A5c).
2. **Credit for the bypass.** The abstract describes the Hadamard sandwich without saying it is known.
   Say "the bypass of Wang et al." in the introduction's first mention, and consider using their word
   "bypass" throughout instead of introducing "shield".
3. **Table I.** "Nothing (compares protocols)" and "Nothing (identifiability)" describe likely reviewers'
   papers. Write what those papers do: "Protocol comparison by QFI", "Identifiability, SPAM".
4. **What "OED helps" rests on.** Lead with the low-noise numbers of Exp 5, not the factor 1.3 to 1.9 at
   N = 7.
5. **The true-θ assumption.** The introduction should say in its second-to-last paragraph that designs
   are local, and point to Section VI's bound and two-stage result.
6. **Euler-routing optimality.** Say "certified over the candidate set, and exhaustively for N <= 6",
   with the finite radius of A5(b) if it was done.
7. **Assumption 1.** One paragraph on what breaks first with imperfect gates: a shielded crossing is
   exposed to any phase-flip component, so long transits accumulate error.

## Email to your advisor (send today)

> Subject: QNT paper: plan to submit by Nov 30, six quick questions
>
> I would like to post the QNT experiment-design paper to arXiv and submit it by Nov 30. The draft is 24
> pages and the adaptive-solver section has no results yet, so I propose splitting it: paper 1 is the
> static design problem (closed form, column generation, scaling, a robustness bound and a two-stage
> protocol), and the adaptive solver comparison becomes paper 2. Could you tell me by Wednesday:
>
> 1. Do you agree with the split?
> 2. Which venue? My default is IEEE Transactions on Quantum Engineering (open access, with a fee after
>    acceptance). IEEE Transactions on Networking is the alternative (16-page limit).
> 3. Who should the authors be, and in what order?
> 4. I can send a complete draft on Fri Nov 20. Could you review it by Wed Nov 25?
> 5. If the venue charges a fee, is there funding or a waiver for it?
> 6. arXiv now requires an endorsement for first-time submitters. Could you endorse me for quant-ph, or
>    would you rather submit it from your account?
>
> I used an AI system for parts of the writing, figures and code. I am checking every proof, number and
> reference myself, and IEEE requires a disclosure in the acknowledgments. I will send proposed wording.

## AI disclosure: draft wording

Edit this until it is exactly true, and name the sections.

> The authors used Claude (Anthropic) to draft and edit text in Sections [list], to write parts of the
> simulation, plotting and verification code in simQNT.jl, and to check derivations. All analysis,
> proofs, numerical results and references were verified by the authors, who take full responsibility
> for the content of this article.

## After submission: paper 2

Track B of the plan (Phases 6 to 8 and 9b), the material in `QNT_paper/paper2/`, and the open question
the draft already names: whether OPAL's regret bound survives when the probes themselves change with the
estimate. The criterion does not jump when `n*` does, so a proof may exist. That question is the core of
the second paper.
