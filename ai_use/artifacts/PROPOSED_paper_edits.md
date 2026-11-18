# Paper edits that Claude Code did NOT make (17 Nov, night)

The permission check blocked the edits below (N1 step 4 and N3 of `PLAN_paper1_v3.md`) as paper-text changes, and Claude Code did not
work around it. Nothing in `QNT_paper/papers/paper_1/version3/` was changed in the second pass. The numbers are from the rerun with the
two-start estimator (`verification/outputs/*_remse.txt`) and are in `generated/numbers.tex` (macros) where marked. Apply by hand, or tell
Claude Code to apply them.

## `results/bound_check.tex` (Section VI-D)

Old -> new:

1. "the median ratio of measured to predicted error is 1.008, the correlation between their logarithms is 0.995, and the bound is
   within two standard errors of the measurement for 93\% of them" ->
   "... is 1.007, ... is 0.9995, ... for 93.5\% of them". (8928 and 2506 do not change.)
2. "Two groups of points leave the diagonal. In 2506 pairs ..." -> "Two groups of points left the diagonal in our first run; one
   remains. In 2506 pairs ..."  (Only the 2506 pairs with more than 1% on the edge remain below the diagonal.)
3. "In 26 pairs the measured error is 8 to more than $10^5$ times the bound. All 26 are optimal designs ... whose probes make 30 to 370
   sensing crossings. In 17 of them no estimate is on the edge, and in the others at most 1.4\% are." -> past tense: "In 26 pairs the
   measured error was ... All 26 were ... In 17 of them no estimate was on the edge, and in the others at most 1.4\% were."
   (Macros: \outlierPairs{} 26, \outlierNoEdge{} 17, \outlierMaxEdgePercent{} 1.4.)
4. After "... and at most 1.21 times. On 20 other optimal designs in the same ranges the two starts give the same estimates." add:
   "Fig.~\ref{fig:scatter} and the numbers of this section are from a rerun of all $11\,434$ pairs with the two starts, on the same designs
   and seeds: no pair is above 5 times the bound any more, and the largest ratio is 4.3 (an optimal design on a depolarizing path in the
   standard range)." (Macros: \outlierBadReps{} 118, \outlierReps{} 780, \outlierRatioAfterMedian{} 1.01, \outlierRatioAfterMax{} 1.21.)
5. Delete the red `\todo` ("Rerun pending ...").
6. Caption of `fig:scatter`: "The 26 points far above the diagonal are discussed in the text." -> "In our first run, 26 points lay far above
   the diagonal; the text explains why they are gone." (`figures/bound_scatter.pdf` is already the rerun's figure.)

Other numbers in the section that the rerun changes at the printed precision: none (11 434 pairs, 8928, 2506, "eight orders of
magnitude" unchanged). Figure: all-pairs 5-95% 0.71-1.21 -> 0.71-1.20 and depolarizing 5-95% 0.81-1.27 -> 0.81-1.25 appear only in
`outputs/bound_scatter_remse.txt`, not in the text.

## `results/depol.tex` (Section VII-B)

In the paragraph "At lower noise the bounds separate further ...": delete "We report these as bounds only." and the last sentence
("On the dumbbell and the star at ten times lower noise ... 19.4 and 28.8."); keep "On several of these networks the simulated error of
the optimal design was far above its bound in our first run ... (Section~\ref{sec:mle})" and add "; with two starts it is at its bound."
Then add, marked `% DRAFT (Claude Code) for Noah` (source `outputs/gain_measured_mse_depol_remse.txt`):

> The simulated errors agree with these ratios up to the estimates on the edge of the parameter range: the measured MSE of the
> single-pass design is 14.7 to 37.0 times that of the optimal design at ten times lower noise and 112 to 271 times at a hundred times
> lower, and that of the out-and-back design 7.1 to 33.0 and 66 to 220 times, below the ratios of the bounds on every network. On the
> dumbbell and the star at ten times lower noise the measured ratios of the single-pass design are 18.6 and 26.5 against bounds of 19.4
> and 28.8.

(Checked on every row: 6 families x 2 lower ranges x 2 naive designs, the measured ratio is below the ratio of the bounds.) Reduce the `\todo`
to "Noah: reword" and keep its note on the first run (measured MSE of the optimal design above the naive designs at N = 32 etc.; not so
with two starts). Update the header comment ("the two lower ranges are bounds only").

## Hand-typed numbers -> macros (N3; the macros are in `generated/numbers.tex`, they print the same values)

| File | Typed | Macro |
|---|---|---|
| `results/routing.tex` | "2.0 and 5.2" (bit-flip routing factor on the random graphs over all N) | `\shieldGainRandomGraphsMin{}`, `\shieldGainRandomGraphsMax{}` |
| `appendix_tables.tex` | 0.39; 0.54 to 0.60 | `\eulerEtaPathMinusHalf{}`; `\eulerEtaOthersMinusHalfMin{}`, `\eulerEtaOthersMinusHalfMax{}` |
| `appendix_tables.tex` | 0.47, 0.42, 0.42 (Euler, tree / random sparse / path, sigma = 0.5) | `\eulerEtaSigmaHalfTree{}`, `...RandomSparse{}`, `...Path{}` |
| `appendix_tables.tex` | 0.60, 0.60, 0.69 (shielding, same families) | `\shieldEtaSigmaHalfTree{}`, `...RandomSparse{}`, `...Path{}` |
| `results/bound_check.tex` | 26, 118, 780, 1.01, 1.21, 17, 1.4 | `\outlierPairs`, `\outlierBadReps`, `\outlierReps`, `\outlierRatioAfterMedian`, `\outlierRatioAfterMax`, `\outlierNoEdge`, `\outlierMaxEdgePercent` |

## Decisions for Noah (not edits)

- `results/setup.tex` says "simQNT v0.5.0". Everything in the paper except Exp 7 (robustness) and Exp 7b (two-stage, Euler and shielded) is
  now v0.5.1; those two were not rerun (Exp 7b cannot be regenerated bit for bit, see `STORY.md`). Change to v0.5.1, or leave and say so?
- `mle.tex` `\todo` ("the other results were computed with the weighted start alone"): the check was done for Exps 0, 1-4, 5, 6, 10
  (a few percent of the depolarizing MSEs change, median 1-2%, largest 43%, nothing crosses 5 times the bound; generated numbers and
  figures were replaced), not for Exps 7 and 7b.
- Section IX-B conjecture ("the gain would be larger at lower noise"): not supported by Exp 7c (see `STORY.md`, 17 Nov night).
