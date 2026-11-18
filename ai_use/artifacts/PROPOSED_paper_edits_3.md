# Proposed paper edits 3: smoother figures (18 Nov 2026)

Captions and sentences for Claude (cloud) to apply in `QNT_paper/papers/paper_1/version3/`. Each item gives the file, the old text,
the new text and the source of the numbers. Numbers written as macros come from `generated/numbers.tex` (already copied); numbers
written out are from the CSV named in the item.

---

## 1. Fig. 5, the constants (`crossings.tex`)

Source: `simQNT.jl/experiments/results/exp9_constants_dense.csv` (36 values of theta from 0.001 to 0.45, log-spaced, both noise models;
depolarizing also at 0.5, 0.55, 0.6, 0.65 and 0.7; 2x10^6 runs each, 77 points). Largest deviation 2.42 standard errors; 75 of the 77
points inside their 95% interval (about 73 expected).

**`crossings.tex` line 74, old:**
> For ten values of $\theta$ from 0.001 to 0.45 and both noise models, we simulated $2\times10^{6}$ runs of the optimal single-channel probe (Fig.~\ref{fig:exp9}).

**new:**
> For 36 values of $\theta$ from 0.001 to 0.45, spaced evenly in $\log\theta$, and both noise models, and for depolarizing channels also up to $\theta=0.7$, we simulated $2\times10^{6}$ runs of the optimal single-channel probe (Fig.~\ref{fig:exp9}).

(The next sentence, "All \pZeroPoints{} measured frequencies agree ... \pZeroMaxAbsZ{} standard errors", stays; the macros are now 77 and
2.42.)

**Caption of `fig:exp9`, old:**
> Frequency of outcome $0$ for the optimal single-channel probe versus $\theta$, for both noise models, with $2\times10^{6}$ runs per point. Dashed: the universal value $P_0^\star=0.7254$. The departures at high noise come from rounding the number of crossings to an integer.

**new:**
> Frequency of outcome $0$ for the optimal single-channel probe versus $\theta$, for both noise models, with $2\times10^{6}$ runs per point and 95\% error bars. Solid: the prediction $(1+q^{n^\star})/2$ with the integer optimum $n^\star$, whose jumps make the sawtooth. Dashed: the universal value $P_0^\star=0.7254$, which the prediction approaches as $\theta$ falls.

---

## 2. Fig. 8, single pass versus optimal (`results/bitflip.tex`)

Source: `simQNT.jl/experiments/results/exp5_gain_sweep.csv`. Twenty noise scales s from 1 to 300, log-spaced (every theta of a draw
divided by s; mean theta from 0.23 down to 4.5x10^-4), six families at the grid point nearest N = 16, draws 1-10, bit flip with Hadamard shielding, bounds only. At s = 1, 10
and 100 it reproduces the Exp 5 bounds exactly (largest relative difference 0 over 360 rows).

**Caption of `fig:exp5`, old:**
> Bit flip with Hadamard shielding: A value of the single-pass design (BypassUnicast) over the A value of the optimal design versus the mean $\theta$ of the network, for all six families at $N$ near 16 and the three ranges of $\theta$. Dashed: the small-$\theta$ law $0.162/\bar\theta$.

**new:**
> Bit flip with Hadamard shielding: A value of the single-pass design (BypassUnicast) over the A value of the optimal design versus the mean $\theta$ of the network, for all six families at $N$ near 16, with every $\theta$ of the standard range divided by 20 factors from 1 to 300 (ratio of means over 10 draws; the factors 1, 10 and 100 are the three ranges of Exp~5). Solid: the exact ratio $H(n^\star\ell)/H(\ell)$ for a network in which every channel has the same $\theta$, with the integer optimum $n^\star$. Dashed: the small-$\theta$ law $0.162/\bar\theta$.

---

## 3. Fig. 11, the routing factor (`results/routing.tex`)

Source: `simQNT.jl/experiments/results/exp6_routing_draws40_{bitflip,depol}.csv` (draws 1-40; draws 11-40 are new, designs only).
Numbers: `generated/numbers.tex`, `generated/table_exp6.tex`, `generated/table_exp12.tex`. Per-(family, N) values with their 95%
intervals: `simQNT.jl/experiments/results/exp6_draws40_points.csv`.

**Caption of `fig:exp6`, old (last sentence):**
> Bands: $\pm1$ standard deviation over draws.

**new:**
> Points: the ratio of the mean A values over 40 draws. Bands: 95\% bootstrap interval of that ratio over the draws, i.e.\ how well the mean is known (not how much networks differ).

**Line 29, old:**
> It is \shieldGainRandomDense{} to \shieldGainTree{} on the random graphs and the complete binary tree at $N=64$. On the tree it grows with $N$, as the network gets deeper. On the random graphs it shows no trend with $N$ for either noise model, and stays between \shieldGainRandomGraphsMin{} and \shieldGainRandomGraphsMax{} for bit flip at every size we tested.

**new:**
> It is \shieldGainRandomDense{} to \shieldGainRandomSparse{} on the random graphs and the complete binary tree at $N=64$. On the tree it grows with $N$, as the network gets deeper. On the random sparse graphs it shows no trend with $N$ for either noise model. On the random dense graphs it is flat up to $N=24$ and then falls, from about 3.4 to 2.1 for bit flip and from 2.0 to 1.5 for depolarizing networks at $N=64$, as more channels touch a terminal node. For bit flip it stays between \shieldGainRandomGraphsMin{} and \shieldGainRandomGraphsMax{} on both random families at every size we tested.

Why: with 40 draws the random sparse value at N = 64 (3.80) is above the tree's (3.74), so "\shieldGainRandomDense{} to \shieldGainTree{}"
no longer spans the four numbers. And "no trend" does not hold on random dense: N = 16 and 24 give 3.43 [2.98, 3.88] and 3.49 [3.07, 3.97]
(bit flip), N = 64 gives 2.14 [2.05, 2.23]; depolarizing 1.96 [1.84, 2.09] and 2.04 [1.92, 2.18] against 1.53 [1.49, 1.57]. The intervals
do not overlap. The reason given ("as more channels touch a terminal node") is a guess, not checked; drop it if you prefer.

**Line 30, the source comment, old:**
> % Per-N values: simQNT.jl experiments/results/diagnostics/exp6_pattern_table.csv (17 Nov).

**new:**
> % Per-N values (40 draws, 95% intervals): simQNT.jl experiments/results/exp6_draws40_points.csv (18 Nov).

**Line 39, old:**
> while routing changes the cost by anything from $1\%$ on a star to five orders of magnitude on a depolarizing path and ten on a bit-flip one.

**new:**
> while routing changes the cost by anything from $1\%$ on a star to six orders of magnitude on a depolarizing path and eleven on a bit-flip one.

Why: \routingFactorPath{} is now 6.2x10^5 (was 3.5x10^5) and \shieldGainPath{} 8.3x10^10 (was 1.9x10^10). On the path the ratio of means is
dominated by a few draws, so it moves a lot with more draws; the 95% interval at N = 31 is 1.9x10^10 to 1.9x10^11 for bit flip and
3.7x10^5 to 9.6x10^5 for depolarizing.

---

## 4a. Fig. 10, runs required versus N (`results/netsize.tex`)

Source: `simQNT.jl/experiments/results/scaling_random_draws30.csv` (draws 11-30 on random sparse and random dense, both noise models,
A-optimal, with MSE) together with draws 1-10 of `scaling.csv`. `generated/table_exp4.tex` and the four
`\budgetSlope{Bitflip,Depol}{RandomSparse,RandomDense}` macros now use 30 draws on the random families (all other numbers stay on 10).
Slopes, M_crb (M_emp), old -> new: random sparse bit flip 1.00 (0.99) -> 1.01 (1.01); random sparse depolarizing 1.06 (1.26) -> 1.09 (1.23);
random dense bit flip 1.00 (1.02) -> 1.00 (1.01); random dense depolarizing 0.94 (0.94) -> 0.96 (0.97).

**Caption of `fig:exp4`, old (part):**
> with whiskers of $\pm1$ standard deviation over draws

**new:**
> with whiskers of $\pm1$ standard deviation over draws (30 draws on the random graphs, 10 on the other families)

**Line 29, old (two places):**
> On the star, the dumbbell and the random graphs they stay near it: the slope of $M_{\text{crb}}$ is within 0.07 of 1, and the lines run parallel to the bit-flip ones.

> The empirical slopes agree with the bound to within 0.07, except on the random sparse graphs (1.27 against \budgetSlopeDepolRandomSparse), where the estimator is not yet at the bound at large $N$ (Section~\ref{sec:fails}).

**new:**
> On the star, the dumbbell and the random graphs they stay near it: the slope of $M_{\text{crb}}$ is between \budgetSlopeDepolDumbbell{} and \budgetSlopeDepolRandomSparse{}, and the lines run parallel to the bit-flip ones.

> The empirical slopes agree with the bound to within 0.07, except on the random sparse graphs (1.23 against \budgetSlopeDepolRandomSparse), where the estimator is not yet at the bound at large $N$ (Section~\ref{sec:fails}).

Why: with 30 draws the random sparse depolarizing slope is 1.09 (1.095), no longer within 0.07 of 1; the hand-typed 1.27 is the old
M_emp slope (1.255 with 10 draws, 1.225 with 30). The bit-flip sentence (line 26, "between 1.00 and 1.07 on all six") still holds
(1.004 to 1.065).

---

## 4b. Fig. 13, the two-stage protocol (`unknown.tex`, `appendix_verify.tex`)

Source: `simQNT.jl/experiments/results/exp7b_two_stage_v051.csv` (Exp 7b rerun with simQNT v0.5.1, both estimator starts, the fixed
seeds; 145,800 rows). Shielded bit-flip cells: 10 draws x 30 repetitions, both first stages, as before. Euler depolarizing cells
(N <= 17): now 10 draws x 30 repetitions (were 5 x 10). Hand-typed numbers below: `simQNT.jl/experiments/results/exp7b_v051_summary.txt`
(written by `experiments/summarize_exp7b.jl`, which reproduces every old number from the old file, except "3612", where the old file has
3600 second-stage designs). The `\twoStage*` macros are regenerated in `generated/numbers.tex`.

Note: \twoStageIsolatedRatioTenthMin{} and \twoStageIsolatedRatioFifthMin{} are now 0.99 and 0.97 (below 1: an MSE slightly below the
oracle's on one network, within the standard error). "between 0.99 and 1.3 times the oracle's" reads oddly; consider "at most
\twoStageIsolatedRatioTenthMax{} times the oracle's at f = 0.1 and at most \twoStageIsolatedRatioFifthMax{} times at f = 0.2".

**Caption of `fig:exp7b`, old (end):**
> Bottom: depolarizing under Euler routing ($N\leq17$, 5 draws, 10 repetitions).

**new:**
> Bottom: depolarizing under Euler routing ($N\leq17$, 10 draws, 30 repetitions).

**`unknown.tex` line 72, old (optional, see the note above):**
> the MSE is between \twoStageIsolatedRatioTenthMin{} and \twoStageIsolatedRatioTenthMax{} times the oracle's at $f=0.1$ and between \twoStageIsolatedRatioFifthMin{} and \twoStageIsolatedRatioFifthMax{} times at $f=0.2$, on every family.

**new:**
> the MSE is at most \twoStageIsolatedRatioTenthMax{} times the oracle's at $f=0.1$ and at most \twoStageIsolatedRatioFifthMax{} times at $f=0.2$, on every family.

(Same line, "at $f=0.02$ and $N=64$ ... still ten times worse": holds, 9.4 to 10.4.)

**`unknown.tex` line 78, old:**
> costs 1.33 to 1.42 times the oracle's MSE. A single design computed at a \emph{flat guess} of $\theta_i=0.175$ for every channel, the middle of our range, costs 1.31 to 1.41 times.

**new:**
> costs 1.18 to 1.45 times the oracle's MSE. A single design computed at a \emph{flat guess} of $\theta_i=0.175$ for every channel, the middle of our range, costs 1.26 to 1.45 times.

("The two-stage protocol with $f$ between 0.1 and 0.2 improves on both" still holds: at f = 0.1 and at f = 0.2 the isolated two-stage
MSE is below both baselines on all 10 networks.)

**`unknown.tex` line 85, old:**
> about the same as the factor of 1.21 to 1.33 in our standard range.

**new:**
> about the same as the factor of 1.22 to 1.38 in our standard range.

(This is the flat-guess MSE over the isolated two-stage MSE at f = 0.2 in the standard range, from Exp 7b. The low-noise numbers in the
same paragraph are from Exp 7c, which was already v0.5.1, and do not change.)

**`unknown.tex` line 88, old:**
> On depolarizing networks of up to 17 channels the median efficiency at $20\,000$ runs is 0.07, 0.69 and 0.83 at $f=0.02$, 0.1 and 0.2, and at $f=0.2$ the MSE is still up to 2.0 times the oracle's (Appendix~\ref{app:verify}).

**new:**
> On depolarizing networks of up to 17 channels the median efficiency at $20\,000$ runs is 0.09, 0.69 and 0.85 at $f=0.02$, 0.1 and 0.2, and at $f=0.2$ the MSE is still up to 2.9 times the oracle's (Appendix~\ref{app:verify}).

**`appendix_verify.tex` line 9, old (last sentence about the two starts):**
> The simulations of Section~\ref{sec:unknown} were not rerun and use the weighted start alone (\simqnt{} v0.5.0).

**new:**
> The simulations of Section~\ref{sec:wrong} were not rerun and use the weighted start alone (\simqnt{} v0.5.0). Those of Section~\ref{sec:twostage} were rerun in full with both starts (\simqnt{} v0.5.1).

**`appendix_verify.tex` line 25, old:**
> Spending the whole budget on out-and-back probes, with no second stage, costs 1.4 to 15 times the oracle's MSE, and 150 to 260 times on the path.

**new:**
> Spending the whole budget on out-and-back probes, with no second stage, costs 1.3 to 15 times the oracle's MSE, and 140 to 250 times on the path.

(Bound: "Every run satisfies the two-stage bound": holds, 0 violations in 72,000 shielded two-stage runs; the margins are the macros.)

**`appendix_verify.tex` line 27, old:**
> and a single column generation run then took up to 8 minutes at $N\approx16$ and was impractical at $N=64$. We therefore ran depolarizing networks only up to $N=17$, with 5 draws and 10 repetitions. The MSE is within two standard errors of the oracle's at $f=0.1$ on the star and the paths and at $f=0.2$ on the complete binary tree, but it is still 1.25 and 2.0 times the oracle's at $f=0.2$ on the 17-channel dumbbell and the 16-channel random sparse graph. Two of the 3612 second-stage designs could not be computed, because the information matrix at the clipped estimate was too ill-conditioned, and are left out.

**new:**
> and a single column generation run then took up to 5 minutes at $N\approx16$ and was impractical at $N=64$. We therefore ran depolarizing networks only up to $N=17$, with 10 draws and 30 repetitions. The MSE is within two standard errors of the oracle's at $f=0.1$ on the star and the 15-channel path, but at $f=0.2$ it is still 1.19, 1.44 and 1.46 times the oracle's on the 17-channel dumbbell, the 16-channel random sparse graph and the complete binary tree, and 2.9 times on the 7-channel path, where the flat guess (1.5 times) does better at every $f$. Three of the 21\,600 second-stage designs could not be computed, because the information matrix at the clipped estimate was too ill-conditioned, and are left out.

Why: with 5 x 10 the 7-channel path looked fine (1.19 +- 0.83 at f = 0.2); with 10 x 30 it is 2.90 +- 0.30, and the tree at f = 0.2 is
1.46 +- 0.11, no longer within two standard errors. Longest design: 276 s (path, N = 15; the other Euler cells up to 239 s, the star 15 s).
The old "8 minutes" came from the v0.5.0 run; its design times were likely inflated by the machine sleeping or swapping. "21 600" counts
all budgets and fractions, as "3612" did (the old file has 3600). Optional: the "8 minutes" can simply become "several minutes".
