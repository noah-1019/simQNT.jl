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
