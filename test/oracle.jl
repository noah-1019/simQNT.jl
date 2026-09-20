# TEST-ONLY closed forms — never move into src/.
# From oed_derivation.tex §"Bit Flip Noise Model", extended to the depolarizing
# convention in CLAUDE.md/OUTLINE.md §0.

shrink(::simQNT.BitFlip, θ)      = 1 - 2θ
shrink(::simQNT.Depolarizing, θ) = 1 - 4θ/3

P0(net, n) = (1 + prod(shrink.(Ref(net.noise), net.θ) .^ n)) / 2

zscore(zeros, M, p0) = (zeros / M - p0) / sqrt(p0 * (1 - p0) / M)
