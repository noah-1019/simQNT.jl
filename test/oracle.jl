# TEST-ONLY closed forms — never move into src/.

P0(net, n) = (1 + prod(simQNT.shrink.(Ref(net.noise), net.θ) .^ n)) / 2

zscore(zeros, M, p0) = (zeros / M - p0) / sqrt(p0 * (1 - p0) / M)
