# Port of ../SDP_solver/src/bit_flip.py — topology-free QFIM model. Every
# function here takes q = shrink.(noise, θ) directly, never θ or noise.

const U_STAR = 1.5936242600400400                # root of u + 2exp(-u) = 2

info_profile(u) = u^2 / expm1(u)                 # Python H(u): information profile along a ray

n_star(q) = @. U_STAR / (2 * log(1 / q))         # continuous single-edge optimum (== 0.7968121 / -log(q))

function best_length(qi::Real; cap::Union{Nothing,Integer} = nothing)
    lt = log(1 / qi)
    c0 = U_STAR / (2 * lt)
    cands = unique([max(1, floor(Int, c0)), max(1, ceil(Int, c0))])
    if cap !== nothing
        filtered = filter(<=(cap), cands)
        cands = isempty(filtered) ? [Int(cap)] : filtered
    end
    scores = [info_profile(2 * c * lt) for c in cands]
    return cands[argmax(scores)]
end

# l_i = -log(q_i) >= 0, the per-crossing log-shrinkage; Q(n) = exp(-<n, l>).
log_shrinkage(q::AbstractVector{<:Real}) = -log.(q)

# Q(n) = prod_i q_i^{n_i} for every row of X, computed in log space.
bloch_length(X::AbstractMatrix{<:Real}, q::AbstractVector{<:Real}) = exp.(X * log.(q))
bloch_length(n::AbstractVector{<:Real}, q::AbstractVector{<:Real}) = bloch_length(reshape(n, 1, :), q)[1]

# Scalar information weights w(n) = 4 Q^2 / (1 - Q^2), evaluated in log-shrinkage
# coordinates: with l = -log(q) and u = <n, l> (so Q = e^-u),
#
#     w(n) = 4 / (e^{2u} - 1) = 4 / expm1(2u).
#
# The direct form computes 1 - Q^2 by cancellation, losing ~log10(1/(1-Q^2)) digits as
# Q -> 1 (short probes on quiet edges: 1e-11 relative error at 1 - Q = 1e-6); expm1 is
# exact to rounding there. For long probes both forms behave alike (w ≈ 4Q^2 underflows
# once 2u > ~745 either way).
function weights(X::AbstractMatrix{<:Real}, q::AbstractVector{<:Real}; eps::Real = 1e-12)
    u2 = 2 .* (X * log_shrinkage(q))
    bad = findall(u -> -expm1(-u) <= eps, u2)            # 1 - Q^2 <= eps
    isempty(bad) || throw(ArgumentError(
        "rows $(first(bad, 5)) have Q ~ 1 (zero-length or noiseless route); " *
        "drop them from X -- they carry no information and the weight diverges"))
    return 4 ./ expm1.(u2)
end
weights(n::AbstractVector{<:Real}, q::AbstractVector{<:Real}; eps::Real = 1e-12) =
    weights(reshape(n, 1, :), q; eps)[1]

# G[k, :] = D^-1 n_k, the parameter direction probed by route k.
directions(X::AbstractMatrix{<:Real}, q::AbstractVector{<:Real}) = X ./ q'

# Per-probe information matrix M(xi) = sum_k p_k w_k g_k g_k^T (numeric).
function info_matrix(p::AbstractVector{<:Real}, X::AbstractMatrix{<:Real}, q::AbstractVector{<:Real})
    G = directions(X, q)
    u = p .* weights(X, q)
    return Symmetric(G' * (u .* G))
end

# Total QFIM of an exact integer protocol matrix (X repeated `counts` times).
qfim(X::AbstractMatrix{<:Real}, counts::AbstractVector{<:Real}, q::AbstractVector{<:Real}) =
    info_matrix(Float64.(counts), X, q)

qcrb(X::AbstractMatrix{<:Real}, counts::AbstractVector{<:Real}, q::AbstractVector{<:Real}) =
    tr(inv(qfim(X, counts, q)))
