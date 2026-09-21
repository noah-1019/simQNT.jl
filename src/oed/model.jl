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

# Q(n) = prod_i q_i^{n_i} for every row of X, computed in log space.
bloch_length(X::AbstractMatrix{<:Real}, q::AbstractVector{<:Real}) = exp.(X * log.(q))
bloch_length(n::AbstractVector{<:Real}, q::AbstractVector{<:Real}) = bloch_length(reshape(n, 1, :), q)[1]

# Scalar information weights w(n) = 4 Q^2 / (1 - Q^2).
function weights(X::AbstractMatrix{<:Real}, q::AbstractVector{<:Real}; eps::Real = 1e-12)
    Q2 = bloch_length(X, q) .^ 2
    bad = findall(>=(1 - eps), Q2)
    isempty(bad) || throw(ArgumentError(
        "rows $(first(bad, 5)) have Q ~ 1 (zero-length or noiseless route); " *
        "drop them from X -- they carry no information and the weight diverges"))
    return 4 .* Q2 ./ (1 .- Q2)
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
