"""
    Certificate

Result of the Kiefer–Wolfowitz (equivalence theorem) check made by [`certify`](@ref).

# Fields
- `criterion`: `:A` or `:D`.
- `bound`: the bound that no probe's sensitivity may exceed at the optimum: `tr M⁻¹` (A) or `N` (D).
- `max_sensitivity`: the largest `ψ(n, ξ)` over the scanned probes.
- `gap`, `relative_gap`: `max_sensitivity - bound`, and that divided by `|bound|`.
- `efficiency_bound`: a guaranteed lower bound on the design's efficiency, from convexity.
- `certified`: `gap ≤ tol · max(1, |bound|)`.
- `argmax_route`: the scanned probe with the largest sensitivity.
- `support_sensitivities`: `ψ` on the design's support.
"""
struct Certificate
    criterion::Symbol
    bound::Float64
    max_sensitivity::Float64
    gap::Float64
    relative_gap::Float64
    efficiency_bound::Float64
    certified::Bool
    argmax_route::Vector{Int}
    support_sensitivities::Vector{Float64}
end

# psi(n, xi) for every route in X_scan (default: the routes X itself).
#
# X_scan lets you score the current design against a LARGER candidate set
# than you optimized over. That is exactly the pricing step of column
# generation: if some unseen route has psi above the bound, adding it to the
# candidate set will improve the design.
"""
    sensitivity(p, X, q, criterion = :A; X_scan = nothing) -> Vector{Float64}

Sensitivity `ψ(n, ξ)` of the design `ξ = (X, p)` at every probe in `X_scan` (default `X`):
`w(n) gᵀ M⁻² g` for A and `w(n) gᵀ M⁻¹ g` for D, with `g = D⁻¹n`. A probe with `ψ` above
`tr M⁻¹` (A) or `N` (D) would improve the design.
"""
function sensitivity(p::AbstractVector{<:Real}, X::AbstractMatrix{<:Real}, q::AbstractVector{<:Real},
                      criterion::Symbol = :A; X_scan = nothing)
    Mi = inv(info_matrix(p, X, q))
    core = criterion == :A ? Mi * Mi : Mi
    S = X_scan === nothing ? X : X_scan
    G = directions(S, q)
    w = weights(S, q)
    return w .* vec(sum((G * core) .* G, dims = 2))
end

# Check the equivalence-theorem condition and convert the gap into a rigorous
# efficiency guarantee.
#
# The certificate is a NUMERICAL test: a solver returns the optimum to its
# own tolerance, so max(psi) sits a hair above the bound even for a design
# that is optimal. Judge by `efficiency_bound`, not by exact equality.
#
# Both bounds follow from convexity. For any competing design xi*,
#     Phi(xi*) >= Phi(xi) + d/d_alpha Phi  >=  2 Phi(xi) - max_n psi(n, xi)   [A]
#     Phi_D(xi*) >= Phi_D(xi) + N - max_n psi_D(n, xi)                        [D]
# which give, respectively, an A-efficiency of at least 2 - psi_max/Phi and a
# D-efficiency of at least exp((N - psi_max)/N).
"""
    certify(design; tol = 1e-4, X_scan = nothing) -> Certificate

Check the equivalence-theorem condition for an A- or D-design over its own candidate set, or over
the larger set `X_scan`, and turn the gap into a guaranteed efficiency bound. This is a numerical
test: judge by `efficiency_bound`, not by exact equality. It covers only the probes scanned.
"""
function certify(design::Design; tol::Real = 1e-4, X_scan = nothing)
    c = design.criterion
    c in (:A, :D) || throw(ArgumentError("certificate implemented for :A and :D"))
    psi = sensitivity(design.p, design.X, design.q, c; X_scan)
    scan = X_scan === nothing ? design.X : X_scan
    M = info_matrix(design)
    N = size(M, 1)
    psi_max = maximum(psi)
    if c == :A
        bound = tr(inv(M))
        eff = max(0.0, 2.0 - psi_max / bound)
    else
        bound = Float64(N)
        eff = exp((N - psi_max) / N)
    end
    gap = psi_max - bound
    k = argmax(psi)
    return Certificate(c, bound, psi_max, gap, gap / abs(bound), min(eff, 1.0),
                        gap <= tol * max(1.0, abs(bound)),
                        Int.(scan[k, :]),
                        sensitivity(design.p, design.X, design.q, c)[design.support])
end
