# Scores of a design, ALWAYS at the TRUE theta of the network passed in (experiments/CLAUDE.md pitfall 1: a design built at a wrong
# theta carries its own, wrong, bound; never read the score off the design). `X` holds probes as rows and `w` their
# weights or shot counts (normalized here), so the same call scores a relaxed design, an empirical shot pool, or a
# protocol matrix.

"""
    design_value(X, w, q; criterion = :A) -> Float64

Φ of the weights `w` over the probes (rows of `X`) at shrink factors `q`, in `q` units: `tr M⁻¹` for `:A`, `-logdet M`
for `:D`, `1/λmin(M)` for `:E`. Divide by `fisher_scale(noise)` for θ units. `Inf` if `M` is singular.
"""
function design_value(X::AbstractMatrix{<:Integer}, w::AbstractVector{<:Real}, q::AbstractVector{<:Real};
                      criterion::Symbol = :A)
    size(X, 1) == length(w) || throw(ArgumentError("one weight per probe row"))
    p = Vector{Float64}(w) ./ sum(w)
    M = info_matrix(p, X, q)
    # A probe that crosses a channel so often that its Bloch length underflows carries exactly zero information, which
    # makes M singular: the design is infinitely bad at this theta (efficiency 0), not an error.
    try
        return criterion_value(criterion, M)
    catch e
        e isa Union{LinearAlgebra.SingularException,LinearAlgebra.PosDefException} || rethrow()
        return Inf
    end
end

# Φ* of the network at its true theta; `reference` (a cached Φ*, in q units) skips the solve.
_reference_value(net::Network, criterion::Symbol, reference) =
    reference === nothing ? optimal_design(net; criterion).value : Float64(reference)

"""
    design_efficiency(net, X, w; criterion = :A, reference = nothing) -> Float64

Efficiency of the design `(X, w)` at the true `net.θ`, in `(0, 1]`: `Φ*/Φ` for `:A`, and `(det M / det M*)^(1/N)`
for `:D`. `Φ*` is the value of `optimal_design(net; criterion)`; pass it as `reference` to avoid re-solving at
every checkpoint. Under Euler routing `Φ*` is optimal over the candidates pricing reaches, not over all walks.
"""
function design_efficiency(net::Network, X::AbstractMatrix{<:Integer}, w::AbstractVector{<:Real};
                           criterion::Symbol = :A, reference = nothing)
    q = shrink.(Ref(net.noise), net.θ)
    Φ = design_value(X, w, q; criterion)
    Φstar = _reference_value(net, criterion, reference)
    criterion == :A && return Φstar / Φ
    criterion == :D && return exp((Φstar - Φ) / nchannels(net))
    throw(ArgumentError("efficiency is defined for :A and :D"))
end

"""
    regret(net, X, w; criterion = :A, reference = nothing) -> Float64

Excess of the design's value over the optimum, in θ units: `(Φ - Φ*)/fisher_scale` for `:A` (the extra `tr F_θ⁻¹`
per probe), and the excess of `det(F_θ⁻¹)^(1/N)` per probe for `:D`.
"""
function regret(net::Network, X::AbstractMatrix{<:Integer}, w::AbstractVector{<:Real};
                criterion::Symbol = :A, reference = nothing)
    q = shrink.(Ref(net.noise), net.θ)
    Φ = design_value(X, w, q; criterion)
    Φstar = _reference_value(net, criterion, reference)
    c = fisher_scale(net.noise)
    criterion == :A && return (Φ - Φstar) / c
    criterion == :D && return (exp(Φ / nchannels(net)) - exp(Φstar / nchannels(net))) / c
    throw(ArgumentError("regret is defined for :A and :D"))
end
