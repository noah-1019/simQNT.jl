# Port of ../SDP_solver/src/unconstrained.py.
#
# PROOF (A- and D-optimality; E is verified numerically but not proved here).
# Let l_i = log(1/q_i), u_i = 2 c_i l_i, and let c_i maximize the single-edge
# information m -> m^2 / (e^{2 m l_i} - 1) over admissible integers m. Put
# s_i = w(c_i e_i) c_i^2 / q_i^2 and p_i proportional to s_i^{-1/2}. Then
# M = diag(p_i s_i) is diagonal and, writing T = sum_j s_j^{-1/2},
#
#     Phi_A = T^2   and   psi_A(n)/Phi_A = psi_D(n)/N
#                       = sum_i (n_i/c_i)^2 (e^{u_i} - 1) / (e^{u(n)} - 1)
#
# with u(n) = 2 sum_i n_i l_i. The Kiefer condition is therefore exactly
#
#     sum_i (n_i/c_i)^2 (e^{u_i} - 1)  <=  e^{u(n)} - 1     for every route n,
#
# and it holds in two steps. (b) Per edge, (n_i/c_i)^2 (e^{u_i} - 1) <=
# e^{2 n_i l_i} - 1, which is literally the statement that c_i beats n_i on
# edge i -- true by construction. (c) g(x) = e^x - 1 is superadditive on
# x >= 0, since g(x+y) - g(x) - g(y) = g(x) g(y) >= 0, so summing the per-edge
# bounds gives sum_i (e^{2 n_i l_i} - 1) <= e^{u(n)} - 1. Chaining (b) and (c)
# proves the condition, with equality only when a single edge is used AND
# n_i = c_i -- i.e. exactly on the support. So the design is globally optimal
# over the whole box.
"""
    closed_form_design(q; caps = nothing, criterion = :A) -> Design

Optimal design when every probe vector is feasible (bit flip with [`HadamardShield`](@ref)
routing): probe each channel in isolation, crossing it `cᵢ` times, where `cᵢ` is the better of
the floor and ceiling of [`n_star`](@ref)`(qᵢ)` (optionally limited by `caps[i]`). Weights are
`pᵢ ∝ sᵢ^(-1/2)` for A-optimality and uniform for D, where `sᵢ` is the information of probe `i`.
Globally A- and D-optimal over all probes; the `:E` weights `pᵢ ∝ 1/sᵢ` are checked only
numerically. No solver is needed.
"""
function closed_form_design(q::AbstractVector{<:Real}; caps = nothing, criterion::Symbol = :A)
    N = length(q)
    cs = [best_length(q[i]; cap = caps === nothing ? nothing : caps[i]) for i in 1:N]
    X = zeros(Int, N, N)
    for i in 1:N
        X[i, i] = cs[i]
    end
    s = weights(X, q) .* vec(sum(directions(X, q) .^ 2, dims = 2))   # per-edge information

    if criterion == :A
        p = s .^ (-0.5)
        value = sum(s .^ (-0.5))^2
    elseif criterion == :D
        p = fill(1.0 / N, N)
        value = -sum(log.(s ./ N))
    elseif criterion == :E
        p = 1 ./ s
        value = 1.0 / minimum((p ./ sum(p)) .* s)
    else
        throw(ArgumentError("criterion must be :A, :D or :E"))
    end
    p = p ./ sum(p)
    return Design(p, X, collect(Float64, q), criterion, value, :closed_form, collect(1:N))
end

# The candidate set that is provably sufficient for the unconstrained problem:
# one single-edge route per parameter at its best traversal count. By the
# theorem above no route in the full box can beat these, so this is X
# generated in O(N) instead of prod_i (cap_i + 1).
closed_form_routes(q::AbstractVector{<:Real}; caps = nothing) = closed_form_design(q; caps).X

# Check the closed-form design directly, without building an SDP. Evaluates
#   S(n) = sum_i (n_i/c_i)^2 (e^{u_i}-1) / (e^{u(n)}-1)
# over X (the full box by default) and returns the maximum. S <= 1 everywhere
# certifies global A- and D-optimality; S = 1 on the support is required.
function certify_closed_form(q::AbstractVector{<:Real}; caps = nothing, X = nothing)
    N = length(q)
    lt = log.(1 ./ q)
    c = Float64[best_length(q[i]; cap = caps === nothing ? nothing : caps[i]) for i in 1:N]
    if X === nothing
        caps === nothing && throw(ArgumentError("pass caps (or an explicit X) to define the route set"))
        X = box_routes(collect(Int, caps))
    end
    Xf = Float64.(X)
    num = (Xf ./ c') .^ 2 * expm1.(2 .* c .* lt)
    den = expm1.(2 .* (Xf * lt))
    S = num ./ den
    k = argmax(S)
    return (max_ratio = S[k], argmax_route = Int.(X[k, :]), lengths = Int.(c),
            certified = maximum(S) <= 1.0 + 1e-9)
end
