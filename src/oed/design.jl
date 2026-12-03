"""
    Design

An approximate (continuous) experiment design `ξ = (X, p)`: weights `p` on the simplex over the
candidate probes in the rows of `X`.

# Fields
- `p::Vector{Float64}`: weights, summing to 1.
- `X::Matrix{Int}`: candidate probes, one per row.
- `q::Vector{Float64}`: shrink factors the design was computed at.
- `criterion::Symbol`: `:A`, `:D` or `:E`.
- `value::Float64`: criterion value at the design, in `q` units: `tr M⁻¹` (A), `-logdet M` (D),
  `1/λmin(M)` (E).
- `status::Symbol`: how it was obtained, e.g. `:closed_form`, `:optimal`, `:optimal_inaccurate`,
  `:manual`.
- `support::Vector{Int}`: rows with non-negligible weight.

`Design(p, X, q, criterion = :A)` builds one from explicit weights (status `:manual`). Designs are
normally produced by [`optimal_design`](@ref), [`closed_form_design`](@ref),
[`solve_design`](@ref) or [`column_generation`](@ref).
"""
struct Design
    p::Vector{Float64}            # weights over the candidate set
    X::Matrix{Int}                 # candidate routes
    q::Vector{Float64}             # shrinking factors used
    criterion::Symbol
    value::Float64                 # Phi at the optimum
    status::Symbol
    support::Vector{Int}           # indices with p > 1e-6
end

info_matrix(d::Design) = info_matrix(d.p, d.X, d.q)

# Design from explicit weights on a candidate set; value/support computed, status :manual.
function Design(p::AbstractVector{<:Real}, X::AbstractMatrix{<:Integer}, q::AbstractVector{<:Real},
                 criterion::Symbol = :A)
    p = Vector{Float64}(p) ./ sum(p)
    value = criterion_value(criterion, info_matrix(p, X, q))
    return Design(p, Matrix{Int}(X), collect(Float64, q), criterion, value, :manual, findall(>(1e-6), p))
end

# Python's phi dict, in one place: :A tr(inv(M)), :D -logdet(M), :E 1/eigmin(M).
function criterion_value(criterion::Symbol, M::AbstractMatrix{<:Real})
    Ms = Symmetric(Matrix(M))
    if criterion == :A
        return tr(inv(Ms))
    elseif criterion == :D
        return -logdet(Ms)
    elseif criterion == :E
        return 1.0 / eigmin(Ms)
    else
        throw(ArgumentError("criterion must be :A, :D or :E"))
    end
end

# (probe, p, Q) rows for the support, heaviest first.
function table(d::Design; tol::Real = 1e-4)
    idx = findall(>(tol), d.p)
    idx = idx[sortperm(d.p[idx]; rev = true)]
    return [(probe = d.X[i, :], p = d.p[i], Q = bloch_length(d.X[i, :], d.q)) for i in idx]
end

# Port of ../SDP_solver/src/convex_solver.py.

# Titterington / Fellman multiplicative iteration for A- and D-optimality.
#
#     A:  p_k <- p_k sqrt(psi_k / Phi),   psi_k = w_k g_k^T M^-2 g_k, Phi = tr M^-1
#     D:  p_k <- p_k psi_k / N,           psi_k = w_k g_k^T M^-1 g_k
#
# Monotone and convergent, needs nothing but an N x N inverse per step, and is
# exact in one step when K == N. Not a replacement for the SDP -- it converges
# linearly and cannot take extra constraints -- but it gets within a small
# factor of the optimum almost instantly, which is all a preconditioner
# needs. Returns (p, relative equivalence-theorem gap).
"""
    multiplicative_design(X, q, criterion; iters = 1000, tol = 1e-6, p0 = nothing) -> (p, gap)

A- or D-optimal weights over the fixed candidate set `X` by the multiplicative
(Titterington/Fellman) iteration, started from `p0` (uniform by default). Stops when the relative
Kiefer–Wolfowitz gap `max ψ / bound - 1` falls below `tol` or after `iters` steps, and returns
the weights and the final gap.
"""
function multiplicative_design(X::AbstractMatrix{<:Integer}, q::AbstractVector{<:Real}, criterion::Symbol;
                                iters::Integer = 1000, tol::Real = 1e-6, p0 = nothing)
    G, w = directions(X, q), weights(X, q)
    K, N = size(X)
    p = p0 === nothing ? fill(1.0 / K, K) : Vector{Float64}(p0) ./ sum(p0)
    gap = Inf
    for it in 0:iters
        Mi = inv(G' * ((p .* w) .* G))
        if criterion == :A
            core = Mi * Mi
            psi = w .* vec(sum((G * core) .* G, dims = 2))
            bound = tr(Mi)
            step = sqrt.(psi ./ bound)
        else
            psi = w .* vec(sum((G * Mi) .* G, dims = 2))
            bound = Float64(N)
            step = psi ./ bound
        end
        gap = maximum(psi) / bound - 1.0
        (gap < tol || it == iters) && break
        p = p .* step
        p ./= sum(p)
    end
    return p, gap
end

# Solve the approximate optimal-design problem.
#
# criterion   : :A (min tr M^-1), :D (max logdet M), :E (max lambda_min M)
# scale       : precondition (global trace scaling + congruence by an
#               approximate M^-1/2; see below). Leave on.
# constraints : optional callable(model, pvar) that adds JuMP constraints.
#
# --- preconditioning -------------------------------------------------
# Two rescalings, neither of which moves the argmin over p.
#
# (1) Global: atom traces span several orders of magnitude (w decays
#     exponentially in route length while n n^T grows quadratically), so
#     divide every atom by their mean trace.
#
# (2) Congruence: on networks where a channel is reachable only through long
#     routes (the middle of a long path, the far side of a dumbbell) the
#     eigenvalues of M itself span many orders of magnitude, and the
#     Schur-complement LMIs below stall the interior-point method (Clarabel:
#     InsufficientProgress). Solver-side equilibration cannot fix this -- it
#     is capped at 1e4 and only sees the stacked problem. So change variables
#     theta -> S^-1 theta, which sends M -> S M S, and pick S =
#     diag(M0)^{-1/2} for a cheap near-optimal design p0, so that at the
#     optimum S M S has unit diagonal. For any invertible S,
#         [M^-1]_jj = (S e_j)^T (S M S)^-1 (S e_j)
#     so the A-LMIs are written with S e_j in place of e_j, and
#         logdet M = logdet(S M S) - 2 logdet S
#     is a constant shift, so D is unchanged. lambda_min is NOT
#     congruence-invariant, so E gets the global scaling only. Two things
#     that do not work: S from the UNIFORM design (the optimum is far from
#     uniform exactly when this matters, and Clarabel then reports "optimal"
#     for a design a few percent off), and the full S = M0^{-1/2} (better
#     conditioned on paper, but dense, which kills the chordal sparsity
#     Clarabel relies on: ~8x slower, less accurate).
#
# (3) Beyond a per-channel information spread of ~1e6 no scaling of this SDP
#     converges in double precision -- Clarabel hits its iteration limit and
#     hands back a design orders of magnitude off. The multiplicative
#     iteration only needs M^-1, so it keeps working long after the SDP has
#     given up; it is used as a polish / fallback below.
"""
    solve_design(X, q, criterion = :A; scale = true, verbose = false,
                 optimizer = Clarabel.Optimizer, constraints = nothing) -> Design

Optimal weights over the fixed candidate set `X` by semidefinite programming (JuMP + Clarabel):
minimize `tr M⁻¹` (`:A`), maximize `logdet M` (`:D`) or maximize `λmin(M)` (`:E`).

With `scale = true` the problem is preconditioned, and for A and D the result is polished (or, if
the SDP fails or is too ill-conditioned, replaced) by [`multiplicative_design`](@ref).
`constraints(model, p)` may add extra JuMP constraints on the weights.
"""
function solve_design(X::AbstractMatrix{<:Integer}, q::AbstractVector{<:Real}, criterion::Symbol = :A;
                       scale::Bool = true, verbose::Bool = false,
                       optimizer = Clarabel.Optimizer, constraints = nothing)
    criterion in (:A, :D, :E) || throw(ArgumentError("criterion must be :A, :D or :E"))
    G, w = directions(X, q), weights(X, q)
    K, N = size(X)

    s = scale ? mean(w .* vec(sum(G .^ 2, dims = 2))) : 1.0
    s = s > 0 ? s : 1.0

    p0 = nothing
    M0 = nothing
    S = Matrix{Float64}(LinearAlgebra.I, N, N)
    if scale && criterion in (:A, :D)
        p0, _ = multiplicative_design(X, q, criterion; iters = 300, tol = 1e-6)
        M0 = G' * ((p0 .* w ./ s) .* G)
        S = Matrix(Diagonal(1 ./ sqrt.(max.(diag(M0), 1e-300))))
    end
    Gs = G * S

    rescue = p0 !== nothing && constraints === nothing
    skip_sdp = rescue && cond(M0) > 1e6

    pv = nothing
    status = :sdp_skipped
    if !skip_sdp
        model = Model(optimizer)
        verbose || set_silent(model)
        optimizer === Clarabel.Optimizer && set_attribute(model, "chordal_decomposition_enable", false)
        @variable(model, p[1:K] >= 0)
        @constraint(model, sum(p) == 1)
        constraints !== nothing && constraints(model, p)
        M = Gs' * Diagonal(w ./ s) * Diagonal(p) * Gs   # affine in p (N×N JuMP expression)
        M = (M + M') / 2                                # symmetrize the expression
        if criterion == :A
            @variable(model, t[1:N])
            for j in 1:N
                Sj = S[:, j]
                @constraint(model, [M Sj; Sj' t[j]] in PSDCone())      # Schur complement LMI
            end
            @objective(model, Min, sum(t))
        elseif criterion == :D
            @variable(model, ld)
            @constraint(model, [ld; 1; [M[i, j] for j in 1:N for i in 1:j]] in MOI.LogDetConeTriangle(N))
            @objective(model, Max, ld)
        else
            @variable(model, lam)
            @constraint(model, M - lam * Matrix(LinearAlgebra.I, N, N) in PSDCone())
            @objective(model, Max, lam)
        end

        try
            optimize!(model)
            ts = termination_status(model)
            ps = primal_status(model)
            if ts == MOI.OPTIMAL
                status = :optimal
                pv = value.(p)
            elseif ts in (MOI.ALMOST_OPTIMAL, MOI.ITERATION_LIMIT, MOI.SLOW_PROGRESS, MOI.TIME_LIMIT) &&
                   ps != MOI.NO_SOLUTION
                status = :optimal_inaccurate
                pv = value.(p)
            else
                status = :solver_failed
            end
        catch e
            rescue || rethrow()
            status = :solver_failed
        end
    end

    if pv === nothing && !rescue
        error("solver returned no solution (status=$status)")
    end
    if pv !== nothing
        pv = max.(pv, 0.0)
        pv ./= sum(pv)
    end

    # Polish, or take over entirely if the SDP failed. The iteration is
    # monotone in the criterion, so starting from the better of the SDP
    # solution and the warm start can only improve things; it also tightens
    # the equivalence-theorem gap from the solver's ~1e-4 to machine
    # precision in a handful of steps. Skipped only when the SDP already
    # returned a certified optimum.
    if rescue
        start = (pv === nothing ||
                 criterion_value(criterion, info_matrix(pv, X, q)) > criterion_value(criterion, info_matrix(p0, X, q))) ?
                p0 : pv
        _, gap = multiplicative_design(X, q, criterion; iters = 0, p0 = start)
        if pv === nothing || status != :optimal || gap > 1e-6
            if status == :solver_failed
                @warn "$optimizer failed on the $criterion-design SDP (K=$K, N=$N); falling back to the multiplicative iteration"
            end
            pv, gap = multiplicative_design(X, q, criterion; iters = 5000, tol = 1e-9, p0 = start)
            status = gap < 1e-6 ? :optimal : :optimal_inaccurate
        end
    end

    # report the criterion on the UNSCALED matrix
    val = criterion_value(criterion, info_matrix(pv, X, q))
    return Design(pv, Matrix(X), collect(Float64, q), criterion, val, status, findall(>(1e-6), pv))
end

# Solve a constrained design problem without ever enumerating the route set.
#
# seed_routes must span R^N or the first information matrix is singular --
# this is the single most common way the loop fails.
#
# Each round: (1) solve the design on the current candidate set X, (2) price --
# hill-climb psi(n, xi) from many feasible starts (the heaviest `n_starts` rows
# of X, every seed route, every terminal-to-terminal shortest path, see
# `pass_through_routes`, and out-and-back routes to every channel from its 3
# nearest terminals, see `out_and_back_routes`) -- and (3) add up to `batch`
# new routes whose sensitivity exceeds the Kiefer-Wolfowitz bound (tr M^-1 for
# A, N for D) by a relative `tol`. By the equivalence theorem a route with
# psi <= bound cannot improve the design, so the loop stops when pricing finds
# none.
#
# solver = :multiplicative (default) solves step (1) with the Titterington /
# Fellman iteration, warm-started from the previous round's weights, to a
# relative equivalence-theorem gap of `inner_tol` on X: one N x N inverse per
# step, no model build. solver = :sdp is the pre-v0.4 behaviour (JuMP+Clarabel
# every round) and is kept to cross-check the first. :E always uses :sdp (the
# multiplicative iteration has no E update).
#
# Returns `(design, rounds, converged)`. `converged` is true when pricing found no route above the
# Kiefer-Wolfowitz bound, false when the loop stopped any other way: it ran out of `max_rounds`, or a round's
# solve failed and the previous design was returned. Callers that only want the first two values can keep
# writing `d, rounds = column_generation(...)`.
"""
    column_generation(net, q, seed, criterion = :A; max_rounds = 80, solver = :multiplicative,
                      batch = 10, tol = 1e-6, inner_tol = 1e-9, n_starts = 60, ...)
        -> (design, rounds, converged)

Optimal design on a network whose routing constrains the feasible probes, without enumerating
them. Starts from `seed` (rows must span `ℝᴺ`, e.g. [`out_and_back_seed`](@ref)) and repeats:

1. solve the design on the current candidate set (`solver = :multiplicative` or `:sdp`);
2. price: hill-climb the sensitivity `ψ(n, ξ)` over feasible probes from many starts;
3. add up to `batch` new probes whose `ψ` exceeds the Kiefer–Wolfowitz bound (`tr M⁻¹` for A, `N`
   for D) by a relative `tol`.

Stops when pricing finds no such probe (`converged = true`), or after `max_rounds`. The design is
optimal over the probes that pricing can reach, which is not a proof over all walks.
`d, rounds = column_generation(...)` also works.
"""
function column_generation(net::Network, q::AbstractVector{<:Real}, seed::AbstractMatrix{<:Integer},
                            criterion::Symbol = :A; max_rounds::Integer = 80, verbose::Bool = false,
                            optimizer = Clarabel.Optimizer, solver::Symbol = :multiplicative,
                            batch::Integer = 10, tol::Real = 1e-6, inner_tol::Real = 1e-9,
                            inner_iters::Integer = 200_000, n_starts::Integer = 60)
    solver in (:multiplicative, :sdp) || throw(ArgumentError("solver must be :multiplicative or :sdp"))
    criterion == :E && (solver = :sdp)
    N = length(q)
    R = Matrix{Int}(seed)

    score = weights(R, q) .* vec(sum(directions(R, q) .^ 2, dims = 2))
    order = sortperm(score; rev = true)

    basis = zeros(Float64, 0, N)
    chosen = Int[]
    for k in order
        cand = vcat(basis, directions(R[k:k, :], q))
        if rank(cand; atol = 1e-9) > size(basis, 1)
            basis = cand
            push!(chosen, k)
        end
        length(chosen) == N && break
    end
    length(chosen) < N && throw(ArgumentError(
        "seed routes span only $(length(chosen))/$N directions -- the design " *
        "would be unidentifiable; supply a richer seed set"))

    X = R[chosen, :]

    # Dynamic range check. Per-channel information from the seed spans
    # max/min; once that ratio approaches 1/eps the weakest channel is lost
    # to floating point no matter how the SDP is scaled -- the design is
    # mathematically fine but tr M^-1 is dominated by a number we cannot
    # represent. Typical cause: terminals far from a channel (long paths).
    info = weights(X, q) .* vec(sum(directions(X, q) .^ 2, dims = 2))
    spread = maximum(info) / minimum(info)
    if spread > 1e10
        @warn "per-channel information spans $(spread): the weakest channel " *
              "(route $(X[argmin(info), :])) is close to unidentifiable in double " *
              "precision; expect an inaccurate or failed solve"
    end

    inner(X, p0) = if solver == :sdp
        solve_design(X, q, criterion; verbose, optimizer)
    else
        p, gap = multiplicative_design(X, q, criterion; iters = inner_iters, tol = inner_tol, p0)
        val = criterion_value(criterion, info_matrix(p, X, q))
        Design(p, Matrix(X), collect(Float64, q), criterion, val,
               gap < 1e-6 ? :optimal : :optimal_inaccurate, findall(>(1e-6), p))
    end

    passes = vcat(pass_through_routes(net), out_and_back_routes(net))
    pass_starts = [passes[k, :] for k in 1:size(passes, 1)]
    seed_starts = [R[k, :] for k in 1:size(R, 1)]

    d = inner(X, nothing)
    rnd = 0
    converged = false
    for r in 1:max_rounds
        rnd = r
        M = info_matrix(d)
        bound = criterion == :A ? tr(inv(M)) : Float64(N)
        # starts: the current support (heaviest first), then the remaining rows of X
        sup = sortperm(d.p; rev = true)
        starts = vcat([X[k, :] for k in sup[1:min(n_starts, length(sup))]], seed_starts, pass_starts)
        found = criterion == :E ?
            [price_local(net, q, M, starts)] :
            _price_local_all(net, q, M, starts; criterion)
        existing = Set(X[k, :] for k in 1:size(X, 1))
        new = [(n, v) for (n, v) in found if n !== nothing && !(n in existing) && v > bound * (1 + tol)]
        criterion == :E && (new = [(n, v) for (n, v) in found if n !== nothing && !(n in existing)])
        if isempty(new)
            converged = true
            break
        end
        sort!(new; by = last, rev = true)
        add = [n for (n, _) in new[1:min(batch, length(new))]]
        K0 = size(X, 1)
        X = vcat(X, reduce(vcat, permutedims.(add)))
        # warm start: previous weights on the old rows, plus a 10% uniform mix so the
        # new rows (and any row the iteration had driven to ~0) can grow
        p0 = vcat(0.9 .* d.p, zeros(length(add))) .+ 0.1 / size(X, 1)
        try
            d = inner(X, p0)
        catch e
            @warn "pricing round $r: solver failed after adding $(length(add)) routes ($e); returning the previous design"
            X = X[1:K0, :]
            break
        end
    end
    return d, rnd, converged
end
