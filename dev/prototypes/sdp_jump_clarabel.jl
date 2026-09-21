using LinearAlgebra, JuMP, Clarabel

# ---- model functions (port of bit_flip.py) ----
shrink(θ) = 1 .- 2 .* θ
bloch_length(X, q) = exp.(X * log.(q))              # Q(n) per row
weights(X, q) = (Q2 = bloch_length(X, q) .^ 2; 4 .* Q2 ./ (1 .- Q2))
directions(X, q) = X ./ q'                          # G[k,:] = D^-1 n_k
info_matrix(p, X, q) = (G = directions(X, q); u = p .* weights(X, q); G' * (u .* G))
phiA(M) = tr(inv(M)); phiD(M) = -logdet(M); phiE(M) = 1 / eigmin(Symmetric(M))

# ---- multiplicative iteration (Titterington) ----
function multiplicative_design(X, q, crit; iters=1000, tol=1e-6, p0=nothing)
    G, w = directions(X, q), weights(X, q)
    K, N = size(X)
    p = p0 === nothing ? fill(1/K, K) : p0 ./ sum(p0)
    gap = Inf
    for it in 0:iters
        Mi = inv(G' * ((p .* w) .* G))
        if crit == :A
            core = Mi * Mi; psi = w .* vec(sum((G * core) .* G, dims=2)); bound = tr(Mi); step = sqrt.(psi ./ bound)
        else
            psi = w .* vec(sum((G * Mi) .* G, dims=2)); bound = float(N); step = psi ./ bound
        end
        gap = maximum(psi) / bound - 1
        (gap < tol || it == iters) && break
        p = p .* step; p ./= sum(p)
    end
    return p, gap
end

# ---- SDP (port of solve_design) ----
function solve_design(X, q, crit; scale=true, verbose=false)
    G, w = directions(X, q), weights(X, q)
    K, N = size(X)
    s = scale ? mean_trace = sum(w .* vec(sum(G .^ 2, dims=2))) / K : 1.0
    S = Matrix{Float64}(I, N, N)
    p0 = nothing
    if scale && crit in (:A, :D)
        p0, _ = multiplicative_design(X, q, crit; iters=300, tol=1e-6)
        M0 = G' * ((p0 .* w ./ s) .* G)
        S = Diagonal(1 ./ sqrt.(max.(diag(M0), 1e-300))) |> Matrix
    end
    Gs = G * S

    model = Model(Clarabel.Optimizer)
    set_silent(model)
    set_attribute(model, "chordal_decomposition_enable", false)
    @variable(model, p[1:K] >= 0)
    @constraint(model, sum(p) == 1)
    M = Gs' * Diagonal(w ./ s) * Diagonal(p) * Gs        # affine in p (N×N JuMP expr)
    M = (M + M') / 2                                      # symmetrize expression
    if crit == :A
        @variable(model, t[1:N])
        for j in 1:N
            Sj = S[:, j]
            blk = [M Sj; Sj' t[j]]
            @constraint(model, blk in PSDCone())
        end
        @objective(model, Min, sum(t))
    elseif crit == :D
        @variable(model, ld)
        @constraint(model, [ld; 1; [M[i, j] for j in 1:N for i in 1:j]] in MOI.LogDetConeTriangle(N))
        @objective(model, Max, ld)
    elseif crit == :E
        @variable(model, lam)
        @constraint(model, M - lam * Matrix(I, N, N) in PSDCone())
        @objective(model, Max, lam)
    end
    optimize!(model)
    st = termination_status(model)
    pv = max.(value.(p), 0); pv ./= sum(pv)
    phi = crit == :A ? phiA : crit == :D ? phiD : phiE
    # polish (A/D) with multiplicative iteration as in Python
    if p0 !== nothing
        start = phi(info_matrix(pv, X, q)) > phi(info_matrix(p0, X, q)) ? p0 : pv
        _, gap = multiplicative_design(X, q, crit; iters=0, p0=start)
        if gap > 1e-6
            pv, gap = multiplicative_design(X, q, crit; iters=5000, tol=1e-9, p0=start)
        end
    end
    return pv, phi(info_matrix(pv, X, q)), st
end

# ---- box routes (for the star3 fixture) ----
function box_routes(caps; total_max=nothing)
    N = length(caps)
    rows = Vector{Int}[]
    for idx in Iterators.product((0:c for c in caps)...)
        v = collect(idx)
        sum(v) > 0 || continue
        push!(rows, v)
    end
    return reduce(vcat, (r' for r in rows))
end

# fixture: star3_sweep point 1
θ = [0.05, 0.05, 0.13333333333333333]
q = shrink(θ)
X = box_routes([19, 19, 7])
println("K = ", size(X, 1))
for crit in (:A, :D, :E)
    t = @elapsed (p, val, st) = solve_design(X, q, crit)
    sup = findall(>(1e-4), p)
    println("crit=$crit  status=$st  value=$(round(val, sigdigits=10))  time=$(round(t, digits=2))s")
    for k in sup
        println("   ", X[k, :], "  p=", round(p[k], digits=6))
    end
end
println("Python fixture A: phi=0.2711177802869482  support [0,0,3]:0.546955 [8,0,0]:0.226523 [0,8,0]:0.226523")
