"""
    Experiment

A design made runnable, as returned by [`design_experiment`](@ref).

# Fields
- `θ0`: the noise strengths the design was optimized at.
- `criterion`, `M`: the criterion and the shot budget.
- `design`, `pruned`: the optimal [`Design`](@ref) and its [`prune`](@ref)d version.
- `certificate`: its [`Certificate`](@ref).
- `X`, `counts`: the exact integer protocol (see [`protocol_matrix`](@ref)).
- `crb_relaxed`, `crb_exact`, `efficiency`: the relaxed bound `design.value / M`, the exact
  [`qcrb`](@ref) of the protocol, and their ratio, in `q` units.

`crb_relaxed`, `crb_exact` and `efficiency` are evaluated at `θ0`, not at the network's true `θ`.
When the two differ, use [`crb`](@ref)`(net, ex)`, which uses `net.θ` and `θ` units.
"""
struct Experiment
    θ0::Vector{Float64}
    criterion::Symbol
    M::Int
    design::Design
    pruned::Design
    certificate::Certificate
    X::Matrix{Int}          # exact design: rows of pruned.X on the support
    counts::Vector{Int}
    crb_relaxed::Float64     # design.value / M (bit-flip-convention units; see `crb` for θ-units)
    crb_exact::Float64       # qcrb(X, counts, q)
    efficiency::Float64      # crb_relaxed / crb_exact
end

# θ is the NOMINAL parameter the design is optimized at; defaults to the true
# θ (oracle design). This keyword is the adaptive-tomography seam: a future
# loop passes θ = θ̂.
"""
    optimal_design(net; θ = net.θ, criterion = :A, kwargs...) -> Design

The optimal design for `net` at the noise strengths `θ` (by default the true ones, an oracle
design). Under [`HadamardShield`](@ref) this is [`closed_form_design`](@ref) and needs no solver;
under [`EulerTrail`](@ref) it is [`column_generation`](@ref) from [`out_and_back_seed`](@ref).
`kwargs` go to whichever of the two is used.
"""
function optimal_design(net::Network; θ::AbstractVector{<:Real} = net.θ, criterion::Symbol = :A, kwargs...)
    q = shrink.(Ref(net.noise), θ)
    if net.routing isa HadamardShield
        return closed_form_design(q; criterion, kwargs...)      # no solver
    else
        seed = out_and_back_seed(net)
        d, _ = column_generation(net, q, seed, criterion; kwargs...)
        return d
    end
end

# optimal_design -> prune -> certify(design) -> protocol_matrix(pruned, M) -> efficiency; mirrors
# the Python package's solve_qnt.
"""
    design_experiment(net, M; θ = net.θ, criterion = :A, kwargs...) -> Experiment

The full design pipeline: [`optimal_design`](@ref), [`prune`](@ref), [`certify`](@ref),
[`protocol_matrix`](@ref) at `M` shots, and the relaxed and exact bounds. Run the result with
[`simulate`](@ref)`(net, ex)` and fit it with [`estimate`](@ref)`(net, ex, result)`.

# Example
```julia
net = Network(dumbbell(2, 2)..., [0.05, 0.1, 0.15, 0.2, 0.25])
ex  = design_experiment(net, 10_000)
res = simulate(net, ex; backend = PauliFrameBackend())
θ̂   = estimate(net, ex, res)
```
"""
function design_experiment(net::Network, M::Integer; θ::AbstractVector{<:Real} = net.θ,
                            criterion::Symbol = :A, kwargs...)
    q = shrink.(Ref(net.noise), θ)
    design = optimal_design(net; θ, criterion, kwargs...)
    pruned = prune(design)

    certificate = if net.routing isa HadamardShield
        caps = suggest_caps(q)
        if prod(caps .+ 1) <= 100_000
            cf = certify_closed_form(q; caps)
            Certificate(criterion, 1.0, cf.max_ratio, cf.max_ratio - 1.0, cf.max_ratio - 1.0,
                        min(1.0, 2.0 - cf.max_ratio), cf.certified, cf.argmax_route,
                        ones(length(design.support)))
        else
            certify(design)
        end
    else
        certify(design)
    end

    X, counts = protocol_matrix(pruned, M)
    crb_relaxed = design.value / M
    crb_exact = qcrb(X, counts, q)
    eff = crb_relaxed / crb_exact

    return Experiment(collect(Float64, θ), criterion, Int(M), design, pruned, certificate,
                       X, counts, crb_relaxed, crb_exact, eff)
end

simulate(net::Network, ex::Experiment; rng::AbstractRNG = Random.default_rng(),
         backend::SimBackend = RegisterBackend()) = simulate(net, ex.X, ex.counts; rng, backend)

# tr(F_θ⁻¹) in θ units. qcrb works in q-units, which differ from θ-units by
# the noise family's fisher_scale (dq/dθ)²/4 — see noise.jl §0.
"""
    crb(net, X, counts; θ = net.θ) -> Float64
    crb(net, ex::Experiment; θ = net.θ) -> Float64

Cramér–Rao bound `tr(F_θ⁻¹)` of the integer protocol `(X, counts)` in `θ` units, evaluated at
`θ` (by default the network's true noise strengths): the smallest total mean-squared error, summed
over channels, that an unbiased estimator can reach.
"""
crb(net::Network, X::AbstractMatrix{<:Real}, counts::AbstractVector{<:Real}; θ::AbstractVector{<:Real} = net.θ) =
    qcrb(X, counts, shrink.(Ref(net.noise), θ)) / fisher_scale(net.noise)
crb(net::Network, ex::Experiment; θ::AbstractVector{<:Real} = net.θ) = crb(net, ex.X, ex.counts; θ)
