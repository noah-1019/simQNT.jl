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
crb(net::Network, X::AbstractMatrix{<:Real}, counts::AbstractVector{<:Real}; θ::AbstractVector{<:Real} = net.θ) =
    qcrb(X, counts, shrink.(Ref(net.noise), θ)) / fisher_scale(net.noise)
crb(net::Network, ex::Experiment; θ::AbstractVector{<:Real} = net.θ) = crb(net, ex.X, ex.counts; θ)
