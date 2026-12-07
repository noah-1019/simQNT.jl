# Copy of experiments/multicast_star.jl from simQNT-experiments (https://github.com/noah-1019/simQNT-experiments), kept here so
# the test suite does not depend on that repository. Keep the two copies in step.
# Multicast protocols on a bit-flip star, from their outcome distributions (De Andrade et al., "On the Characterization of
# Quantum Flip Stars with Quantum Network Tomography", QCE 2023, arXiv:2307.05854; Wang et al., arXiv:2504.21549 for the root
# allocation). A benchmark, not package API; needs only LinearAlgebra, so the test suite can load it.
#
# Conventions. Their theta_j is the NON-FLIP probability: theta_paper = 1 - theta_ours, and every function here takes
# theta_ours (the flip probability). The star has N channels, channel 1 is the root's (their theta_0). An outcome string
# s = (s_0, ..., s_{N-1}) is indexed k = binary value of s read left to right (s_0 the most significant bit), as in their tables.
#
#   alpha(s, t)  = prod_j (t_j if s_j = 0 else 1 - t_j)                     (eq. 14)
#   IE  (GHZ measurement, global)   p(s) = alpha(s, t)                                  eq. 16, N outcome bits
#   BF  (GHZ measurement, global)   p(s) = alpha(s_0, t_0) p_M(s_1:)                    eq. 19
#   M   (multicast, local Z)        p(s) = t_0 alpha(s, t_1:) + (1 - t_0) alpha(sbar, t_1:)       eq. 15, N-1 bits
#   RI  (root-independent, local Z) p(s) = alpha(s, t_nonroot)                          eq. 17, N-1 bits
#   Z basis on the IE / BF states   p(s) = p_RI(s_1:) / 2 and p_M(s_1:) / 2             eqs. 20, 21, Table IV
#   X basis on the IE / BF states   p(s) = alpha(parity(s), t_0) / 2^(N-1)              eq. 22 (their 1/4 is the N = 3 case)
#
# Fisher information per distributed state is F_ij = sum_s d_i p d_j p / p, computed by enumeration with the complex-step
# derivative (exact to machine precision for these polynomial tables). Protocols that split their copies among several
# measurements or roots average the Fisher informations (their eq. 32): two-step IE_ZX, BF_ZX, RI_M, and n-step RI.

using LinearAlgebra

_bit(k::Integer, n::Integer, j::Integer) = (k >> (n - j)) & 1          # j = 1..n, j = 1 the most significant (their s_0)

# alpha over the bits of k (n bits) with paper parameters t (length n)
function _alpha(k::Integer, n::Integer, t)
    p = one(eltype(t))
    for j in 1:n
        p *= _bit(k, n, j) == 0 ? t[j] : 1 - t[j]
    end
    return p
end

table_ie(θ) = (t = 1 .- θ; n = length(t); [_alpha(k, n, t) for k in 0:(2^n - 1)])

function table_ri(θ, root::Integer)
    t = (1 .- θ)[setdiff(1:length(θ), root)]
    n = length(t)
    return [_alpha(k, n, t) for k in 0:(2^n - 1)]
end

function table_m(θ)
    t = 1 .- θ
    n = length(t) - 1
    full = 2^n - 1
    tl = t[2:end]
    return [t[1] * _alpha(k, n, tl) + (1 - t[1]) * _alpha(full - k, n, tl) for k in 0:full]     # sbar = bitwise complement
end

function table_bf(θ)
    t = 1 .- θ
    N = length(t)
    pm = table_m(θ)
    half = 2^(N - 1)
    return vcat(t[1] .* pm, (1 - t[1]) .* pm)                                                    # s_0 = 0 rows, then s_0 = 1 rows
end

table_z_ie(θ) = (p = table_ri(θ, 1); vcat(p ./ 2, p ./ 2))
table_z_bf(θ) = (p = table_m(θ); vcat(p ./ 2, p ./ 2))

function table_x(θ)
    t = 1 .- θ
    N = length(t)
    return [(iseven(count_ones(k)) ? t[1] : 1 - t[1]) / 2^(N - 1) for k in 0:(2^N - 1)]
end

"""
    fisher_from_table(table, θ) -> Matrix

Fisher information `F_ij = Σ_s ∂_i p ∂_j p / p` of the outcome distribution `table(θ)` (a function returning the probability
vector) at `θ`, N × N (a channel that does not enter the table gets a zero row and column), by enumeration, with the
complex-step derivative (`table` must be written with + - × only, which every table here is).
"""
function fisher_from_table(table, θ::AbstractVector{<:Real})
    N = length(θ)
    p = table(Float64.(θ))
    h = 1e-30
    D = zeros(length(p), N)
    for j in 1:N
        z = complex.(Float64.(θ))
        z[j] += im * h
        D[:, j] = imag.(table(z)) ./ h
    end
    keep = p .> 0
    return D[keep, :]' * (D[keep, :] ./ p[keep])
end

# Wang et al., Algorithm 4: the A-optimal root allocation of RI multicast. v_i = sqrt(theta_i (1 - theta_i)); channels are
# dropped (largest v first) until sum_active v - (|active| - 1) max_active v >= 0; then phi_i = (S - (|active| - 1) v_i) / S.
function ri_allocation(θ::AbstractVector{<:Real})
    v = sqrt.(θ .* (1 .- θ))
    active = collect(sortperm(v; rev = true))
    while sum(v[active]) - (length(active) - 1) * maximum(v[active]) < 0
        deleteat!(active, argmax(v[active]))
    end
    φ = zeros(length(θ))
    S = sum(v[active])
    for i in active
        φ[i] = (S - (length(active) - 1) * v[i]) / S
    end
    return φ
end

"""
    protocol_fisher(protocol::Symbol, θ) -> Matrix

Per-distributed-state Fisher information of a multicast protocol on the star with flip probabilities `θ`:
`:IE` and `:BF` (one-step, global GHZ measurement), `:IE_ZX` and `:BF_ZX` (two-step, local Z and X, half the copies each),
`:RI_uniform` and `:RI_Aopt` (n-step, local Z, root allocated uniformly or by `ri_allocation`), `:RI_M` (two-step: RI and M
both rooted at channel 1). Enumeration protocols (`:BF`, `:BF_ZX`, `:RI_M`) need 2^N outcomes: N up to about 16.
"""
function protocol_fisher(protocol::Symbol, θ::AbstractVector{<:Real})
    N = length(θ)
    d = 1 ./ (θ .* (1 .- θ))
    protocol == :IE && return Matrix(Diagonal(d))
    protocol == :BF && return fisher_from_table(table_bf, θ)
    protocol == :IE_ZX && return Matrix(Diagonal(d)) ./ 2                      # (F^Z + F^X) / 2 with F^Z + F^X = diag(d)
    protocol == :BF_ZX && return (fisher_from_table(table_z_bf, θ) + fisher_from_table(table_x, θ)) ./ 2
    protocol == :RI_uniform && return Matrix(Diagonal(d .* (1 - 1 / N)))
    protocol == :RI_Aopt && return Matrix(Diagonal(d .* (1 .- ri_allocation(θ))))
    protocol == :RI_M && return (fisher_from_table(t -> table_ri(t, 1), θ) + fisher_from_table(table_m, θ)) ./ 2
    throw(ArgumentError("unknown protocol $protocol"))
end

# tr F^-1, Inf when F is singular (a protocol that cannot identify every channel)
function tr_inv(F::AbstractMatrix{<:Real})
    λ = eigvals(Symmetric(Matrix(F)))
    minimum(λ) <= 1e-12 * maximum(λ) && return Inf
    return sum(1 ./ λ)
end

"""
    protocol_resources(protocol, N) -> (qubits, uses, global_measurement, center_ancillas)

Qubits prepared and channel uses per distributed state (De Andrade et al., Fig. 2): IE N qubits (Bell pair + N-2 ancillas),
N uses; BF N qubits, N+1 uses (the root's channel is crossed twice); RI and M N-1 qubits (root + N-2 ancillas), N uses; the
local two-step protocols reuse their state's circuit. `uses` of unicast depends on the design (the runner computes it).
"""
function protocol_resources(protocol::Symbol, N::Integer)
    protocol == :IE && return (qubits = N, uses = N, global_measurement = true, center_ancillas = true)
    protocol == :BF && return (qubits = N, uses = N + 1, global_measurement = true, center_ancillas = true)
    protocol == :IE_ZX && return (qubits = N, uses = N, global_measurement = false, center_ancillas = true)
    protocol == :BF_ZX && return (qubits = N, uses = N + 1, global_measurement = false, center_ancillas = true)
    protocol in (:RI_uniform, :RI_Aopt, :RI_M) && return (qubits = N - 1, uses = N, global_measurement = false, center_ancillas = true)
    protocol == :unicast && return (qubits = 1, uses = missing, global_measurement = false, center_ancillas = false)
    throw(ArgumentError("unknown protocol $protocol"))
end

# unicast with `crossings` (nothing = the integer optimum n*) on every channel: tr F^-1 and det(F^-1)^(1/N) per shot (A- and
# D-optimal weights respectively), and the channel uses per shot of the A-optimal design.
function unicast_row(θ, crossings = nothing)
    N = length(θ)
    q = shrink.(Ref(BitFlip()), θ)
    n = crossings === nothing ? [simQNT.best_length(x) for x in q] : fill(crossings, N)
    X = Matrix{Int}(LinearAlgebra.diagm(n))
    s = weights(X, q) .* vec(sum(directions(X, q) .^ 2, dims = 2))
    pA = s .^ -0.5 ./ sum(s .^ -0.5)
    pD = fill(1 / N, N)
    A = simQNT.criterion_value(:A, info_matrix(pA, X, q))
    D = exp(simQNT.criterion_value(:D, info_matrix(pD, X, q)) / N)
    edges, terminals = star(N)
    net = Network(edges, terminals, θ)
    hops = [length(compile(net, X[i, :])) for i in 1:N]
    return (A = A, D = D, uses = sum(pA .* hops), crossings = sum(pA .* n))
end

