# Exp 11 (analytic half, Phase 9a): unicast versus multicast on bit-flip stars, as bounds computed from the published
# outcome distributions (experiments/multicast_star.jl). No simulation. Writes results/exp11_multicast.csv.
#
#   julia --project=experiments experiments/run_exp11.jl
#
# Stars with N in {3, 4, 8, 16, 32, 64} channels (the enumeration protocols BF, BF_ZX, RI_M only up to N = 16; IE, IE_ZX and
# the RI allocations have closed forms for every N), theta ~ U(a, b) with (a, b) the three ranges of Exp 5 (draws of v0.4,
# theta, theta/10, theta/100), r = 1..10. Per protocol and draw: tr F^-1 and det(F^-1)^(1/N) per distributed state, qubits and
# channel uses per state, and the same under the three budgets: one unit of budget is a state, a qubit prepared, or a channel
# use, so the bound after B units is  tr F^-1 * (cost per state) / B. Unicast is the closed-form A-optimal shield design
# (with n* crossings, and with n = 1 and n = 2 crossings on every channel) at one qubit per shot; its channel uses per shot
# are the walk lengths of `compile`, shielded hops included.

include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "multicast_star.jl"))

const EXP11_PATH = joinpath(@__DIR__, "results", "exp11_multicast.csv")
const EXP11_NS = (3, 4, 8, 16, 32, 64)
const EXP11_ENUM_MAX_N = 16
const EXP11_PROTOCOLS = (:IE, :BF, :IE_ZX, :BF_ZX, :RI_uniform, :RI_Aopt, :RI_M)
const EXP11_SCALES = ((1, "0.05-0.3"), (10, "0.005-0.03"), (100, "0.0005-0.003"))
_is_enum(p::Symbol) = p in (:BF, :BF_ZX, :RI_M)

function run_exp11(; Ns = EXP11_NS, R_θ::Integer = 10, path::AbstractString = EXP11_PATH, verbose::Bool = true)
    rows = NamedTuple[]
    for N in Ns, (scale, tag) in EXP11_SCALES, r in 1:R_θ
        _, _, θ0 = draw(:star, N, r)
        θ = θ0 ./ scale
        base = (N = N, r = r, theta_range = tag, theta_mean = mean(θ))
        function add(protocol, A, D, qubits, uses, glob, anc)
            push!(rows, merge(base, (protocol = String(protocol), A_state = A, D_state = D, qubits = qubits, uses = uses,
                                     A_qubit = A * qubits, A_use = A * uses, global_measurement = glob, center_ancillas = anc)))
        end
        for (label, cr) in (("unicast", nothing), ("unicast_n1", 1), ("unicast_n2", 2))
            u = unicast_row(θ, cr)
            add(label, u.A, u.D, 1, u.uses, false, false)
        end
        for protocol in EXP11_PROTOCOLS
            _is_enum(protocol) && N > EXP11_ENUM_MAX_N && continue
            F = protocol_fisher(protocol, θ)
            res = protocol_resources(protocol, N)
            λ = eigvals(Symmetric(F))
            D = minimum(λ) <= 1e-12 * maximum(λ) ? Inf : exp(-sum(log.(λ)) / N)
            add(protocol, tr_inv(F), D, res.qubits, res.uses, res.global_measurement, res.center_ancillas)
        end
        verbose && r == R_θ && println("N=", N, " ", tag, " done")
    end
    df = DataFrame(rows)
    mkpath(dirname(path))
    CSV.write(path, df)
    return df
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    run_exp11()
end
