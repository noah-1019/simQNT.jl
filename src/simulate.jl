function simulate(net::Network, w::Walk, M::Integer; rng::AbstractRNG = Random.default_rng())
    M >= 0 || throw(ArgumentError("M must be non-negative"))
    M == 0 && return 0

    V = nnodes(net)
    regs = [Register([Qubit()], [CliffordRepr()]) for _ in 1:V]
    rnet = RegisterNet(net.graph, regs)
    slots = [rnet[v, 1] for v in 1:V]      # pre-built: rnet[v, 1] allocates, so hoist it out of the hot loop
    s0 = express(Z1, CliffordRepr())
    ops = (X = QC.sX(1), Y = QC.sY(1), Z = QC.sZ(1))
    start = net.label2vertex[w.nodes[1]]
    stop = net.label2vertex[w.nodes[end]]
    startslot, stopslot = slots[start], slots[stop]
    θ, hops, noise = net.θ, w.hops, net.noise
    zeros_count = 0
    for _ in 1:M
        initialize!(startslot, copy(s0))
        @inbounds for h in hops
            apply_channel!(rng, noise, slots[h.from], θ[h.channel], ops)
            QuantumSavory.swap!(slots[h.from], slots[h.to])
        end
        zeros_count += project_traceout!(stopslot, Z) == 1
    end
    return zeros_count
end

simulate(net::Network, n::AbstractVector{<:Integer}, M::Integer; rng::AbstractRNG = Random.default_rng()) =
    simulate(net, compile(net, n), M; rng)
