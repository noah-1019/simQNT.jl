# Simulation backends. Both run M shots of one compiled walk and return the number of
# 0 outcomes; they sample the same distribution, by different means.
#
#   RegisterBackend()   QuantumSavory registers, one shot at a time: the qubit is
#                       physically swapped node to node, channels applied as it goes.
#                       The reference implementation (and the default).
#   PauliFrameBackend() QuantumClifford Pauli-frame sampling: all M shots of the walk at
#                       once, as bit-packed Pauli frames. ~100-250x faster and ~70x less
#                       memory per shot. Exact for this model: with no latency and one
#                       qubit per node, a qubit's position never changes its state, so a
#                       walk is just the ordered list of channels it crosses (an H
#                       sandwich for shielded hops) followed by a Z measurement; the swaps
#                       are not executed.
abstract type SimBackend end
"""
    RegisterBackend()

Reference simulation backend: QuantumSavory registers with the QuantumClifford stabilizer
representation, one shot at a time, the qubit physically swapped from node to node. The default
backend of [`simulate`](@ref); use [`PauliFrameBackend`](@ref) for speed.
"""
struct RegisterBackend   <: SimBackend end
"""
    PauliFrameBackend()

Fast simulation backend: samples all shots of a walk at once with QuantumClifford's Pauli-frame
simulator. It samples the same distribution as [`RegisterBackend`](@ref): with no latency and one
qubit per node, a qubit's position never changes its state, so a walk reduces to the ordered list
of channels it crosses followed by a `Z` measurement. All experiments in `experiments/` use it.
"""
struct PauliFrameBackend <: SimBackend end

"""
    simulate(net, w::Walk, M; rng, backend = RegisterBackend()) -> Int
    simulate(net, n::AbstractVector{<:Integer}, M; rng, backend) -> Int
    simulate(net, X, counts; rng, backend) -> (shots, zeros)
    simulate(net, X, p, M; rng, backend) -> (shots, zeros)
    simulate(net, ex::Experiment; rng, backend) -> (shots, zeros)

Prepare `|0⟩` at the walk's first terminal, route it through the noisy channels, measure `Z` at the
last terminal, and repeat.

- With a [`Walk`](@ref) or a probe vector `n` (compiled with [`compile`](@ref)): run `M` shots and
  return the number of `0` outcomes.
- With a probe matrix `X` (one probe per row) and integer `counts`: run `counts[k]` shots of row
  `k` and return a named tuple of per-row shot and zero counts, ready for [`estimate`](@ref).
- With weights `p` and a total budget `M`: split the `M` shots across the rows in proportion to
  `p` (largest-remainder rounding), then as above.
- With an [`Experiment`](@ref): run its rounded protocol `ex.X`, `ex.counts`.

Every call takes `rng::AbstractRNG` for reproducibility, and `backend` = [`RegisterBackend`](@ref)
(default) or [`PauliFrameBackend`](@ref) (much faster, same distribution).
"""
function simulate(net::Network, w::Walk, M::Integer; rng::AbstractRNG = Random.default_rng(),
                  backend::SimBackend = RegisterBackend())
    M >= 0 || throw(ArgumentError("M must be non-negative"))
    M == 0 && return 0
    return _simulate(backend, net, w, M, rng)
end

function _simulate(::RegisterBackend, net::Network, w::Walk, M::Integer, rng::AbstractRNG)
    V = nnodes(net)
    regs = [Register([Qubit()], [CliffordRepr()]) for _ in 1:V]
    rnet = RegisterNet(net.graph, regs)
    slots = [rnet[v, 1] for v in 1:V]      # pre-built: rnet[v, 1] allocates, so hoist it out of the hot loop
    s0 = express(Z1, CliffordRepr())
    ops = (X = QC.sX(1), Y = QC.sY(1), Z = QC.sZ(1), H = QC.sHadamard(1))
    start = net.label2vertex[w.nodes[1]]
    stop = net.label2vertex[w.nodes[end]]
    startslot, stopslot = slots[start], slots[stop]
    θ, hops, noise = net.θ, w.hops, net.noise
    zeros_count = 0
    for _ in 1:M
        initialize!(startslot, copy(s0))
        @inbounds for h in hops
            if h.shielded
                _clifford!(slots[h.from], ops.H)
                apply_channel!(rng, noise, slots[h.from], θ[h.channel], ops)
                QuantumSavory.swap!(slots[h.from], slots[h.to])
                _clifford!(slots[h.to], ops.H)
            else
                apply_channel!(rng, noise, slots[h.from], θ[h.channel], ops)
                QuantumSavory.swap!(slots[h.from], slots[h.to])
            end
        end
        zeros_count += project_traceout!(stopslot, Z) == 1
    end
    return zeros_count
end

# ---------------------------------------------------------------------------------------
# Pauli-frame backend
#
# Written for circuits on any number of qubits and measurement bits, so that multi-qubit
# probes only need a new circuit builder: `_pf_sample` is generic, and only
# `_pf_circuit` and the single-bit count in `_simulate` are specific to today's
# one-qubit probes.
#
# A Pauli frame records how a noisy trajectory DIFFERS from a noiseless reference run, so
# outcome = reference bit ⊻ frame flip. The reference circuit (noise ops removed) is run
# once on a small tableau. For one-qubit probes the reference outcome is always 0 (|0>,
# Z or H·H, measure Z); for multi-qubit probes it can be random (e.g. one half of a Bell
# pair), and drawing it once while every frame starts with a random Z gauge (done by the
# PauliFrame constructor) is what makes the joint sample correct.
# ---------------------------------------------------------------------------------------

_pf_channel(::BitFlip, q::Int, θ::Real)      = QC.PauliError(q, θ, 0.0, 0.0)   # X with probability θ
_pf_channel(::Depolarizing, q::Int, θ::Real) = QC.PauliError(q, θ)             # X, Y, Z each with θ/3

# The walk on qubit `q`, measured into classical bit `bit`. Same operation sequence the
# register backend applies to the travelling qubit: per hop, [H] channel [H].
function _pf_circuit(net::Network, w::Walk; q::Int = 1, bit::Int = 1)
    ops = QC.AbstractOperation[]
    for h in w.hops
        h.shielded && push!(ops, QC.sHadamard(q))
        push!(ops, _pf_channel(net.noise, q, net.θ[h.channel]))
        h.shielded && push!(ops, QC.sHadamard(q))
    end
    push!(ops, QC.sMZ(q, bit))
    return ops
end

# QuantumClifford draws from the task-local default RNG and takes no rng argument. Seed it
# from the caller's rng, run f, and restore it, so results are reproducible from `rng`
# and the caller's global RNG stream is left untouched.
function _with_task_rng(f, seed::UInt64)
    saved = copy(Random.default_rng())
    Random.seed!(seed)
    try
        return f()
    finally
        copy!(Random.default_rng(), saved)
    end
end

# M × nbits BitMatrix of measurement outcomes of `circuit` on nqubits qubits, all
# starting in |0...0>.
function _pf_sample(circuit, nqubits::Int, nbits::Int, M::Integer, rng::AbstractRNG)
    _with_task_rng(rand(rng, UInt64)) do
        ref = QC.Register(one(QC.MixedDestabilizer, nqubits), falses(nbits))
        for op in circuit
            op isa QC.AbstractNoiseOp || QC.apply!(ref, op)
        end
        frames = QC.pftrajectories(QC.PauliFrame(M, nqubits, nbits), circuit)
        return QC.pfmeasurements(frames) .⊻ permutedims(QC.bitview(ref))
    end
end

function _simulate(::PauliFrameBackend, net::Network, w::Walk, M::Integer, rng::AbstractRNG)
    outcomes = _pf_sample(_pf_circuit(net, w), 1, 1, M, rng)
    return M - count(view(outcomes, :, 1))
end

simulate(net::Network, n::AbstractVector{<:Integer}, M::Integer; rng::AbstractRNG = Random.default_rng(),
         backend::SimBackend = RegisterBackend()) =
    simulate(net, compile(net, n), M; rng, backend)

# Exact per-row shot counts (no apportioning).
function simulate(net::Network, X::AbstractMatrix{<:Integer}, counts::AbstractVector{<:Integer};
                   rng::AbstractRNG = Random.default_rng(), backend::SimBackend = RegisterBackend())
    K, Ncols = size(X)
    Ncols == nchannels(net) ||
        throw(ArgumentError("size(X, 2) = $Ncols != number of channels $(nchannels(net))"))
    length(counts) == K ||
        throw(ArgumentError("length(counts) = $(length(counts)) != number of rows of X ($K)"))
    all(>=(0), counts) || throw(ArgumentError("counts must be non-negative"))

    walks = [compile(net, view(X, k, :)) for k in 1:K]
    zeros_vec = [simulate(net, walks[k], counts[k]; rng, backend) for k in 1:K]
    return (shots = collect(counts), zeros = zeros_vec)
end
