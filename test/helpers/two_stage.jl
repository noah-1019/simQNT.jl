# Copy of experiments/two_stage.jl from simQNT-experiments (https://github.com/noah-1019/simQNT-experiments), kept here so
# the test suite does not depend on that repository. Keep the two copies in step.
# Exp 7b (A4): a protocol that needs no prior knowledge of theta. Needs only simQNT, so the test suite can load it
# (test/test_two_stage.jl).
#
#   1. send T1 = round(f T) shots, spread uniformly over `out_and_back_seed(net)`;
#   2. theta-hat = estimate(...), clipped to [θfloor, theta_max - 1e-3] (the clipped channels are counted); θfloor = 1e-3 by
#      default, and 1e-3 / scale in the low-noise runs of Exp 7c (the standard run is the case scale = 1);
#   3. design the A-optimal protocol at the clipped theta-hat and send the remaining T - T1 shots with `protocol_matrix`;
#   4. estimate from the pooled data of both stages, the rows stacked (the likelihood keeps its form).
#
# Baselines on the same draws: `uninformed_run` (all T shots on the seed). The oracle (all T shots on the design at the
# true theta) and the nominal design (theta = 0.175 on every channel) are plain `protocol_matrix` calls in the runner.

using Random
using LinearAlgebra
using simQNT

# Euler routing: column generation, warm-started with `warm` rows as pricing starts (same optimum, 3-5x faster);
# shield: closed form.
function design_at(net::Network, θ::AbstractVector; warm = nothing)
    q = shrink.(Ref(net.noise), θ)
    net.routing isa HadamardShield && return closed_form_design(q)
    seed = out_and_back_seed(net)
    d, _, _ = column_generation(net, q, warm === nothing ? seed : vcat(seed, warm), :A)
    return d
end

# T shots spread uniformly over a first-stage design (Pukelsheim-Rieder apportionment: every row gets >= 1 shot).
#   kind = :out_and_back  the plan's seed: one out-and-back walk per channel, sensing on every edge it crosses
#   kind = :isolated      shield only: every channel probed alone, n_i = `n_iso` (2 by default; the transit hops are noise
#                         free), so far channels are as identifiable as near ones. `n_iso` must be even and >= 2: an isolated
#                         probe goes out and back over the channel. Exp 7c uses n_iso = 2 * scale at low noise, where n = 2 is
#                         almost always answered with 0 and the estimate is clipped to the floor. Not defined under Euler routing.
function seed_protocol(net::Network, T::Integer; kind::Symbol = :out_and_back, n_iso::Integer = 2)
    kind in (:out_and_back, :isolated) || throw(ArgumentError("kind must be :out_and_back or :isolated"))
    if kind == :isolated
        net.routing isa HadamardShield || throw(ArgumentError("the isolated first stage needs the Hadamard shield"))
        (n_iso >= 2 && iseven(n_iso)) || throw(ArgumentError("n_iso must be even and >= 2, got $n_iso"))
        X = n_iso .* Matrix{Int}(LinearAlgebra.I, nchannels(net), nchannels(net))
    else
        X = out_and_back_seed(net)
    end
    return X, simQNT.efficient_apportionment(ones(size(X, 1)), T)
end

"""
    uninformed_run(net, T; rng) -> (X, shots, zeros, θhat, T)

All `T` shots on the uniform out-and-back seed, then the MLE.
"""
function uninformed_run(net::Network, T::Integer; rng::AbstractRNG, first_stage::Symbol = :out_and_back, n_iso::Integer = 2)
    X, counts = seed_protocol(net, T; kind = first_stage, n_iso)
    res = simulate(net, X, counts; rng, backend = PauliFrameBackend())
    return (X = X, shots = res.shots, zeros = res.zeros, θhat = estimate(net, X, res.shots, res.zeros), T = T)
end

"""
    two_stage_run(net, T, f; rng1, rng2, warm = nothing, θdesign = nothing)

The protocol described in this file's header. `f = 1` has no second stage and equals `uninformed_run` with the same
`rng1`. `θdesign` forces the second-stage design point (used by the tests); `warm` is a matrix of routes handed to column
generation as extra pricing starts; `first_stage` is `:out_and_back` (the plan's) or `:isolated` (shield only), the latter with
`n_iso` crossings per channel; `θfloor` is the lower clipping bound of the first-stage estimate. Returns the pooled data and everything the runner records:
`X, shots, zeros, θhat` (pooled), `X2, counts2` (the second-stage protocol), `design` (pruned), `clip_events`, `θfirst`
(the first-stage estimate), `θdesign` (the clipped design point), `T, T1`.
"""
function two_stage_run(net::Network, T::Integer, f::Real; rng1::AbstractRNG, rng2::AbstractRNG,
                       warm = nothing, θdesign = nothing, first_stage::Symbol = :out_and_back, n_iso::Integer = 2, θfloor::Real = 1e-3)
    0 < f <= 1 || throw(ArgumentError("f must be in (0, 1]"))
    T1 = round(Int, f * T)
    X1, c1 = seed_protocol(net, T1; kind = first_stage, n_iso)
    res1 = simulate(net, X1, c1; rng = rng1, backend = PauliFrameBackend())
    N = nchannels(net)
    if T1 == T
        θfirst = estimate(net, X1, res1.shots, res1.zeros)
        return (X = X1, shots = res1.shots, zeros = res1.zeros, θhat = θfirst, X2 = zeros(Int, 0, N), counts2 = Int[],
                design = nothing, clip_events = 0, θfirst = θfirst, θdesign = θfirst, T = T, T1 = T1)
    end
    θfirst = estimate(net, X1, res1.shots, res1.zeros)
    tmax = simQNT.θmax(net.noise)
    raw = θdesign === nothing ? θfirst : Vector{Float64}(θdesign)
    θc = clamp.(raw, θfloor, tmax - 1e-3)
    clips = θdesign === nothing ? count(raw .!= θc) : 0
    design = prune(design_at(net, θc; warm))
    X2, c2 = protocol_matrix(design, T - T1)
    res2 = simulate(net, X2, c2; rng = rng2, backend = PauliFrameBackend())
    X = vcat(X1, X2); shots = vcat(res1.shots, res2.shots); zs = vcat(res1.zeros, res2.zeros)
    return (X = X, shots = shots, zeros = zs, θhat = estimate(net, X, shots, zs), X2 = X2, counts2 = c2, design = design,
            clip_events = clips, θfirst = θfirst, θdesign = θc, T = T, T1 = T1)
end

# Φ* at the TRUE theta of `net` (q units) and the efficiency of an empirical design at the true theta.
design_value_at_truth(net::Network) = optimal_design(net; criterion = :A).value
efficiency_at_truth(net::Network, X, w; reference) = design_efficiency(net, X, w; reference)
