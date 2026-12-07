# Copy of experiments/naive_designs.jl from simQNT-experiments (https://github.com/noah-1019/simQNT-experiments), kept here so
# the test suite does not depend on that repository. Keep the two copies in step.
# The naive designs of Exp 5, against which the A-optimal design is compared. Needs only simQNT, so the test
# suite can load it (test/test_naive_designs.jl).
#
#   seed_uniform         uniform on `out_and_back_seed(net)`: one out-and-back probe per channel
#   single_pass          shield: one crossing of each channel (BypassUnicast), uniform.
#                        Euler: `pass_through_routes(net)` plus out-and-back rows until the rows span R^N, uniform
#   fixed_n2             shield only: two crossings of each channel, uniform. Under Euler routing a channel that no
#                        terminal touches cannot be crossed exactly twice on its own, so the design is not defined
#   opt_support_uniform  the probes of the (pruned) optimal design with equal weights: separates the value of the
#                        routes from the value of the weights
#
# Every design is returned as a `Design` on its own candidate rows with `criterion = :A`.

using LinearAlgebra
using simQNT

function _spanning_rows(net, rows::Matrix{Int}, extra::Matrix{Int})
    N = nchannels(net)
    X = rows
    for k in 1:size(extra, 1)
        size(X, 1) > 0 && rank(Float64.(X)) == N && break
        cand = vcat(X, permutedims(extra[k, :]))
        (size(X, 1) == 0 || rank(Float64.(cand)) > rank(Float64.(X))) && (X = cand)
    end
    return unique(X; dims = 1)
end

"""
    naive_designs(net, optimal) -> Vector{Tuple{String,Design}}

The naive designs listed in this file's header, in the order `seed_uniform`, `single_pass`, `fixed_n2` (shield
only), `opt_support_uniform` (only if `optimal !== nothing`). Weights are uniform over distinct rows.
"""
function naive_designs(net::Network, optimal::Union{Nothing,Design})
    N = nchannels(net)
    q = shrink.(Ref(net.noise), net.θ)
    uniform(X) = Design(ones(size(X, 1)), X, q, :A)
    shield = net.routing isa HadamardShield
    out = Tuple{String,Design}[]

    push!(out, ("seed_uniform", uniform(out_and_back_seed(net))))

    sp = shield ? Matrix{Int}(LinearAlgebra.I, N, N) :
         _spanning_rows(net, pass_through_routes(net), out_and_back_seed(net))
    push!(out, ("single_pass", uniform(sp)))

    shield && push!(out, ("fixed_n2", uniform(2 .* Matrix{Int}(LinearAlgebra.I, N, N))))

    if optimal !== nothing
        pruned = prune(optimal)
        p = zeros(size(optimal.X, 1))
        p[pruned.support] .= 1.0
        push!(out, ("opt_support_uniform", Design(p, optimal.X, q, :A)))
    end
    return out
end
