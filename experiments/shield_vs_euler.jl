# The figure for the paper's "Unconstrained Static QNT" section: for dumbbell(n, n),
# n = 2:6, design the A-optimal protocol both with the Hadamard-shield routing and with
# plain Euler-trail routing, then run R independent M-shot simulated experiments under
# each and compare the MLE estimator's empirical MSE against each design's own
# Cramér-Rao bound.

using simQNT
using Random
using Statistics
using CairoMakie

function _mse(net, ex, θtrue; R, rng)
    N = length(θtrue)
    θhats = zeros(R, N)
    for r in 1:R
        res = simulate(net, ex; rng)
        θhats[r, :] = estimate(net, ex, res)
    end
    bias = vec(mean(θhats, dims = 1)) .- θtrue
    return sum(var(θhats, dims = 1)) + sum(bias .^ 2)
end

"""
    shield_vs_euler(; n_values, R, M, seed, save_path)

For each `n` in `n_values`, build `dumbbell(n, n)`, design an A-optimal `M`-shot
experiment under both `HadamardShield` and `EulerTrail` routing, and estimate the
empirical MSE of the MLE estimator over `R` repetitions of each. Plots MSE and CRB vs.
`n` for both routings (log-scaled) and saves the figure to `save_path`.

Returns `(rows, fig)`.
"""
function shield_vs_euler(; n_values = 2:6, R = 50, M = 10_000, seed = 1,
                          save_path = joinpath(@__DIR__, "results", "shield_vs_euler.png"))
    rows = NamedTuple[]
    for n in n_values
        edges, terminals = dumbbell(n, n)
        K = length(edges)
        θ = collect(range(0.05, 0.3, length = K))

        for (label, routing) in ((:shield, HadamardShield()), (:euler, EulerTrail()))
            net = Network(edges, terminals, θ; routing = routing)
            ex = design_experiment(net, M)
            crbval = crb(net, ex; θ)
            rng = Xoshiro(hash((seed, label, n)) % UInt32)
            mse = _mse(net, ex, θ; R, rng)
            push!(rows, (n = n, routing = label, mse = mse, crb = crbval))
            println("n=$n  routing=$label  mse=$mse  crb=$crbval")
        end
    end

    fig = Figure(size = (700, 400))
    ax = Axis(fig[1, 1]; xlabel = "n (dumbbell arm size)", ylabel = "tr(F⁻¹)  (θ units)",
              yscale = log10, title = "Shield vs. Euler: MSE vs. CRB (M = $M, R = $R)")
    styles = Dict(:shield => (:dodgerblue, :circle), :euler => (:orangered, :utriangle))
    for label in (:shield, :euler)
        sub = filter(r -> r.routing == label, rows)
        ns = [r.n for r in sub]
        color, marker = styles[label]
        scatterlines!(ax, ns, [r.mse for r in sub]; label = "$label MSE", color, marker, linestyle = :solid)
        scatterlines!(ax, ns, [r.crb for r in sub]; label = "$label CRB", color, marker, linestyle = :dash)
    end
    axislegend(ax; position = :rt)

    mkpath(dirname(save_path))
    save(save_path, fig)
    println("wrote ", save_path)
    return rows, fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    shield_vs_euler()
end
