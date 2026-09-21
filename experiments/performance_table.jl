# Port of ../SDP_solver/experiments/summary_table.py::performance_table (exact vs.
# relaxed QCRB, efficiency, certificate bound, support size), extended with:
#   - a `routing` column, so the HadamardShield / EulerTrail comparison is one call
#     (HadamardShield is only tried when the network's noise model supports it)
#   - a `:random` graph family (random_graph(n, max(2, n ÷ 4), random_p; rng)), which the
#     Python version refused

using simQNT
using Random
using DataFrames
using PrettyTables
using CSV

function _build_graph(graph_type::Symbol, n::Integer; rng::AbstractRNG, random_p::Real)
    if graph_type == :star
        star(n)
    elseif graph_type == :path
        path(n)
    elseif graph_type == :dumbbell
        dumbbell(n, n)
    elseif graph_type == :tree
        full_tree(n, 2)                              # binary tree with n generations
    elseif graph_type == :random
        random_graph(n, max(2, n ÷ 4), random_p; rng)
    else
        throw(ArgumentError("unknown graph_type $graph_type"))
    end
end

"""
    performance_table(n_values, M_values; graph_type, routings, criterion, θrange,
                       random_p, seed, save)

For each `n` in `n_values`, build a graph from `graph_type` (`:star`, `:path`,
`:dumbbell`, `:tree`, or `:random`), draw random `θ ~ Uniform(θrange...)`, and solve the
A/D/E-optimal design once per routing in `routings` (skipping `HadamardShield` when the
noise model doesn't support it). For each `M` in `M_values`, round the pruned design to an
exact `M`-shot protocol and report the exact QCRB, the relaxed (continuous) QCRB bound, the
rounding efficiency, the Kiefer-equivalence certificate bound, and the support size.

Returns a `DataFrame` and (if `save`) writes it to
`experiments/results/performance_table_<graph_type>.csv`.
"""
function performance_table(n_values, M_values;
                            graph_type::Symbol = :star,
                            routings = (EulerTrail(), HadamardShield()),
                            criterion::Symbol = :A,
                            θrange::Tuple{<:Real,<:Real} = (0.05, 0.45),
                            random_p::Real = 0.3,
                            seed::Integer = 0,
                            save::Bool = true)
    rng = Xoshiro(seed)
    rows = NamedTuple[]
    for n in n_values
        edges, terminals = _build_graph(graph_type, n; rng, random_p)
        K = length(edges)
        θ = θrange[1] .+ (θrange[2] - θrange[1]) .* rand(rng, K)

        for routing in routings
            noise = BitFlip()
            routing isa HadamardShield && !simQNT.supports_shield(noise) && continue
            net = Network(edges, terminals, θ; noise, routing)
            q = shrink.(Ref(noise), θ)

            design = optimal_design(net; θ, criterion)
            pruned = prune(design)
            cert = certify(design)
            n_paths = length(pruned.support)

            for M in M_values
                X, counts = protocol_matrix(pruned, M)
                actual = qcrb(X, counts, q)
                approx = design.value / M
                push!(rows, (
                    graph_type = graph_type,
                    routing = nameof(typeof(routing)),
                    n = K,
                    M = M,
                    actual_qcrb = actual,
                    approx_qcrb = approx,
                    approx_efficiency = approx / actual,
                    certificate_bound = cert.efficiency_bound,
                    paths_in_xi = n_paths,
                    seed = graph_type == :random ? seed : missing,
                ))
            end
        end
    end

    df = DataFrame(rows)
    pretty_table(df)

    if save
        mkpath(joinpath(@__DIR__, "results"))
        path = joinpath(@__DIR__, "results", "performance_table_$(graph_type).csv")
        CSV.write(path, df)
        println("wrote ", path)
    end
    return df
end

if abspath(PROGRAM_FILE) == @__FILE__
    performance_table((3, 6, 9), (100, 1_000, 10_000); graph_type = :star)
    performance_table((2, 3, 4), (100, 1_000, 10_000); graph_type = :tree)
    performance_table((6, 8, 10), (100, 1_000, 10_000); graph_type = :random, seed = 4)
end
