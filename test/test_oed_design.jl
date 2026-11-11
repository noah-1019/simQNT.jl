using LinearAlgebra, JuMP

# --- multiplicative_design ---
let X = 2 * Matrix{Int}(LinearAlgebra.I, 3, 3), q = [0.9, 0.65, 0.4]
    s = simQNT.weights(X, q) .* vec(sum(directions(X, q) .^ 2, dims = 2))
    pA, gapA = multiplicative_design(X, q, :A)
    @test pA ≈ (s .^ -0.5) ./ sum(s .^ -0.5)
    @test gapA < 1e-9                              # exact in one step when K == N

    pD, gapD = multiplicative_design(X, q, :D)
    @test pD ≈ fill(1 / 3, 3)
    @test gapD < 1e-9
end

# --- solve_design on the star3_sweep point-1 box (marked slow: a few seconds) ---
@testset "sdp (slow)" begin
    θ = [0.05, 0.05, 0.13333333333333333]
    q = shrink.(Ref(BitFlip()), θ)
    X = simQNT.box_routes([19, 19, 7])

    dA = solve_design(X, q, :A)
    @test dA.value ≈ 0.27111778 rtol = 1e-6
    support_rows = Set(eachrow(X[dA.support, :]))
    @test support_rows == Set([[8, 0, 0], [0, 8, 0], [0, 0, 3]])

    dD = solve_design(X, q, :D)
    @test dD.p[dD.support] ≈ fill(1 / 3, length(dD.support)) atol = 1e-3

    dE = solve_design(X, q, :E)
    @test dE.status == :optimal

    # constraints callback is respected and actually binds.
    idx = findfirst(k -> X[k, :] == [8, 0, 0], 1:size(X, 1))
    dC = solve_design(X, q, :A; constraints = (model, p) -> @constraint(model, p[idx] <= 0.1))
    @test dC.p[idx] <= 0.1 + 1e-4
    @test dC.value > dA.value                       # a binding constraint can only hurt Phi_A
end

# --- column_generation on the four §5.2 instances (EulerTrail) ---
function _load_constrained_reference()
    lines = readlines(joinpath(@__DIR__, "fixtures", "constrained_reference.csv"))[2:end]
    return map(lines) do line
        f = split(line, ",")
        support_str = strip(join(f[7:end-2], ","), '"')
        support = [(n = parse.(Int, split(part_n, ",")), p = parse(Float64, part_p))
                   for part in split(support_str, " | ")
                   for (part_n, part_p) in (split(part, ":"),)]
        (instance = f[1], criterion = Symbol(f[2]), N = parse(Int, f[3]),
         theta = parse.(Float64, split(f[4], "|")), phi = parse(Float64, f[5]),
         support = support, eff_bound = parse(Float64, f[end-1]))
    end
end

const _INSTANCE_BUILDERS = Dict(
    "star3" => () -> star(3),
    "path4" => () -> path(4),
    "dumbbell2_2" => () -> dumbbell(2, 2),
    "full_tree2_2" => () -> full_tree(2, 2),
)

# The Python reference (constrained_reference.csv) priced D-designs with the A
# sensitivity and had no mixed-sign (+e_i - e_j) move and no pass-through starts, so
# its D optima -- and its star3 A optimum -- are not optimal over the feasible set: the
# fixture designs have KW efficiency 0.40-0.57 on the exhaustive box below (see
# experiments/validate_v04.jl). v0.4 must never be worse than the fixture, must match it
# where the fixture was optimal, and must be certified optimal over every feasible route
# in a box several times wider than each edge's n*.
const _BOX_CAP = Dict("star3" => 12, "path4" => 12, "dumbbell2_2" => 9, "full_tree2_2" => 8)

function _feasible_box(net, cap)
    B = simQNT.box_routes(fill(cap, nchannels(net)))
    return B[[feasible(net, view(B, k, :)) for k in 1:size(B, 1)], :]
end

@testset "column_generation vs constrained_reference (slow)" begin
    for row in _load_constrained_reference()
        edges, terminals = _INSTANCE_BUILDERS[row.instance]()
        net = Network(edges, terminals, row.theta; routing = EulerTrail())
        q = shrink.(Ref(BitFlip()), row.theta)
        seed = out_and_back_seed(net)
        d, rounds = column_generation(net, q, seed, row.criterion)
        @test d.value <= row.phi + 1e-6 * abs(row.phi)
        @test rounds <= 6
        box = _feasible_box(net, _BOX_CAP[row.instance])
        @test certify(d; X_scan = box).efficiency_bound >= 0.9999
        # where the fixture design is itself certified on the box, the optima must agree
        fix = Design([s.p for s in row.support], reduce(vcat, permutedims.([s.n for s in row.support])), q, row.criterion)
        if certify(fix; X_scan = box).efficiency_bound >= 0.9999
            @test d.value ≈ row.phi rtol = 1e-6
        end
        # the pre-v0.4 SDP inner solver reaches the same optimum on the same pricing
        dsdp, _ = column_generation(net, q, seed, row.criterion; solver = :sdp)
        @test dsdp.value ≈ d.value rtol = 1e-6
    end
end

# --- pricing fixes ---
let (edges, terminals) = star(3), θ = [0.05, 0.175, 0.3]
    net = Network(edges, terminals, θ; routing = EulerTrail())
    q = shrink.(Ref(BitFlip()), θ)
    # the pass-through [1,0,1] (leaf -> hub -> leaf) is the route the fixture missed
    @test [1, 0, 1] in [pass_through_routes(net)[k, :] for k in 1:3]
    @test size(pass_through_routes(net), 1) == 3
    X = [2 0 0; 0 2 0; 0 0 2]
    M = info_matrix(fill(1 / 3, 3), X, q)
    # mixed-sign move: from [0,0,2] the local search must be able to reach [1,0,1]
    for crit in (:A, :D)
        n, v = simQNT.price_local(net, q, M, [[0, 0, 2]]; criterion = crit)
        @test v >= sensitivity(fill(1 / 3, 3), X, q, crit; X_scan = [1 0 1])[1] - 1e-9
    end
    # criterion-aware sensitivity: pricing's psi equals certify's psi for both criteria
    for crit in (:A, :D)
        found = simQNT._price_local_all(net, q, M, [[0, 2, 0]]; criterion = crit, iters = 0)
        @test found[1][2] ≈ sensitivity(fill(1 / 3, 3), X, q, crit; X_scan = [0 2 0])[1] rtol = 1e-10
    end
end

# --- HadamardShield column generation recovers the closed-form optimum ---
let (edges, terminals) = star(3), θ = [0.05, 0.175, 0.3]
    q = shrink.(Ref(BitFlip()), θ)
    netshield = Network(edges, terminals, θ)
    neteuler = Network(edges, terminals, θ; routing = EulerTrail())
    seed = out_and_back_seed(neteuler)
    d, _ = column_generation(netshield, q, seed, :A)
    cf = closed_form_design(q)
    @test d.value ≈ cf.value rtol = 1e-4
end

# --- a seed that does not span R^N ---
let (edges, terminals) = star(3)
    net = Network(edges, terminals, 0.1; routing = EulerTrail())
    q = fill(0.9, 3)
    bad_seed = [2 0 0; 0 2 0]     # only spans 2 of 3 directions
    @test_throws ArgumentError column_generation(net, q, bad_seed, :A)
end

# --- Design from explicit weights ---
let X = 2 * Matrix{Int}(LinearAlgebra.I, 3, 3), q = [0.9, 0.65, 0.4]
    d0 = solve_design(X, q, :A)
    d1 = Design(d0.p, X, q, :A)
    @test d1.value ≈ d0.value atol = 1e-12
    @test d1.status == :manual
    @test sum(d1.p) ≈ 1.0

    unnorm = Design(2 .* d0.p, X, q, :A)                     # weights renormalized
    @test unnorm.p ≈ d0.p atol = 1e-12
    @test unnorm.value ≈ d0.value atol = 1e-12

    manual = Design(fill(1.0, 3), X, q, :D)                  # uniform, unnormalized input
    @test manual.p ≈ fill(1 / 3, 3)
    pruned = prune(manual)
    @test sum(pruned.p) ≈ 1.0
    Xp, counts = protocol_matrix(pruned, 300)
    @test sum(counts) == 300
    cert = certify(manual)
    @test cert.criterion == :D
end

# --- C2: column_generation reports whether it converged or ran out of rounds ---
# Depolarizing star(8) under Euler routing (the R2 instance): the optimum needs routes beyond the seed, so one
# round cannot be enough; the default cap of 80 is far more than it needs (R2/R14: at most 11 rounds anywhere).
let θ = collect(range(0.05, 0.3, length = 8)), (edges, terminals) = star(8)
    net = Network(edges, terminals, θ; noise = Depolarizing())
    @test net.routing isa EulerTrail
    q = shrink.(Ref(Depolarizing()), θ)
    seed = out_and_back_seed(net)
    d1, rounds1, converged1 = column_generation(net, q, seed, :A; max_rounds = 1)
    @test rounds1 == 1
    @test !converged1
    d, rounds, converged = column_generation(net, q, seed, :A)
    @test converged
    @test 1 < rounds <= 20
    @test d1.value >= d.value - 1e-9               # a capped design is never better than the converged one
    d2, _ = column_generation(net, q, seed, :A)    # `d, rounds = ...` still destructures
    @test d2.value == d.value
end
