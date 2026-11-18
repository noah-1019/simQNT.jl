# Fig. 8 (18 Nov): the bound of the single-pass design over the optimal one, versus the mean theta, on a sweep of the noise scale.
# theta_i = theta_i^(std) / s with theta^(std) the standard draw `draw(family, N, r)`, about 20 values of s log-spaced from 1 to 300 (with
# 1, 10 and 100 included, so the Exp 5 values can be reproduced), all six families at the grid point nearest N = 16, draws 1-10, bit flip
# with Hadamard shielding. Bounds only (no simulation): the A value of the design and the bound `crb_a` of its protocol rounded to M = 20000
# runs, exactly as `_exp5_cell` computes them (Fig. 8 plots the ratio of the crb_a means).
#
#   julia --project=experiments experiments/run_exp5_sweep.jl        # -> results/exp5_gain_sweep.csv (exp5_gain.csv is kept)

include(joinpath(@__DIR__, "run_exp5.jl"))      # common.jl, _solve, naive_designs

const EXP5_SWEEP_PATH = joinpath(@__DIR__, "results", "exp5_gain_sweep.csv")
const SWEEP_SCALES = Tuple(sort(unique(vcat(round.(10 .^ range(0, log10(300), length = 18); sigdigits = 3), [1.0, 10.0, 100.0]))))

nearest16(family) = (g = N_GRID[family]; g[argmin(abs.(g .- 16))])

function run_exp5_sweep(; families = FAMILIES, scales = SWEEP_SCALES, R_θ::Integer = 10, M::Integer = 20_000, path = EXP5_SWEEP_PATH)
    LinearAlgebra.BLAS.set_num_threads(1)
    noise = BitFlip()
    withcsv(path; key = (:family, :N, :r, :scale, :design)) do push_row!, done
        for family in families, s in scales, r in 1:R_θ
            N = nearest16(family)
            done((String(family), N, r, s, "single_pass")) && continue
            edges, terminals, θ0 = draw(family, N, r; grid = N_GRID[family])
            θ = θ0 ./ s
            net = network(edges, terminals, θ, noise)
            net.routing isa HadamardShield || error("bit flip must use Hadamard shielding")
            design, _, _ = _solve(net, :A)
            for (label, d) in vcat([("optimal", design)], naive_designs(net, design))
                label in ("optimal", "single_pass") || continue
                pruned = prune(d)
                X, counts = protocol_matrix(pruned, M)
                push_row!((family = String(family), N = N, r = r, noise = "BitFlip", routing = "HadamardShield", scale = s, theta_mean = mean(θ),
                           design = label, status = label == "optimal" ? String(design.status) : "manual", value = a_value(d, noise),
                           crb_a = a_crb(net, X, counts), support_size = length(pruned.support)))
            end
        end
    end
    return CSV.read(path, DataFrame)
end

abspath(PROGRAM_FILE) == (@__FILE__) && run_exp5_sweep()
