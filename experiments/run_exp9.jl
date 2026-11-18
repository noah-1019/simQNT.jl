# Exp 9: the single-channel constants and the noise-strength sweep.
#
#   julia --project=experiments experiments/run_exp9.jl            # -> results/exp9_constants.csv, results/exp9_noise.csv
#   julia --project=experiments experiments/run_exp9.jl dense      # -> results/exp9_constants_dense.csv (Fig. 5, 18 Nov)
#
# Constants: for common theta and both noise models, 2e6 shots of the optimal single-channel probe (n* crossings of one
# channel between two terminals, Pauli-frame backend). Reported: the integer n*, the empirical P0 with a 95% Wilson
# interval, the exact prediction (1 + q^n)/2, and the distance of both from the universal 0.7254 (R0).
#
# Noise strength: the A values of the optimal designs on star N = 8, 64 and tree N = 16, 64 for theta ~ U(a, b),
# (a, b) in {(0.05, 0.3), (0.005, 0.03), (0.0005, 0.003)}. These are exactly the draws and designs of Exp 5 (its theta
# ranges are theta, theta/10, theta/100 of the same draws), so this part is computed from exp5_gain.csv, not re-solved.
# M_req(eps) = A / (N eps^2) at the absolute eps = 0.01, and at a fixed RELATIVE precision (mean per-channel MSE <=
# (eps_rel * mean theta)^2, eps_rel = 0.1). The paper's formula (eq:mreq) predicts the unconstrained budget
# N (mean q l)^2 / (c H(u*) eps^2); the ratio measured / predicted is reported per cell.

include(joinpath(@__DIR__, "common.jl"))

const U_STAR = 1.5936242600400400
const P0_STAR = (1 + exp(-U_STAR / 2)) / 2
const THETAS9 = (0.001, 0.003, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.45)
# 18 Nov 2026 (smoother Fig. 5): 36 log-spaced values from 0.001 to 0.45 for both noise models, rounded to 4 significant digits so the
# keys are clean, plus 0.5, 0.55, 0.6, 0.65, 0.7 for depolarizing only (its theta_max is 0.75; bit flip's is 0.5). Same shots and seeding.
const THETAS9_DENSE = Tuple(unique(round.(exp.(range(log(0.001), log(0.45), length = 36)); sigdigits = 4)))
const THETAS9_DENSE_DEPOL_EXTRA = (0.5, 0.55, 0.6, 0.65, 0.7)
const EXP9_CONSTANTS_DENSE = joinpath(@__DIR__, "results", "exp9_constants_dense.csv")
const EXP9_CONSTANTS = joinpath(@__DIR__, "results", "exp9_constants.csv")
const EXP9_NOISE = joinpath(@__DIR__, "results", "exp9_noise.csv")

H(u) = u^2 / expm1(u)

# 95% Wilson score interval of a binomial proportion
function wilson(k::Integer, n::Integer; z = 1.959964)
    p = k / n
    c = (p + z^2 / (2n)) / (1 + z^2 / n)
    h = z * sqrt(p * (1 - p) / n + z^2 / (4n^2)) / (1 + z^2 / n)
    return c - h, c + h
end

function run_exp9_constants(; shots::Integer = 2_000_000, thetas = THETAS9, noises = (BitFlip(), Depolarizing()),
                              path::AbstractString = EXP9_CONSTANTS, overwrite::Bool = false, verbose::Bool = true)
    withcsv(path; key = (:noise, :theta), overwrite) do push_row!, done
        for noise in noises, θ in thetas
            tag = String(_noise_tag(noise))
            done((tag, θ)) && continue
            q = shrink(noise, θ)
            ℓ = -log(q)
            n = simQNT.best_length(q)
            net = Network([(1, 2)], [1, 2], [θ]; noise)
            t = @elapsed res = simulate(net, reshape([n], 1, 1), [shots]; rng = Xoshiro(hash((tag, θ, :exp9)) % UInt32),
                                        backend = PauliFrameBackend())
            k = res.zeros[1]
            p̂ = k / shots
            pred = (1 + q^n) / 2
            lo, hi = wilson(k, shots)
            se = sqrt(pred * (1 - pred) / shots)
            push_row!((noise = tag, theta = θ, q = q, n_star = n, n_continuous = U_STAR / (2ℓ), Q = q^n, shots = shots,
                       p0_hat = p̂, p0_lo = lo, p0_hi = hi, p0_pred = pred, z = (p̂ - pred) / se, in_ci = lo <= pred <= hi,
                       dist_pred = pred - P0_STAR, dist_hat = p̂ - P0_STAR, seconds = t))
            verbose && println(tag, " theta=", θ, " n*=", n, " P0=", round(p̂, digits = 5), " pred=", round(pred, digits = 5), " (", round(t, digits = 1), " s)")
        end
    end
    return CSV.read(path, DataFrame)
end

function run_exp9_noise(; exp5_path = joinpath(@__DIR__, "results", "exp5_gain.csv"), path::AbstractString = EXP9_NOISE,
                          cells = ((:star, 8), (:star, 64), (:tree, 16), (:tree, 64)), ε = 0.01, ε_rel = 0.1)
    d = CSV.read(exp5_path, DataFrame)
    d = d[d.design .== "optimal", :]
    scales = Dict("0.05-0.3" => 1, "0.005-0.03" => 10, "0.0005-0.003" => 100)
    rows = NamedTuple[]
    for (family, N) in cells, noise in (BitFlip(), Depolarizing()), (tag, scale) in scales
        noise_tag = String(_noise_tag(noise))
        sub = d[(d.family .== String(family)) .& (d.N .== N) .& (d.noise .== noise_tag) .& (d.theta_range .== tag), :]
        good = sub[sub.status .∈ Ref(("closed_form", "optimal", "optimal_inaccurate")), :]
        isempty(sub) && continue
        c = fisher_scale(noise)
        meas_abs, meas_rel, pred, ratio = Float64[], Float64[], Float64[], Float64[]
        for row in eachrow(good)
            _, _, θ0 = draw(family, N, row.r)
            θ = θ0 ./ scale
            q = shrink.(Ref(noise), θ)
            M_abs = row.value / (N * ε^2)
            M_rel = row.value / (N * (ε_rel * mean(θ))^2)
            M_pred = N * mean(q .* (-log.(q)))^2 / (c * H(U_STAR) * ε^2)
            push!(meas_abs, M_abs); push!(meas_rel, M_rel); push!(pred, M_pred); push!(ratio, M_abs / M_pred)
        end
        nan = NaN
        push!(rows, (family = String(family), N = N, noise = noise_tag, theta_range = tag, n_draws = nrow(sub), n_solved = nrow(good),
                     status = join(sort(unique(sub.status)), "/"),
                     A_value = isempty(good) ? nan : mean(good.value), M_req_abs = isempty(good) ? nan : mean(meas_abs),
                     M_req_abs_per_N = isempty(good) ? nan : mean(meas_abs) / N,
                     M_req_rel = isempty(good) ? nan : mean(meas_rel), M_req_rel_per_N = isempty(good) ? nan : mean(meas_rel) / N,
                     M_pred_abs = isempty(good) ? nan : mean(pred), ratio_to_formula = isempty(good) ? nan : mean(ratio),
                     ratio_sd = length(ratio) > 1 ? std(ratio) : nan))
    end
    df = DataFrame(rows)
    CSV.write(path, df)
    return df
end

if abspath(PROGRAM_FILE) == (@__FILE__) && !isempty(ARGS) && ARGS[1] == "dense"
    run_exp9_constants(; thetas = THETAS9_DENSE, noises = (BitFlip(), Depolarizing()), path = EXP9_CONSTANTS_DENSE)
    run_exp9_constants(; thetas = THETAS9_DENSE_DEPOL_EXTRA, noises = (Depolarizing(),), path = EXP9_CONSTANTS_DENSE)
elseif abspath(PROGRAM_FILE) == (@__FILE__)
    run_exp9_constants()
    run_exp9_noise()
end
