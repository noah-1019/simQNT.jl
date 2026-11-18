# Fig. 13 (18 Nov): Exp 7b again, with the two-start estimator (v0.5.1) and the fixed seeds (the rng keys hash the noise NAME; the
# original exp7b_two_stage.csv hashed the noise object and cannot be regenerated). Same cells, budgets and fractions as Exp 7b.
# Shielded bit-flip cells: 10 draws x 30 repetitions, both first stages. Euler (depolarizing) cells, N <= 17: `r_max` x `rep_max`
# (Exp 7b used 5 x 10; this run uses 10 x 30 if the time estimate allows).
#
#   julia --project=experiments experiments/run_exp7b_v051.jl family N noise first_stage [r_max rep_max [r_first]]
#        -> results/hpc/exp7b_v051/exp7b[_isolated]_<family>_<N>_<noise>[_r<first>-<max>].csv
#   julia --project=experiments experiments/run_exp7b_v051.jl --merge [euler_r_max euler_rep_max]
#        -> results/exp7b_two_stage_v051.csv (exp7b_two_stage.csv is kept)

include(joinpath(@__DIR__, "run_exp7.jl"))

const EXP7B_V051_DIR = joinpath(@__DIR__, "results", "hpc", "exp7b_v051")
const EXP7B_V051_PATH = joinpath(@__DIR__, "results", "exp7b_two_stage_v051.csv")

if abspath(PROGRAM_FILE) == (@__FILE__) && !isempty(ARGS)
    if ARGS[1] == "--merge"
        isfile(EXP7B_V051_PATH) && error("$EXP7B_V051_PATH exists; results are never overwritten")
        er = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 10
        ep = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 30
        merge_exp7b(; dir = EXP7B_V051_DIR, path = EXP7B_V051_PATH, euler_r_max = er, euler_rep_max = ep, euler_max_N = 17)
    else
        fam, N, noise_tag, fs = Symbol(ARGS[1]), parse(Int, ARGS[2]), ARGS[3], Symbol(ARGS[4])
        r_max = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 10
        rep_max = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 30
        r_first = length(ARGS) >= 7 ? parse(Int, ARGS[7]) : 1                 # split a slow cell over processes: draws r_first..r_max
        noise = noise_tag == "BitFlip" ? BitFlip() : noise_tag == "Depolarizing" ? Depolarizing() : error("noise must be BitFlip or Depolarizing")
        mkpath(EXP7B_V051_DIR)
        tag = fs == :isolated ? "exp7b_isolated" : "exp7b"
        part = r_first == 1 ? "" : "_r$(r_first)-$(r_max)"
        run_exp7b(; cells = ((fam, N),), noises = (noise,), R_θ = r_max, reps = rep_max, first_stage = fs, rs = r_first:r_max,
                    path = joinpath(EXP7B_V051_DIR, "$(tag)_$(fam)_$(N)_$(noise_tag)$(part).csv"))
    end
end
