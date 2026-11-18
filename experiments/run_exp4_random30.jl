# Fig. 10 (18 Nov): runs required versus N with 30 draws on the random families instead of 10. Adds draws r = 11-30 on random sparse and
# random dense, both noise models, A-optimal designs, through the scaling runner WITH the MSE simulation (M_emp needs it), v0.5.1.
#
#   julia --project=experiments experiments/run_exp4_random30.jl FAMILY NOISE   # -> results/hpc/exp4r30_<family>_<noise>.csv
#   julia --project=experiments experiments/run_exp4_random30.jl --merge        # -> results/scaling_random_draws30.csv (r = 11-30 only)
#
# The figure combines these rows with the A rows of results/v0.5.1_audit/scaling.csv (r = 1-10, the paper's v0.5.1 numbers); scaling.csv
# is not touched.

include(joinpath(@__DIR__, "run_scaling.jl"))

const R30_HPC = joinpath(@__DIR__, "results", "hpc")
const R30_PATH = joinpath(@__DIR__, "results", "scaling_random_draws30.csv")
r30_path(fam, noise_tag) = joinpath(R30_HPC, "exp4r30_$(fam)_$(noise_tag).csv")

if abspath(PROGRAM_FILE) == (@__FILE__) && !isempty(ARGS)
    if ARGS[1] == "--merge"
        isfile(R30_PATH) && error("$R30_PATH exists; results are never overwritten")
        parts = [r30_path(f, n) for f in (:random_sparse, :random_dense) for n in ("BitFlip", "Depolarizing") if isfile(r30_path(f, n))]
        df = vcat([CSV.read(p, DataFrame) for p in parts]...; cols = :union)
        CSV.write(R30_PATH, df); println("merged ", length(parts), " files, ", nrow(df), " rows -> ", R30_PATH)
    else
        fam, noise_tag = Symbol(ARGS[1]), ARGS[2]
        fam in (:random_sparse, :random_dense) || error("random_sparse or random_dense only")
        noise = noise_tag == "BitFlip" ? BitFlip() : noise_tag == "Depolarizing" ? Depolarizing() : error("noise must be BitFlip or Depolarizing")
        mkpath(R30_HPC)
        run_scaling(; families = (fam,), noises = (noise,), criteria = (:A,), rs = 11:30, path = r30_path(fam, noise_tag))
    end
end
