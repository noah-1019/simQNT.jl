# One task of the v0.4 experiment run, selected by its Slurm array index:
#   0       Exp 0 (design family on dumbbell(3,3)) and the Exp 4 MSE-vs-M check
#   1..16   one (family, noise) line of run_scaling -> experiments/results/hpc/scaling_<family>_<noise>.csv
#   17      the V1-V8 validation suite (experiments/validate_v04.jl)
#
#   julia --project=experiments hpc/run_task.jl <task id>
#
# Every stage is resumable (rows already in its CSV are skipped), so a task killed by the
# time limit can simply be resubmitted with the same id.

include(joinpath(@__DIR__, "..", "experiments", "run_scaling.jl"))     # also common.jl

const LINES = vcat([(f, n) for f in FAMILIES for n in (BitFlip(), Depolarizing())],
                   [(f, n) for f in IID_FAMILIES for n in (BitFlip(), Depolarizing())])
const RESULTS = joinpath(@__DIR__, "..", "experiments", "results")

function run_task(id::Integer)
    LinearAlgebra.BLAS.set_num_threads(1)
    if id == 0
        include(joinpath(@__DIR__, "..", "experiments", "run_exp0.jl"))
        include(joinpath(@__DIR__, "..", "experiments", "run_exp4_check.jl"))
        t = @elapsed Base.invokelatest(run_exp0)
        println("run_exp0: ", round(t, digits = 1), " s")
        t = @elapsed Base.invokelatest(run_exp4_check)
        println("run_exp4_check: ", round(t, digits = 1), " s")
    elseif 1 <= id <= length(LINES)
        family, noise = LINES[id]
        tag = String(nameof(typeof(noise)))
        path = joinpath(RESULTS, "hpc", "scaling_$(family)_$(tag).csv")
        mkpath(dirname(path))
        println("task $id: $family / $tag -> $path")
        t = @elapsed run_scaling(; families = (family,), noises = (noise,), path)
        println("run_scaling($family, $tag): ", round(t / 60, digits = 1), " min")
    elseif id == length(LINES) + 1
        include(joinpath(@__DIR__, "..", "experiments", "validate_v04.jl"))
        t = @elapsed Base.invokelatest(validate_all)
        println("validate_all: ", round(t / 60, digits = 1), " min")
    else
        throw(ArgumentError("task id must be in 0:$(length(LINES) + 1), got $id"))
    end
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_task(parse(Int, ARGS[1]))
end
