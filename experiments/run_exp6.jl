# Exp 6: what the Hadamard shield buys. Bit flip on the same draws and grid as Exp 1-4, A-optimal designs
# under EulerTrail routing (every hop senses), to compare with the shield rows already in scaling.csv.
#
#   julia --project=experiments experiments/run_exp6.jl                 # all families -> results/scaling_bitflip_euler.csv
#   julia --project=experiments experiments/run_exp6.jl path            # one family   -> results/hpc/exp6_path.csv
#   julia --project=experiments experiments/run_exp6.jl --merge         # results/hpc/exp6_*.csv -> scaling_bitflip_euler.csv
#
# One family per process is the way to run it in parallel: the design time limit is CPU time of the process, so
# threads inside one process would inflate it (see _cpu_seconds). A bit-flip path at high theta has a very small
# q, so lines may stop at the time limit. The existing rule stops a line at the first N where a draw is not good,
# and the limit is NOT raised to fill the plot.

include(joinpath(@__DIR__, "run_scaling.jl"))     # also common.jl

const EXP6_PATH = joinpath(@__DIR__, "results", "scaling_bitflip_euler.csv")

"""
    run_exp6(; families = FAMILIES, path = EXP6_PATH, kwargs...) -> DataFrame

`run_scaling` with `noises = (BitFlip(),)`, `routings = (EulerTrail(),)` and `criteria = (:A,)`. `kwargs` go to
`run_scaling` (e.g. `N_grid`, `R_θ`, `M`, `design_time_limit`). The `_iid` families are not run.
"""
run_exp6(; families = FAMILIES, path::AbstractString = EXP6_PATH, kwargs...) =
    run_scaling(; families, noises = (BitFlip(),), routings = (EulerTrail(),), criteria = (:A,), path, kwargs...)

function merge_exp6(; dir = joinpath(@__DIR__, "results", "hpc"), path = EXP6_PATH)
    parts = sort(filter(f -> startswith(f, "exp6_") && endswith(f, ".csv"), readdir(dir)))
    isempty(parts) && error("no exp6_*.csv in $dir")
    df = vcat([CSV.read(joinpath(dir, f), DataFrame) for f in parts]...; cols = :union)
    CSV.write(path, df)
    println("merged ", length(parts), " files, ", nrow(df), " rows -> ", path)
    return df
end

if abspath(PROGRAM_FILE) == @__FILE__
    if isempty(ARGS)
        run_exp6()
    elseif ARGS[1] == "--merge"
        merge_exp6()
    else
        fam = Symbol(ARGS[1])
        fam in FAMILIES || error("unknown family $fam; expected one of $FAMILIES")
        mkpath(joinpath(@__DIR__, "results", "hpc"))
        run_exp6(; families = (fam,), path = joinpath(@__DIR__, "results", "hpc", "exp6_$(fam).csv"))
    end
end
