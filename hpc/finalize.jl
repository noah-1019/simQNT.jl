# After every array task has finished: merge the per-line CSVs into
# experiments/results/scaling.csv (replacing any local partial run) and draw every figure.
#
#   julia --project=experiments hpc/finalize.jl

using CSV, DataFrames
const RESULTS = joinpath(@__DIR__, "..", "experiments", "results")

parts = sort(filter(f -> startswith(f, "scaling_") && endswith(f, ".csv"), readdir(joinpath(RESULTS, "hpc"))))
isempty(parts) && error("no experiments/results/hpc/scaling_*.csv found")
dfs = [CSV.read(joinpath(RESULTS, "hpc", f), DataFrame) for f in parts]
df = vcat(dfs...; cols = :union)
CSV.write(joinpath(RESULTS, "scaling.csv"), df)
println("merged ", length(parts), " files, ", nrow(df), " rows -> experiments/results/scaling.csv")
println(combine(groupby(df, [:family, :noise]), :N => maximum => :N_max, nrow => :rows,
                :status => (s -> join(unique(s), "/")) => :statuses))

include(joinpath(@__DIR__, "..", "experiments", "plot_all.jl"))
plot_all(RESULTS)
