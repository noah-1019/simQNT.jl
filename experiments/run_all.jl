# julia --project=experiments --threads=auto experiments/run_all.jl   # full run: all CSVs, then plot_all
# julia --project=experiments experiments/run_all.jl --quick  # smoke test (< 5 min) into results/quick/

include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "run_exp0.jl"))
include(joinpath(@__DIR__, "run_scaling.jl"))
include(joinpath(@__DIR__, "run_exp4_check.jl"))
include(joinpath(@__DIR__, "plot_all.jl"))   # top-level, not inside run_all!: Julia 1.12 world-age rules
                                              # mean a function-body `include` isn't callable in the same call

"""
    run_all(; quick = false) -> nothing

Runs `run_exp0 → run_scaling → run_exp4_check` in order, printing wall-clock time per
stage, then generates every figure via `plot_all`. `quick = true` (or passing `--quick` on
the command line) shrinks every run to a smoke test -- `R_θ = 2`, `R_mse = 5`, `M = 5_000`,
the first three `N` of every family's grid, `n_random = 5` -- and writes into
`results/quick/` instead of `results/`. Every stage is resumable (see `withcsv`), so a
killed full run continues where it left off when re-invoked with the same call.
"""
function run_all(; quick::Bool = "--quick" in ARGS)
    results_dir = quick ? joinpath(@__DIR__, "results", "quick") : joinpath(@__DIR__, "results")
    mkpath(results_dir)

    if quick
        N_grid = Dict(fam => sort(N_GRID[fam])[1:min(3, length(N_GRID[fam]))] for fam in ALL_FAMILIES)
        exp0_kwargs = (; R_mse = 5, n_random = 5, M = 5_000)
        scaling_kwargs = (; N_grid = N_grid, R_θ = 2, R_mse = 5, M = 5_000, design_time_limit = 60.0)
        check_kwargs = (; R_mse = 5, M = 5_000)
    else
        exp0_kwargs = NamedTuple()
        scaling_kwargs = (; design_time_limit = 300.0)
        check_kwargs = NamedTuple()
    end

    t0 = @elapsed run_exp0(; path = joinpath(results_dir, "exp0_mse_vs_criterion.csv"), exp0_kwargs...)
    println("run_exp0:       ", round(t0, digits = 1), "s")

    t1 = @elapsed run_scaling(; path = joinpath(results_dir, "scaling.csv"), scaling_kwargs...)
    println("run_scaling:    ", round(t1, digits = 1), "s")

    t2 = @elapsed run_exp4_check(; path = joinpath(results_dir, "exp4_mse_vs_M_check.csv"), check_kwargs...)
    println("run_exp4_check: ", round(t2, digits = 1), "s")

    plot_all(results_dir)
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_all()
end
