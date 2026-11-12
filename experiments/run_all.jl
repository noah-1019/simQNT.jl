# julia --project=experiments --threads=auto experiments/run_all.jl   # full run: all CSVs, then plot_all
# julia --project=experiments experiments/run_all.jl --quick  # smoke test (< 5 min) into results/quick/

include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "run_exp0.jl"))
include(joinpath(@__DIR__, "run_scaling.jl"))
include(joinpath(@__DIR__, "run_exp4_check.jl"))
include(joinpath(@__DIR__, "run_exp6.jl"))
include(joinpath(@__DIR__, "run_exp5.jl"))
include(joinpath(@__DIR__, "run_exp7.jl"))      # also Exp 7b
include(joinpath(@__DIR__, "run_exp9.jl"))
include(joinpath(@__DIR__, "run_exp10.jl"))
include(joinpath(@__DIR__, "run_exp11.jl"))
include(joinpath(@__DIR__, "paper_numbers.jl"))
include(joinpath(@__DIR__, "plot_all.jl"))   # top-level, not inside run_all!: Julia 1.12 world-age rules
                                              # mean a function-body `include` isn't callable in the same call

"""
    run_all(; quick = false) -> nothing

Runs `run_exp0 → run_scaling → run_exp4_check → run_exp6 → run_exp5 → run_exp7 (and 7b) → run_exp9 → run_exp10 → run_exp11`
in order, printing wall-clock time per stage, then generates every figure via `plot_all` and (full run only) the paper numbers
via `paper_numbers`. The full run is long (the Euler cells of Exps 5, 7b and 10 take hours; on a cluster run them per line, see
`hpc/` and the `--merge` options of the run_exp*.jl scripts), so every stage is resumable. `quick = true` (or passing `--quick` on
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

    r(name) = joinpath(results_dir, name)
    stage(f, label) = (t = @elapsed f(); println(rpad(label * ":", 16), round(t, digits = 1), "s"))
    stage("run_exp6") do
        run_exp6(; path = r("scaling_bitflip_euler.csv"), (quick ? (; N_grid = N_grid, R_θ = 2, R_mse = 5, M = 5_000, design_time_limit = 60.0) : NamedTuple())...)
    end
    stage("run_exp5") do
        run_exp5(; path = r("exp5_gain.csv"), (quick ? (; N_grid = N_grid, R_θ = 2, R_mse = 5, M = 5_000, scales = (1, 100), design_time_limit = 60.0) : NamedTuple())...)
    end
    stage("run_exp7") do
        run_exp7(; path = r("exp7_robustness.csv"), (quick ? (; cells = ((:star, 16), (:path, 7)), R_θ = 2, R_mse = 5, M = 5_000, design_time_limit = 60.0) : NamedTuple())...)
    end
    stage("run_exp7b") do
        run_exp7b(; path = r("exp7b_two_stage.csv"), (quick ? (; cells = ((:star, 16), (:path, 7)), noises = (BitFlip(), Depolarizing()), R_θ = 1, reps = 2) : NamedTuple())...)
    end
    stage("run_exp9") do
        run_exp9_constants(; path = r("exp9_constants.csv"), (quick ? (; shots = 100_000, thetas = (0.01, 0.1, 0.3)) : NamedTuple())...)
        run_exp9_noise(; exp5_path = r("exp5_gain.csv"), path = r("exp9_noise.csv"))
    end
    stage("run_exp10") do
        run_exp10(; path = r("exp10_budget.csv"), (quick ? (; cells = ((:path, 11), (:tree, 16)), Ms = (20_000,), M_path_extra = 0, R_θ = 2, R_mse = 5) : NamedTuple())...)
    end
    stage("run_exp11") do
        run_exp11(; path = r("exp11_multicast.csv"), (quick ? (; Ns = (3, 4), R_θ = 2) : NamedTuple())...)
    end

    plot_all(results_dir)
    quick || paper_numbers(; dir = results_dir)
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_all()
end
