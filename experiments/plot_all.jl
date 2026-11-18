# The only place that `include`s every plot_*.jl. Reads committed CSVs and writes
# figures; never solves anything, so this finishes in well under a minute.

using CSV
using DataFrames
include(joinpath(@__DIR__, "plot_exp0.jl"))
include(joinpath(@__DIR__, "plot_scaling.jl"))
include(joinpath(@__DIR__, "plot_exp6.jl"))
include(joinpath(@__DIR__, "plot_exp5.jl"))
include(joinpath(@__DIR__, "plot_exp7.jl"))
include(joinpath(@__DIR__, "plot_exp9.jl"))
include(joinpath(@__DIR__, "plot_exp10.jl"))
include(joinpath(@__DIR__, "plot_exp11.jl"))

"""
    plot_all(results_dir = experiments/results) -> nothing

Regenerates every Exp 0-10 figure from the CSVs already present in `results_dir` (missing
CSVs are skipped with a warning, not an error, so this also works right after Phase 1 or
2 with only some of the later CSVs written yet).
"""
function plot_all(results_dir::AbstractString = joinpath(@__DIR__, "results"))
    exp0_path = joinpath(results_dir, "exp0_mse_vs_criterion.csv")
    if isfile(exp0_path)
        plot_exp0(CSV.read(exp0_path, DataFrame); save_path = joinpath(results_dir, "exp0_mse_vs_criterion.png"))
    else
        @warn "missing $exp0_path; skipping the Exp 0 figure"
    end

    scaling_path = joinpath(results_dir, "scaling.csv")
    if isfile(scaling_path)
        df = CSV.read(scaling_path, DataFrame)
        plot_exp1(df; save_path = joinpath(results_dir, "exp1_a_optimality.png"))
        plot_exp2(df; save_path = joinpath(results_dir, "exp2_d_optimality.png"))
        plot_exp3(df; save_path_A = joinpath(results_dir, "exp3_mse_A.png"),
                      save_path_D = joinpath(results_dir, "exp3_mse_D.png"))
        plot_exp3_ratio(df; save_path_A = joinpath(results_dir, "exp3_ratio_A.png"),
                            save_path_D = joinpath(results_dir, "exp3_ratio_D.png"))
        # Fig. 10 only: the random families on 30 draws (draws 11-30 from run_exp4_random30.jl, 18 Nov); every other figure stays on
        # the 10 draws of scaling.csv
        r30_path = joinpath(results_dir, "scaling_random_draws30.csv")
        df4 = isfile(r30_path) ? vcat(df, CSV.read(r30_path, DataFrame); cols = :union) : df
        plot_exp4(df4; save_path = joinpath(results_dir, "exp4_probes_required.png"),
                      check_path = joinpath(results_dir, "exp4_mse_vs_M_check.csv"),
                      slopes_path = joinpath(results_dir, "exp4_slopes.csv"))
        if any(in(String.(IID_FAMILIES)), df.family)
            plot_random_ensemble(df; save_path = joinpath(results_dir, "exp_random_ensemble.png"))
        end
        exp6_path = joinpath(results_dir, "scaling_bitflip_euler.csv")
        if isfile(exp6_path)
            depol_path = joinpath(@__DIR__, "..", "..", "QNT_paper", "verification", "outputs", "routing_factor_depol_by_N.csv")
            depol = isfile(depol_path) ? CSV.read(depol_path, DataFrame) : (@warn("missing $depol_path; plotting bit flip only in the Exp 6 figure"); nothing)
            b40, d40 = joinpath(results_dir, "exp6_routing_draws40_bitflip.csv"), joinpath(results_dir, "exp6_routing_draws40_depol.csv")
            if isfile(b40) && isfile(d40)                       # 18 Nov: the routing study on 40 draws
                plot_exp6_draws40(CSV.read(b40, DataFrame), CSV.read(d40, DataFrame); save_path = joinpath(results_dir, "exp6_shield_gain.png"))
            else
                plot_exp6(CSV.read(exp6_path, DataFrame), df, depol; save_path = joinpath(results_dir, "exp6_shield_gain.png"))
            end
        else
            @warn "missing $exp6_path; skipping the Exp 6 figure"
        end
    else
        @warn "missing $scaling_path; skipping the Exp 1-4 figures"
    end

    exp5_path = joinpath(results_dir, "exp5_gain.csv")
    if isfile(exp5_path)
        d5 = CSV.read(exp5_path, DataFrame)
        plot_exp5(d5; save_path = joinpath(results_dir, "exp5_gain.png"))
        plot_exp5_lowtheta(d5; save_path = joinpath(results_dir, "exp5_gain_lowtheta.png"))
        sweep_path = joinpath(results_dir, "exp5_gain_sweep.csv")              # 18 Nov: the sweep of the noise scale, if present
        plot_exp5_vs_theta(isfile(sweep_path) ? CSV.read(sweep_path, DataFrame) : d5; save_path = joinpath(results_dir, "exp5_gain_vs_theta.png"))
    else
        @warn "missing $exp5_path; skipping the Exp 5 figures"
    end

    exp9_path = joinpath(results_dir, "exp9_constants_dense.csv")      # 18 Nov: the dense run; exp9_constants.csv is the older 10-point one
    isfile(exp9_path) ? plot_exp9(CSV.read(exp9_path, DataFrame); save_path = joinpath(results_dir, "exp9_constants.png")) :
                        @warn "missing $exp9_path; skipping the Exp 9 figure"

    exp10_path = joinpath(results_dir, "exp10_budget.csv")
    isfile(exp10_path) ? plot_exp10(CSV.read(exp10_path, DataFrame); save_path = joinpath(results_dir, "exp10_budget.png")) :
                         @warn "missing $exp10_path; skipping the Exp 10 figure"

    exp11_path = joinpath(results_dir, "exp11_multicast.csv")
    isfile(exp11_path) ? plot_exp11(CSV.read(exp11_path, DataFrame); save_path = joinpath(results_dir, "exp11_multicast.png")) :
                         @warn "missing $exp11_path; skipping the Exp 11 figure"

    exp7_path = joinpath(results_dir, "exp7_robustness.csv")
    if isfile(exp7_path)
        d7 = CSV.read(exp7_path, DataFrame)
        plot_exp7(d7; save_path = joinpath(results_dir, "exp7_robustness.png"))
        plot_exp7_by_family(d7; save_path = joinpath(results_dir, "exp7_robustness_by_family.png"))
    else
        @warn "missing $exp7_path; skipping the Exp 7 figure"
    end
    # the v0.5.1 rerun with the fixed seeds (run_exp7b_v051.jl, 18 Nov) when it exists; the original exp7b_two_stage.csv is kept
    exp7b_v051 = joinpath(results_dir, "exp7b_two_stage_v051.csv")
    exp7b_path = isfile(exp7b_v051) ? exp7b_v051 : joinpath(results_dir, "exp7b_two_stage.csv")
    isfile(exp7b_path) ? plot_exp7b(CSV.read(exp7b_path, DataFrame); save_path = joinpath(results_dir, "exp7b_two_stage.png")) :
                         @warn "missing $exp7b_path; skipping the Exp 7b figure"
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    dir = isempty(ARGS) ? joinpath(@__DIR__, "results") : ARGS[1]
    plot_all(dir)
end
