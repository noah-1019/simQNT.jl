# "Does any other result change with the two-start estimator (v0.5.1)?" (the \todo in mle.tex; PLAN_paper1_v3 Phase F).
# Reruns the experiments whose numbers come from `mse()` with the new `estimate`, into NEW files (nothing is overwritten), with the same
# designs, draws and seeds as the original runs. Compare with `compare_remse_audit.jl`. The depolarizing low-noise arms of Exp 5 are
# done by run_exp5_remse.jl; Exp 7b is not rerun (its seeds hashed the noise object and cannot be regenerated, see run_exp7.jl).
#
#   julia --project=experiments experiments/run_remse_audit.jl scaling FAMILY NOISE      # Exps 1-4, A and D rows  -> hpc/audit_scaling_*.csv
#   julia --project=experiments experiments/run_remse_audit.jl euler FAMILY              # Exp 6, bit flip under Euler routing
#   julia --project=experiments experiments/run_remse_audit.jl exp5 FAMILY NOISE SCALE  # Exp 5, all designs (the arms not in run_exp5_remse.jl)
#   julia --project=experiments experiments/run_remse_audit.jl exp7 FAMILY N NOISE      # Exp 7 (robustness)
#   julia --project=experiments experiments/run_remse_audit.jl exp10 FAMILY N           # Exp 10 (budget)
#   julia --project=experiments experiments/run_remse_audit.jl exp0                      # Exp 0

include(joinpath(@__DIR__, "run_exp5.jl"))       # common.jl, run_scaling.jl, naive_designs.jl
include(joinpath(@__DIR__, "run_exp6.jl"))
include(joinpath(@__DIR__, "run_exp7.jl"))
include(joinpath(@__DIR__, "run_exp10.jl"))
include(joinpath(@__DIR__, "run_exp0.jl"))

const AUDIT_DIR = joinpath(@__DIR__, "results", "hpc")
noise_of(tag) = tag == "BitFlip" ? BitFlip() : tag == "Depolarizing" ? Depolarizing() : error("noise must be BitFlip or Depolarizing")

if abspath(PROGRAM_FILE) == (@__FILE__) && !isempty(ARGS)
    mkpath(AUDIT_DIR)
    cmd = ARGS[1]
    if cmd == "scaling"
        fam, noise = Symbol(ARGS[2]), noise_of(ARGS[3])
        run_scaling(; families = (fam,), noises = (noise,), path = joinpath(AUDIT_DIR, "audit_scaling_$(fam)_$(ARGS[3]).csv"))
    elseif cmd == "euler"
        fam = Symbol(ARGS[2])
        run_exp6(; families = (fam,), path = joinpath(AUDIT_DIR, "audit_euler_$(fam).csv"))
    elseif cmd == "exp5"
        fam, noise, scale = Symbol(ARGS[2]), noise_of(ARGS[3]), parse(Int, ARGS[4])
        run_exp5(; families = (fam,), noises = (noise,), scales = (scale,), path = joinpath(AUDIT_DIR, "audit_exp5_$(fam)_$(ARGS[3])_$(scale).csv"))
    elseif cmd == "exp7"
        fam, N, noise = Symbol(ARGS[2]), parse(Int, ARGS[3]), noise_of(ARGS[4])
        run_exp7(; cells = ((fam, N),), noises = (noise,), path = joinpath(AUDIT_DIR, "audit_exp7_$(fam)_$(N)_$(ARGS[4]).csv"))
    elseif cmd == "exp10"
        fam, N = Symbol(ARGS[2]), parse(Int, ARGS[3])
        run_exp10(; cells = ((fam, N),), path = joinpath(AUDIT_DIR, "audit_exp10_$(fam)_$(N).csv"))
    elseif cmd == "exp0"
        run_exp0(; path = joinpath(AUDIT_DIR, "audit_exp0.csv"))
    else
        error("unknown command $cmd")
    end
end
