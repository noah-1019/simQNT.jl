# Validation of the v0.5 changes (PLAN_v0.5.md, section 1, step 5).
#
#   julia --project=experiments --threads=4 experiments/validate_v05.jl
#
# Writes results/validation_v05/*.csv. Every row carries the expected value, the measured
# value, the tolerance and whether it passed, so the owner can check it by eye. Each
# section is independent and added by the phase that needs it (C1 in Phase 1, V-S1..V-S3
# in Phase 7, ...). Nothing here is used by the Exp 0-11 pipeline. The v0.4 baseline is
# read from results/v0.4/ (the CSVs as they were before Phase 1 reran anything).

using simQNT
using Random
using Statistics
using LinearAlgebra
using Printf
using CSV
using DataFrames
include("run_scaling.jl")     # common.jl + _scaling_cell

const VDIR = joinpath(@__DIR__, "results", "validation_v05")
const V04 = joinpath(@__DIR__, "results", "v0.4")

# One validation row. `tol` is absolute unless `relative = true`.
function check_row(id, quantity, expected, measured, tol; relative = false)
    err = abs(measured - expected) / (relative ? abs(expected) : 1)
    return (id = id, quantity = quantity, expected = expected, measured = measured,
            tolerance = tol, relative = relative, error = err, pass = err <= tol)
end

function validate_all(; dir = VDIR)
    mkpath(dir)
    LinearAlgebra.BLAS.set_num_threads(1)
    # w("C1_vs_v04.csv", c1_vs_v04())      # Phase 1
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    validate_all()
end
