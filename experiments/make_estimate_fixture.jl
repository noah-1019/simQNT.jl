# Writes test/fixtures/estimate_plateau_*.csv: four bad repetitions of the outlier diagnosis (Phase 3), as data (X, shots, zeros,
# theta_true), with the expected likelihoods taken from the RESTARTS of results/diagnostics/outliers_restarts.csv, not from any new
# estimator: `L_default` is what the old estimate returned (a far point on a plateau) and `L_best` the best of the 26 starts.
#   julia --project=experiments experiments/make_estimate_fixture.jl
include(joinpath(@__DIR__, "diagnose_outliers.jl"))
const CASES = [(:tree, 2, 10, 10, 15), (:tree, 2, 10, 10, 19), (:random_sparse, 12, 9, 10, 23), (:dumbbell, 17, 7, 100, 29)]
fx = joinpath(@__DIR__, "..", "test", "fixtures")
rs = CSV.read(joinpath(DIAG, "outliers_restarts.csv"), DataFrame)
probes, thetas, expected = NamedTuple[], NamedTuple[], NamedTuple[]
for (family, N, r, scale, rep) in CASES
    c = build_cell(family, N, r, scale)
    x = draw_reps(c)[rep]
    tag = cell_tag((family, N, r, scale)); case = "$(tag)_rep$(rep)"
    for k in axes(c.X, 1)
        push!(probes, (case = case, k = k, X = join(c.X[k, :], ";"), shots = x.shots[k], zeros = x.zeros[k]))
    end
    for (j, t) in enumerate(c.θ); push!(thetas, (case = case, channel = j, theta_true = t)); end
    s = rs[(rs.cell .== tag) .& (rs.rep .== rep), :]
    Ls = s.L[2:end]                                  # row 1 is L(θ_true); the rest are the starts
    push!(expected, (case = case, L_true = s.L[1], L_default = s[s.start .== "default_estimate", :L][1], L_best = maximum(Ls)))
end
CSV.write(joinpath(fx, "estimate_plateau_probes.csv"), DataFrame(probes))
CSV.write(joinpath(fx, "estimate_plateau_theta.csv"), DataFrame(thetas))
CSV.write(joinpath(fx, "estimate_plateau_expected.csv"), DataFrame(expected))
println(DataFrame(expected))
