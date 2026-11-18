# Fig. 11 (18 Nov): the routing study with 40 draws instead of 10. Adds draws r = 11-40 on every family and grid point, designs only
# (R_mse = 0: no MSE simulation; the figure and the routing/noise factors need A values only):
#   bitflip_euler   A-optimal designs under Euler routing (the run_exp6 path)
#   bitflip_shield  A-optimal designs with Hadamard shielding (closed form)
#   depol_euler     A-optimal depolarizing designs under Euler routing (the run_scaling path, A criterion)
# The unconstrained closed form A_free (QNT_paper/verification/routing_decomposition.jl part 4) is computed at merge time.
#
#   julia --project=experiments experiments/run_exp6_draws40.jl ARM FAMILY     # -> results/hpc/exp6d40_<arm>_<family>.csv
#   julia --project=experiments experiments/run_exp6_draws40.jl --merge         # -> results/exp6_routing_draws40_{bitflip,depol}.csv
#
# The merged CSVs hold all 40 draws: r = 1-10 copied from scaling.csv / scaling_bitflip_euler.csv (the original rows, so the 10-draw
# numbers are unchanged), r = 11-40 from the new runs. scaling.csv and scaling_bitflip_euler.csv are not touched.

include(joinpath(@__DIR__, "run_scaling.jl"))

const D40_RS = 11:40
const D40_HPC = joinpath(@__DIR__, "results", "hpc")
d40_path(arm, fam) = joinpath(D40_HPC, "exp6d40_$(arm)_$(fam).csv")

function run_d40(arm::AbstractString, fam::Symbol; rs = D40_RS, N_grid = N_GRID)
    mkpath(D40_HPC)
    kw = (families = (fam,), N_grid, criteria = (:A,), R_mse = 0, rs, path = d40_path(arm, fam))
    arm == "bitflip_euler"  && return run_scaling(; noises = (BitFlip(),), routings = (EulerTrail(),), kw...)
    arm == "bitflip_shield" && return run_scaling(; noises = (BitFlip(),), routings = (nothing,), kw...)
    arm == "depol_euler"    && return run_scaling(; noises = (Depolarizing(),), routings = (nothing,), kw...)
    error("arm must be bitflip_euler, bitflip_shield or depol_euler")
end

function merge_d40(; out_bitflip = joinpath(@__DIR__, "results", "exp6_routing_draws40_bitflip.csv"),
                     out_depol = joinpath(@__DIR__, "results", "exp6_routing_draws40_depol.csv"))
    (isfile(out_bitflip) || isfile(out_depol)) && error("exp6_routing_draws40_*.csv exist; results are never overwritten")
    readarm(arm) = vcat([CSV.read(d40_path(arm, f), DataFrame) for f in FAMILIES if isfile(d40_path(arm, f))]...; cols = :union)
    s = CSV.read(joinpath(@__DIR__, "results", "scaling.csv"), DataFrame)
    e = CSV.read(joinpath(@__DIR__, "results", "scaling_bitflip_euler.csv"), DataFrame)
    s = s[(s.criterion .== "A") .& (s.family .∈ Ref(String.(FAMILIES))) .& (s.r .<= 10), :]
    e = e[(e.criterion .== "A") .& (e.r .<= 10), :]
    keep = [:family, :N, :r, :noise, :routing, :criterion, :status, :value, :design_seconds, :design_cpu_seconds, :support_size, :rounds, :hit_cap]
    sel(d) = select(d, keep)
    bit = vcat(sel(s[s.noise .== "BitFlip", :]), sel(e), sel(readarm("bitflip_shield")), sel(readarm("bitflip_euler")))
    bit.source = ifelse.(bit.r .<= 10, "original", "draws40")
    dep = vcat(sel(s[s.noise .== "Depolarizing", :]), sel(readarm("depol_euler")))
    dep.source = ifelse.(dep.r .<= 10, "original", "draws40")
    c = fisher_scale(Depolarizing())
    dep.A_free = [begin _, _, θ = draw(Symbol(row.family), row.N, row.r); closed_form_design(shrink.(Ref(Depolarizing()), θ); criterion = :A).value / c end
                  for row in eachrow(dep)]
    dep.ratio = ifelse.(dep.status .∈ Ref(("optimal", "closed_form")), dep.value ./ dep.A_free, NaN)
    sort!(bit, [:family, :routing, :N, :r]); sort!(dep, [:family, :N, :r])
    CSV.write(out_bitflip, bit); CSV.write(out_depol, dep)
    println("bit flip: ", nrow(bit), " rows; depolarizing: ", nrow(dep), " rows")
    return bit, dep
end

if abspath(PROGRAM_FILE) == (@__FILE__) && !isempty(ARGS)
    ARGS[1] == "--merge" ? merge_d40() : run_d40(ARGS[1], Symbol(ARGS[2]))
end
