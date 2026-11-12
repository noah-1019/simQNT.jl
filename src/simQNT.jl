module simQNT

using QuantumSavory
using Graphs
using Random
using LinearAlgebra
using Statistics
using Printf
using JuMP
using Clarabel
using Optim
import QuantumClifford
const QC = QuantumClifford

include("noise.jl")
include("network.jl")
include("topologies.jl")
include("walk.jl")
include("compile.jl")
include("simulate.jl")
include("runner.jl")
include("oed/model.jl")
include("oed/design.jl")
include("oed/candidates.jl")
include("oed/closedform.jl")
include("oed/certificate.jl")
include("oed/support.jl")
include("oed/experiment.jl")
include("solvers/solvers.jl")
include("estimate.jl")
include("visualize.jl")
include("show.jl")

export Network, BitFlip, Depolarizing, EulerTrail, HadamardShield,
       RegisterBackend, PauliFrameBackend,
       Walk, compile, feasible, probe, transit,
       simulate, estimate, crb,
       star, path, dumbbell, full_tree, complete_tree, random_graph,
       nnodes, nchannels,
       InfeasibleProbeError,
       # OED
       Design, Certificate, Experiment,
       shrink, unshrink, fisher_scale, bloch_length, weights, directions, info_matrix, qfim, qcrb, n_star,
       closed_form_design, out_and_back_seed, identifiability,
       solve_design, multiplicative_design, column_generation,
       certify, sensitivity, prune, reduce_support, protocol_matrix, efficiency, pass_through_routes, out_and_back_routes,
       optimal_design, design_experiment,
       # solvers (src/solvers)
       design_value, design_efficiency, regret,
       # visualization (methods live in the extension)
       visualize, visualize!

end # module simQNT
