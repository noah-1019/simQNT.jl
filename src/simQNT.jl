module simQNT

using QuantumSavory
using Graphs
using Random
using LinearAlgebra
using Statistics
using JuMP
using Clarabel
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

export Network, BitFlip, Depolarizing, EulerTrail, HadamardShield,
       Walk, compile, feasible, probe, transit,
       simulate,
       star, path, dumbbell, full_tree, random_graph,
       InfeasibleProbeError,
       # OED
       Design, Certificate,
       shrink, unshrink, bloch_length, weights, directions, info_matrix, qfim, qcrb, n_star,
       closed_form_design, out_and_back_seed, identifiability,
       solve_design, multiplicative_design, column_generation,
       certify, sensitivity, prune, reduce_support, protocol_matrix, efficiency

end # module simQNT
