using Test, Random, simQNT
using Graphs                            # neighbors, used by later property tests
using QuantumSavory                     # Register, Qubit, CliffordRepr, initialize!, project_traceout!, Z, X, Y, Z1, express
import QuantumClifford                  # only to reach the fast Pauli path; never `using` it (clashes with QuantumSavory)
const QC = QuantumClifford
include("oracle.jl")

@testset "simQNT" begin
    @testset "noise"      begin include("test_noise.jl")      end
    @testset "network"    begin include("test_network.jl")    end
    @testset "topologies" begin include("test_topologies.jl") end
    @testset "walk"       begin include("test_walk.jl")       end
    @testset "compile"    begin include("test_compile.jl")    end
    @testset "routing"    begin include("test_routing.jl")    end
    @testset "simulate"   begin include("test_simulate.jl")   end
    @testset "runner"     begin include("test_runner.jl")     end
    @testset "oed model"       begin include("test_oed_model.jl")       end
    @testset "oed candidates"  begin include("test_oed_candidates.jl")  end
    @testset "oed closedform"  begin include("test_oed_closedform.jl")  end
    @testset "oed certificate" begin include("test_oed_certificate.jl") end
    @testset "oed support"     begin include("test_oed_support.jl")     end
    @testset "oed design"      begin include("test_oed_design.jl")      end
    @testset "oed corollary"   begin include("test_oed_corollary.jl")   end
    @testset "naive designs"   begin include("test_naive_designs.jl")   end
    @testset "solver metrics"  begin include("test_solvers_metrics.jl") end
    @testset "robustness"      begin include("test_robustness.jl")      end
    @testset "two stage"       begin include("test_two_stage.jl")       end
    @testset "constants"       begin include("test_constants.jl")       end
    @testset "certificate radius" begin include("test_certificate_radius.jl") end
    @testset "multicast star"  begin include("test_multicast_star.jl")  end
    @testset "oed experiment"  begin include("test_oed_experiment.jl")  end
    @testset "estimate"        begin include("test_estimate.jl")        end
    @testset "visualize"       begin include("test_visualize.jl")       end
end
