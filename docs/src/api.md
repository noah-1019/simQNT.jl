# API reference

All names on this page are exported by `using simQNT`.

```@meta
CurrentModule = simQNT
```

## Networks and topologies

```@docs
Network
nchannels
nnodes
star
path
dumbbell
full_tree
complete_tree
random_graph
```

## Noise models and routing

```@docs
BitFlip
Depolarizing
shrink
unshrink
fisher_scale
EulerTrail
HadamardShield
```

## Probes and walks

```@docs
Walk
compile
feasible
probe
transit
InfeasibleProbeError
```

## Simulation

```@docs
simulate
RegisterBackend
PauliFrameBackend
```

## Information model

```@docs
bloch_length
weights
directions
info_matrix
qfim
qcrb
n_star
```

## Experiment design

```@docs
Design
optimal_design
closed_form_design
column_generation
solve_design
multiplicative_design
out_and_back_seed
pass_through_routes
out_and_back_routes
identifiability
```

## Certificates, rounding and experiments

```@docs
Certificate
certify
sensitivity
prune
reduce_support
protocol_matrix
efficiency
Experiment
design_experiment
crb
```

## Estimation and scoring

```@docs
estimate
design_value
design_efficiency
regret
```

## Visualization

These methods are defined in a package extension that loads with Makie and GraphMakie
(`using CairoMakie, GraphMakie`).

```@docs
visualize
visualize!
```
