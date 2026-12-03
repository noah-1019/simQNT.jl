# The probe model

This page summarizes the model simQNT simulates and the experiment-design quantities it computes.
The accompanying paper has the derivations.

## Network and noise

A quantum network is a graph ``G = (V, E)`` with a set of **terminal nodes** ``V' \subseteq V``,
the only nodes where a qubit can be prepared or measured. Each edge ``i`` is a noisy channel with
an unknown parameter ``\theta_i``. Two noise models are implemented:

```math
\text{bit flip:}\quad \mathcal{D}_\theta(\rho) = (1-\theta)\,\rho + \theta\, X\rho X,
\qquad \theta \in [0, \tfrac12],
```

```math
\text{depolarizing:}\quad \mathcal{D}_\theta(\rho) = (1-\theta)\,\rho
  + \tfrac{\theta}{3}\,(X\rho X + Y\rho Y + Z\rho Z),
\qquad \theta \in [0, \tfrac34].
```

One crossing of channel ``i`` shrinks the relevant Bloch-vector component by

```math
q_i = 1 - 2\theta_i \ \text{(bit flip)}, \qquad q_i = 1 - \tfrac43\theta_i \ \text{(depolarizing)}.
```

## What a probe is

A **probe** is one round of the experiment: prepare ``|0\rangle`` at a terminal, route the qubit
across the network (possibly crossing some channels several times), and measure it in ``Z`` at a
terminal. These channels are Pauli channels, which commute, so the effect of a route depends only
on how many times it crosses each channel, not on the order. A probe is therefore described by an
integer vector

```math
n = (n_1, \dots, n_N) \in \mathbb{Z}_{\ge 0}^N ,
```

where ``n_i`` is the number of times it crosses channel ``i``. The routing decides which vectors
are feasible, that is, which ones some walk between terminals can realize (see [`EulerTrail`](@ref),
[`HadamardShield`](@ref) and [`compile`](@ref)).

The probe shrinks the Bloch vector to length

```math
Q(n) = \prod_i q_i^{n_i} = e^{-\langle n, \ell\rangle}, \qquad \ell_i = -\log q_i \ge 0,
```

and the measurement is a Bernoulli trial with

```math
P_0 = \frac{1 + Q(n)}{2}, \qquad P_1 = \frac{1 - Q(n)}{2}.
```

Repeating a probe estimates ``Q(n)``, which carries information about the ``\theta_i`` it crosses.

### The Hadamard shield

For bit-flip noise, ``|+\rangle`` is a fixed point of the channel. A crossing wrapped in
``H \ldots H`` therefore adds no noise. [`HadamardShield`](@ref) routing uses such shielded hops
to reach a channel, bounce across it ``n_i`` times in the computational basis, and move on, so
every probe vector is feasible. The depolarizing channel has no fixed pure state, so there is no
shield and routing constrains the feasible probes.

## Information in a probe

A single shot of probe ``n`` carries a rank-one Fisher information matrix. In bit-flip units it is

```math
F_n = w(n)\,(D^{-1} n)(D^{-1} n)^{\mathsf T}, \qquad D = \operatorname{diag}(q_1,\dots,q_N),
\qquad w(n) = \frac{4\,Q(n)^2}{1 - Q(n)^2}.
```

For depolarizing noise, the information about ``\theta`` is ``4/9`` of this
([`fisher_scale`](@ref)). The weight ``w(n)`` vanishes both for ``Q \to 1`` (too few crossings:
no signal) and for ``Q \to 0`` (too many: the outcome is a fair coin). So each channel has a
finite best number of crossings. For a probe that crosses only channel ``i``, the continuous
optimum is

```math
n_i^\star = \frac{u^\star}{2\,(-\log q_i)} \approx \frac{0.7968}{-\log q_i},
\qquad u^\star \approx 1.5936 \ \text{the root of}\ u + 2e^{-u} = 2,
```

see [`n_star`](@ref). At this optimum ``Q^\star \approx 0.451`` and ``P_0^\star \approx 0.7254``,
whatever the noise strength. This makes a convenient check of the simulator.

## Designs

An experiment sends ``M`` probes drawn from a **design** ``\xi``, a probability distribution over
candidate probes. Independent probes add their information, so

```math
F_{\text{total}} = M \cdot \mathcal{M}(\xi), \qquad
\mathcal{M}(\xi) = \sum_k p_k\, w(n_k)\,(D^{-1}n_k)(D^{-1}n_k)^{\mathsf T}
```

([`info_matrix`](@ref)). simQNT chooses ``\xi`` to optimize a scalar criterion of
``\mathcal{M}(\xi)``:

- **A-optimal**: minimize ``\operatorname{tr}\mathcal{M}^{-1}``, the total variance bound;
- **D-optimal**: maximize ``\log\det\mathcal{M}``;
- **E-optimal**: maximize ``\lambda_{\min}(\mathcal{M})``.

These are convex problems over the weights. A design is optimal exactly when no probe has a
sensitivity ``\psi(n, \xi)`` above ``\operatorname{tr}\mathcal{M}^{-1}`` (A) or ``N`` (D), by the
Kiefer–Wolfowitz equivalence theorem. [`certify`](@ref) checks this condition and turns any gap
into a guaranteed efficiency.

- **Every probe feasible** (bit flip with the shield): the optimal design probes each channel in
  isolation, at its best integer number of crossings, with weights ``p_i \propto s_i^{-1/2}`` (A) or
  uniform (D), where ``s_i`` is that probe's information. See [`closed_form_design`](@ref); no
  solver is needed.
- **Routing constrains the probes** (Euler-trail routing): the design is found by
  [`column_generation`](@ref), which starts from one out-and-back probe per channel and adds
  feasible probes whose sensitivity exceeds the bound until none is left. The result is certified
  over the probes the pricing step can reach.

[`design_experiment`](@ref) rounds the design to integer shot counts for a budget ``M``
([`protocol_matrix`](@ref)). [`simulate`](@ref) runs it, [`estimate`](@ref) fits ``\hat\theta`` by
maximum likelihood, and [`crb`](@ref) gives the Cramér–Rao bound
``\operatorname{tr} F_{\text{total}}^{-1}`` to compare the estimator's mean-squared error with.
