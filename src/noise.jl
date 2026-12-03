abstract type NoiseModel end
"""
    BitFlip()

Bit-flip channel noise, `D_θ(ρ) = (1 - θ) ρ + θ XρX`, with `θ ∈ [0, 1/2]`.

One crossing shrinks the Bloch vector's `Z` component by `q = 1 - 2θ` (see [`shrink`](@ref)).
Works with both routings; the default is [`HadamardShield`](@ref), because `|+⟩` is a fixed
point of the channel and a shielded hop therefore carries no noise.
"""
struct BitFlip      <: NoiseModel end
"""
    Depolarizing()

Depolarizing channel noise: with probability `θ` one of `X`, `Y`, `Z` (each `θ/3`) is applied,
with `θ ∈ [0, 3/4]`.

One crossing shrinks the Bloch vector by `q = 1 - 4θ/3` (see [`shrink`](@ref)). The channel has
no fixed pure state, so the shield trick does not exist: the only routing is
[`EulerTrail`](@ref), and `HadamardShield` with `Depolarizing` throws an `ArgumentError`.
"""
struct Depolarizing <: NoiseModel end

θmax(::BitFlip)      = 0.5
θmax(::Depolarizing) = 0.75

"""
    shrink(noise, θ) -> q

Per-crossing shrink factor of the Bloch vector: `1 - 2θ` for [`BitFlip`](@ref), `1 - 4θ/3` for
[`Depolarizing`](@ref). A probe `n` has Bloch length `Q(n) = ∏ᵢ qᵢ^nᵢ` (see
[`bloch_length`](@ref)). Broadcast over a vector with `shrink.(Ref(noise), θ)`.

The inverse is [`unshrink`](@ref).
"""
shrink(::BitFlip, θ)        = 1 - 2θ
shrink(::Depolarizing, θ)   = 1 - 4θ/3
"""
    unshrink(noise, q) -> θ

Inverse of [`shrink`](@ref): `(1 - q)/2` for `BitFlip`, `3(1 - q)/4` for `Depolarizing`.
"""
unshrink(::BitFlip, q)      = (1 - q) / 2
unshrink(::Depolarizing, q) = 3(1 - q) / 4
dshrink(::BitFlip, θ)       = -2.0            # dq/dθ; constant for both models, θ kept for future models
dshrink(::Depolarizing, θ)  = -4/3
"""
    fisher_scale(noise) -> Float64

`(dq/dθ)² / 4`: `1` for `BitFlip`, `4/9` for `Depolarizing`.

The OED functions ([`info_matrix`](@ref), [`qfim`](@ref), [`qcrb`](@ref), `Design.value`) work in
"`q` units", in which `dq/dθ = -2`; these equal `θ` units for bit flip. The Fisher information in `θ`
units is `fisher_scale(noise)` times the `q`-unit one, so a `q`-unit bound is divided by it:
`crb = qcrb / fisher_scale(noise)` (see [`crb`](@ref)).
"""
fisher_scale(noise)          = dshrink(noise, 0.0)^2 / 4     # BitFlip 1, Depolarizing 4/9

abstract type Routing end
"""
    EulerTrail()

Routing in which every hop senses: the walk crosses each channel exactly `nᵢ` times in the
computational basis. A probe `n` is feasible when its support is connected and either every node
on it has even degree and it touches a terminal (a closed walk), or exactly two nodes have odd
degree and both are terminals (an open trail between them). Default for
[`Depolarizing`](@ref) noise.

See [`compile`](@ref), [`feasible`](@ref).
"""
struct EulerTrail     <: Routing end
"""
    HadamardShield()

Routing for bit-flip networks that stitches sensing bounces together with *shielded* transits: a
hop wrapped in `H … H`, which crosses a channel as `|+⟩`, a fixed point of the bit-flip channel,
so it adds no noise and does not count toward the probe. Every non-zero probe whose channels are
reachable from a terminal is feasible. Default for [`BitFlip`](@ref); not available for
`Depolarizing`.

See [`compile`](@ref), [`transit`](@ref).
"""
struct HadamardShield <: Routing end
default_routing(::BitFlip)      = HadamardShield()
default_routing(::Depolarizing) = EulerTrail()
supports_shield(::BitFlip) = true
supports_shield(::NoiseModel) = false



@inline function _clifford!(slot::RegRef, op)
    sref = slot.reg.staterefs[slot.idx]
    sref.state[] = QC.apply!(sref.state[], op)
    return nothing
end

# Called once per edge traversal, BEFORE the swap to the next node.
# `ops` is a NamedTuple (X=QC.sX(1), Y=QC.sY(1), Z=QC.sZ(1), H=QC.sHadamard(1)) built once per simulate call.
@inline function apply_channel!(rng::AbstractRNG, ::BitFlip, slot::RegRef, θ::Float64, ops)
    rand(rng) < θ && _clifford!(slot, ops.X)
    nothing
end
@inline function apply_channel!(rng::AbstractRNG, ::Depolarizing, slot::RegRef, θ::Float64, ops)
    if rand(rng) < θ
        k = rand(rng, 1:3)
        _clifford!(slot, k == 1 ? ops.X : k == 2 ? ops.Y : ops.Z)
    end
    nothing
end
