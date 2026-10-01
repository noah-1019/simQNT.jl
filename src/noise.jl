abstract type NoiseModel end
struct BitFlip      <: NoiseModel end
struct Depolarizing <: NoiseModel end

θmax(::BitFlip)      = 0.5
θmax(::Depolarizing) = 0.75

shrink(::BitFlip, θ)        = 1 - 2θ
shrink(::Depolarizing, θ)   = 1 - 4θ/3
unshrink(::BitFlip, q)      = (1 - q) / 2
unshrink(::Depolarizing, q) = 3(1 - q) / 4
dshrink(::BitFlip, θ)       = -2.0            # dq/dθ; constant for both models, θ kept for future models
dshrink(::Depolarizing, θ)  = -4/3
fisher_scale(noise)          = dshrink(noise, 0.0)^2 / 4     # BitFlip 1, Depolarizing 4/9

abstract type Routing end
struct EulerTrail     <: Routing end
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
