abstract type NoiseModel end
struct BitFlip      <: NoiseModel end
struct Depolarizing <: NoiseModel end

θmax(::BitFlip)      = 0.5
θmax(::Depolarizing) = 0.75

@inline function _pauli!(slot::RegRef, op)
    sref = slot.reg.staterefs[slot.idx]
    sref.state[] = QC.apply!(sref.state[], op)
    return nothing
end

# Called once per edge traversal, BEFORE the swap to the next node.
# `ops` is a NamedTuple (X=QC.sX(1), Y=QC.sY(1), Z=QC.sZ(1)) built once per simulate call.
@inline function apply_channel!(rng::AbstractRNG, ::BitFlip, slot::RegRef, θ::Float64, ops)
    rand(rng) < θ && _pauli!(slot, ops.X)
    nothing
end
@inline function apply_channel!(rng::AbstractRNG, ::Depolarizing, slot::RegRef, θ::Float64, ops)
    if rand(rng) < θ
        k = rand(rng, 1:3)
        _pauli!(slot, k == 1 ? ops.X : k == 2 ? ops.Y : ops.Z)
    end
    nothing
end
