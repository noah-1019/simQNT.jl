@test simQNT.θmax(BitFlip()) == 0.5
@test simQNT.θmax(Depolarizing()) == 0.75

# Fast Pauli path vs symbolic path agreement.
let
    reg = Register([Qubit()], [CliffordRepr()])
    slot = reg[1]

    initialize!(slot, Z1)
    @test slot.reg.stateindices[slot.idx] == 1
    simQNT._clifford!(slot, QC.sX(1))
    @test project_traceout!(slot, Z) == 2

    initialize!(slot, Z1)
    apply!(slot, X)
    @test project_traceout!(slot, Z) == 2

    initialize!(slot, Z1)
    simQNT._clifford!(slot, QC.sY(1))
    @test project_traceout!(slot, Z) == 2

    initialize!(slot, Z1)
    simQNT._clifford!(slot, QC.sZ(1))
    @test project_traceout!(slot, Z) == 1
end

# apply_channel! statistics.
let
    ops = (X = QC.sX(1), Y = QC.sY(1), Z = QC.sZ(1))
    rng = Xoshiro(42)
    reg = Register([Qubit()], [CliffordRepr()])
    slot = reg[1]

    for _ in 1:100
        initialize!(slot, Z1)
        simQNT.apply_channel!(rng, BitFlip(), slot, 0.0, ops)
        @test project_traceout!(slot, Z) == 1
    end

    for _ in 1:100
        initialize!(slot, Z1)
        simQNT.apply_channel!(rng, Depolarizing(), slot, 0.0, ops)
        @test project_traceout!(slot, Z) == 1
    end

    M = 200_000
    flips = 0
    for _ in 1:M
        initialize!(slot, Z1)
        simQNT.apply_channel!(rng, BitFlip(), slot, 0.5, ops)
        flips += project_traceout!(slot, Z) == 2
    end
    z = (flips / M - 0.5) / sqrt(0.5 * 0.5 / M)
    @test abs(z) < 4.5

    flips = 0
    for _ in 1:M
        initialize!(slot, Z1)
        simQNT.apply_channel!(rng, Depolarizing(), slot, 0.75, ops)
        flips += project_traceout!(slot, Z) == 2
    end
    z = (flips / M - 0.5) / sqrt(0.5 * 0.5 / M)
    @test abs(z) < 4.5
end
