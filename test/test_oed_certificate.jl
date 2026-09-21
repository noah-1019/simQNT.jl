using LinearAlgebra

# --- certify on its own support: certified, gap ≈ 0 ---
let θ = [0.05, 0.175, 0.3], q = shrink.(Ref(BitFlip()), θ)
    d = closed_form_design(q)
    cert = certify(d)
    @test cert.certified
    @test cert.gap ≈ 0 atol = 1e-6
end

# --- efficiency_bound reproduces the star3_sweep CSV column ---
# Built directly from each CSV row's own (support, p) so this checks
# `certify`/`sensitivity` independently of whether closed_form_design's own
# p matches the (numerically solved) fixture. The CSV only stores p to 6
# decimal places, which alone limits how tightly efficiency_bound can match.
function _load_star3_certify_rows()
    lines = readlines(joinpath(@__DIR__, "fixtures", "star3_sweep_summary.csv"))[2:end]
    return map(lines) do line
        fields = split(line, ",")
        theta = parse.(Float64, fields[2:4])
        caps = parse.(Int, fields[15:17])
        phi = parse(Float64, fields[9])
        eff = parse(Float64, fields[12])
        support_str = strip(join(fields[21:end], ","), '"')
        support = [(n = parse.(Int, split(part_n, ",")), p = parse(Float64, part_p))
                   for part in split(support_str, " | ")
                   for (part_n, part_p) in (split(part, ":"),)]
        (theta = theta, caps = caps, phi = phi, eff = eff, support = support)
    end
end

@testset "certify reproduces star3_sweep efficiency_bound" begin
    for row in _load_star3_certify_rows()
        q = shrink.(Ref(BitFlip()), row.theta)
        X = reduce(vcat, (permutedims(s.n) for s in row.support))
        p = [s.p for s in row.support]
        p ./= sum(p)
        d = Design(p, X, q, :A, row.phi, :from_csv, collect(1:length(p)))
        cert = certify(d; X_scan = simQNT.box_routes(row.caps))
        @test cert.efficiency_bound ≈ row.eff atol = 5e-6
    end
end
