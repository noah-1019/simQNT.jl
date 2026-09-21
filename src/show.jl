function Base.show(io::IO, w::Walk)
    buf = IOBuffer()
    print(buf, w.nodes[1])
    for (k, h) in enumerate(w.hops)
        print(buf, h.shielded ? " ⇢ " : " → ", w.nodes[k+1])
    end
    ns = nshielded(w)
    if ns == 0
        print(io, "Walk: ", String(take!(buf)), "  ($(length(w)) hops)")
    else
        print(io, "Walk: ", String(take!(buf)), "  ($(length(w)) hops, $ns shielded)")
    end
end

# Port of ../SDP_solver/src/output.py's print_design: one probe per row,
# heaviest first, then its p and Q.
function Base.show(io::IO, ::MIME"text/plain", d::Design)
    println(io, "Design ($(d.criterion), $(d.status)): $(length(d.support)) support probes, ",
            "value = ", @sprintf("%.5f", d.value))
    rows = table(d)
    if isempty(rows)
        print(io, "(empty design)")
        return
    end
    n_strs = [join([@sprintf("%2d", v) for v in r.probe], " ") for r in rows]
    width = maximum(length, n_strs)
    for (k, (s, r)) in enumerate(zip(n_strs, rows))
        print(io, "[", rpad(s, width), "] | p = ", @sprintf("%.4f", r.p), "  (Q = ", @sprintf("%.4f", r.Q), ")")
        k < length(rows) && println(io)
    end
end

# Port of print_certificate: certified/gap on one line, then the bound.
function Base.show(io::IO, ::MIME"text/plain", c::Certificate)
    status = c.certified ? "YES" : "NO"
    println(io, "certified = ", status, "  | gap = ", @sprintf("%.4e", c.gap),
            "  (relative = ", @sprintf("%.4e", c.relative_gap), ")")
    print(io, "bound = ", @sprintf("%.4f", c.bound), "  | max_sensitivity = ",
          @sprintf("%.4f", c.max_sensitivity), "  | efficiency_bound = ",
          @sprintf("%.4f", c.efficiency_bound))
end

# Port of print_sol: θ0, full design, pruned design, protocol counts,
# certificate, then M / relaxed CRB / exact CRB / efficiency.
function Base.show(io::IO, ::MIME"text/plain", ex::Experiment)
    println(io, "θ0: ", ex.θ0)
    println(io)
    println(io, "Full design")
    show(io, MIME"text/plain"(), ex.design)
    println(io)
    println(io)
    println(io, "Pruned design")
    show(io, MIME"text/plain"(), ex.pruned)
    println(io)
    println(io)
    println(io, "Protocol (M = $(ex.M))")
    for k in 1:size(ex.X, 1)
        println(io, "[", join([@sprintf("%2d", v) for v in ex.X[k, :]], " "), "] | count = ", ex.counts[k])
    end
    println(io)
    println(io, "Certificate")
    show(io, MIME"text/plain"(), ex.certificate)
    println(io)
    println(io)
    println(io, "M total: ", ex.M)
    println(io, "Approximate QCRB: ", @sprintf("%.6g", ex.crb_relaxed))
    println(io, "Actual QCRB: ", @sprintf("%.6g", ex.crb_exact))
    print(io, "Efficiency: ", @sprintf("%.6g", ex.efficiency))
end
