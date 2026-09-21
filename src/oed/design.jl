struct Design
    p::Vector{Float64}            # weights over the candidate set
    X::Matrix{Int}                 # candidate routes
    q::Vector{Float64}             # shrinking factors used
    criterion::Symbol
    value::Float64                 # Phi at the optimum
    status::Symbol
    support::Vector{Int}           # indices with p > 1e-6
end

info_matrix(d::Design) = info_matrix(d.p, d.X, d.q)

# Python's phi dict, in one place: :A tr(inv(M)), :D -logdet(M), :E 1/eigmin(M).
function criterion_value(criterion::Symbol, M::AbstractMatrix{<:Real})
    Ms = Symmetric(Matrix(M))
    if criterion == :A
        return tr(inv(Ms))
    elseif criterion == :D
        return -logdet(Ms)
    elseif criterion == :E
        return 1.0 / eigmin(Ms)
    else
        throw(ArgumentError("criterion must be :A, :D or :E"))
    end
end

# (probe, p, Q) rows for the support, heaviest first.
function table(d::Design; tol::Real = 1e-4)
    idx = findall(>(tol), d.p)
    idx = idx[sortperm(d.p[idx]; rev = true)]
    return [(probe = d.X[i, :], p = d.p[i], Q = bloch_length(d.X[i, :], d.q)) for i in idx]
end
