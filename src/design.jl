function apportion(p::AbstractVector{<:Real}, M::Integer)
    M >= 0 || throw(ArgumentError("M must be non-negative"))
    all(>=(0), p) || throw(ArgumentError("weights must be non-negative"))
    s = sum(p)
    s > 0 || throw(ArgumentError("sum(p) must be positive"))

    q = Float64.(p) ./ s
    raw = M .* q
    m = floor.(Int, raw)
    leftover = M - sum(m)
    frac = raw .- m
    order = sortperm(1:length(p); by = i -> (-frac[i], i))
    for k in 1:leftover
        m[order[k]] += 1
    end
    return m
end

function simulate(net::Network, X::AbstractMatrix{<:Integer}, p::AbstractVector{<:Real}, M::Integer;
                   rng::AbstractRNG = Random.default_rng())
    K, Ncols = size(X)
    Ncols == nchannels(net) ||
        throw(ArgumentError("size(X, 2) = $Ncols != number of channels $(nchannels(net))"))
    length(p) == K ||
        throw(ArgumentError("length(p) = $(length(p)) != number of rows of X ($K)"))

    walks = [compile(net, view(X, k, :)) for k in 1:K]
    shots = apportion(p, M)
    zeros_vec = [simulate(net, walks[k], shots[k]; rng) for k in 1:K]
    return (shots = shots, zeros = zeros_vec)
end
