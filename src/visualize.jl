# Methods live in ext/simQNTMakieExt.jl (more specific, win when loaded);
# these are the fallback when no Makie backend is loaded.
const _NO_MAKIE_MSG = "visualize needs a Makie backend: `using CairoMakie` (or GLMakie) and `using GraphMakie`"

"""
    visualize(net; layout = :tree, size = (500, 400), kwargs...) -> Figure
    visualize(net, n::AbstractVector{<:Integer}; ...) -> Figure
    visualize(net, w::Walk; ...) -> Figure
    visualize(net, d::Design; tol = 1e-4, ...) -> Figure

Draw a network, a probe (edge width ∝ crossings), a walk (sensing hops solid, shielded hops
dashed, step numbers on the edges) or a design. Needs a Makie backend and GraphMakie:
`using CairoMakie, GraphMakie`. `layout` is `:tree`, a NetworkLayout algorithm, or a vector of
points. Extra keyword arguments go to `graphplot!`.
"""
visualize(args...; kwargs...) = error(_NO_MAKIE_MSG)
"""
    visualize!(ax, net, [n | w | d]; layout = :tree, kwargs...)

In-place version of [`visualize`](@ref): draw into an existing `Makie.Axis`.
"""
visualize!(args...; kwargs...) = error(_NO_MAKIE_MSG)
layout_positions(args...; kwargs...) = error(_NO_MAKIE_MSG)
