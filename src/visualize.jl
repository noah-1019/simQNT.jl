# Methods live in ext/simQNTMakieExt.jl (more specific, win when loaded);
# these are the fallback when no Makie backend is loaded.
const _NO_MAKIE_MSG = "visualize needs a Makie backend: `using CairoMakie` (or GLMakie) and `using GraphMakie`"

visualize(args...; kwargs...) = error(_NO_MAKIE_MSG)
visualize!(args...; kwargs...) = error(_NO_MAKIE_MSG)
layout_positions(args...; kwargs...) = error(_NO_MAKIE_MSG)
