# Shared look of every figure in the paper. `include`d by plot_exp0.jl and plot_scaling.jl.
#
# Figures are drawn at their final printed size: PAPER_WIDTH is the \textwidth of the
# IEEE conference template, in points, and fonts are in points too, so a figure included
# at \textwidth prints its text at the sizes set below. Text uses Computer Modern, to match
# LaTeX math, and panel titles are regular weight rather than bold.
#
# Bit flip is blue with circles, depolarizing is orange with squares, so the two stay
# distinguishable in grayscale and for color-blind readers.

using CairoMakie

const PAPER_WIDTH = 516            # \textwidth of IEEEtran conference, in pt
const COLUMN_WIDTH = 252           # \columnwidth of the same class (read with \showthe\columnwidth), in pt
const COLOR_BITFLIP = "#2a78d6"
const COLOR_DEPOL = "#eb6834"
const COLOR_AQUA = "#1baf7a"
const COLOR_REF = "#6f6e69"        # reference lines and other neutral marks

# (tag in the CSV, label in the figure, color, marker)
const NOISE_STYLE = (("BitFlip", "Bit flip", COLOR_BITFLIP, :circle),
                     ("Depolarizing", "Depolarizing", COLOR_DEPOL, :rect))

const PAPER_THEME = merge(
    Theme(
        fontsize = 9,
        figure_padding = (2, 6, 2, 4),
        Axis = (titlefont = :regular, titlesize = 9.5, titlegap = 3,
                xlabelsize = 9, ylabelsize = 9, xticklabelsize = 8, yticklabelsize = 8,
                xlabelpadding = 1, ylabelpadding = 2,
                spinewidth = 0.6, xtickwidth = 0.6, ytickwidth = 0.6, xticksize = 2.5, yticksize = 2.5,
                xgridwidth = 0.4, ygridwidth = 0.4,
                xgridcolor = (:black, 0.07), ygridcolor = (:black, 0.07),
                xminorticksvisible = false, yminorticksvisible = false),
        Legend = (framevisible = false, labelsize = 8.5, patchsize = (16, 7), rowgap = 1, colgap = 10,
                  padding = (0, 0, 0, 0), margin = (0, 0, 0, 0)),
        Lines = (linewidth = 1.2,),
        Scatter = (markersize = 4.5,),
        Errorbars = (linewidth = 0.6, whiskerwidth = 2.5),
    ),
    theme_latexfonts())
set_theme!(PAPER_THEME)

# LaTeX-style tick labels for a log axis that covers the values `vals`: powers of ten when
# the range spans many decades, 1-2-5 multiples when it spans a few, and a finer set when it
# spans less than one. Fractional exponents such as 10^{2.5} are never used. Candidates just
# outside the data are allowed because the axis has a small margin; Makie drops any that
# fall outside the final limits.
function log_ticks(vals; plain::Bool = false)
    v = filter(x -> isfinite(x) && x > 0, collect(Float64, vals))
    isempty(v) && return Makie.automatic
    lo, hi = extrema(v)
    span = log10(hi / lo)
    kmin, kmax = floor(Int, log10(lo)), ceil(Int, log10(hi))
    if span > 2.2
        step = max(1, ceil(Int, span / 5))
        pts = [(1.0, k) for k in kmin:step:kmax]
    elseif span > 0.8
        pts = [(m, k) for k in kmin:kmax for m in (1.0, 2.0, 5.0)]
    else
        pts = [(m, k) for k in kmin:kmax for m in (1.0, 1.5, 2.0, 3.0, 5.0, 7.0)]
    end
    pts = filter(((m, k),) -> lo / 1.1 <= m * 10.0^k <= hi * 1.1, pts)
    if length(pts) < 2                       # keep at least two ticks on a very narrow range
        return ([lo, hi], [_sci_label(lo; plain), _sci_label(hi; plain)])
    end
    return ([m * 10.0^k for (m, k) in pts], [_tick_label(m, k; plain) for (m, k) in pts])
end

# `plain = true` writes 0.01 ... 5000 as ordinary numbers ("2", "0.5", "1000") and keeps the 10^k form outside that range.
function _tick_label(m::Real, k::Integer; plain::Bool = false)
    if plain && -2 <= k <= 3
        x = m * 10.0^k
        return string(round(x; sigdigits = 3) |> y -> isinteger(y) ? string(Int(y)) : string(y))
    end
    m == 1 && return L"10^{%$k}"
    mstr = isinteger(m) ? string(Int(m)) : string(m)
    return L"%$(mstr) \times 10^{%$k}"
end

function _sci_label(x::Real; plain::Bool = false)
    k = floor(Int, log10(x))
    return _tick_label(round(x / 10.0^k, sigdigits = 2), k; plain)
end

# Ticks for a log axis of N: powers of two inside the range.
function log2_ticks(Ns)
    lo, hi = extrema(Ns)
    t = [2^k for k in 0:12 if lo <= 2^k <= hi * 1.02]
    length(t) < 2 && (t = sort(unique(Int.(collect(Ns)))))
    return (t, string.(t))
end

# Line plus marker, the legend entry of one noise model.
noise_legend_entry(color, marker) = [LineElement(color = color, linewidth = 1.2),
                                     MarkerElement(color = color, marker = marker, markersize = 4.5)]

# Show the axis label only on the outer panels of a grid of panels.
function outer_labels!(ax, row, col, nrows)
    col == 1 || (ax.ylabelvisible = false)
    row == nrows || (ax.xlabelvisible = false)
    return ax
end

# Save at the final printed size: 1 unit = 1 pt in the PDF.
function save_paper_figure(fig::Figure, save_path::Union{Nothing,AbstractString})
    save_path === nothing && return
    mkpath(dirname(save_path))
    save(save_path, fig; px_per_unit = 3)
    pdf_path = splitext(save_path)[1] * ".pdf"
    save(pdf_path, fig; pt_per_unit = 1)
    println("wrote ", save_path, " and ", pdf_path)
end
