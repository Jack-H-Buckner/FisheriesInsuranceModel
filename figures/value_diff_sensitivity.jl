#####################################################################
### Welfare gain from insurance across five sensitivity sweeps, one
### panel each: (a) life history (typical mortality rate m̄), (b) the
### frequency of high mortality events q, (c) the limit reference point
### b_limit of the harvest control rule; (d) the life history sweep again,
### comparing the gain from insurance without disaster relief (insured vs
### uninsured) and with it (insured + relief vs uninsured + relief);
### (e) the severity of high mortality events (fraction surviving), and
### (f) their persistence (probability of staying in the high state).
###
### Each panel: % change in certainty equivalent consumption, insured vs
### uninsured (no relief unless stated), with and without risk aversion. The line is the
### gain at savings headroom h = savings - s̄ = H_MID; the band spans the
### gains at every computed headroom between the bounds in H_BAND.
###
### Reads results/V2/value_diffs/<analysis>.csv from src/run_value_diffs_V2.jl
### (bash runs/value_diffs_sensitivity.sh writes all ten).
###
### Usage (from anywhere):  julia figures/value_diff_sensitivity.jl
### Output: figures/outputs/value_diff_sensitivity.{pdf,png} (PNG at 600 dpi)
#####################################################################

#####################################################################
###  SETTINGS: edit this block
#####################################################################

const CONTRAST = ("ins_norel", "noins_norel") # (arm, reference)
# panel (d): (contrast, line style, legend label)
const RELIEF_CONTRASTS = [
    (CONTRAST,               :solid, "no relief"),
    (("ins_rel", "noins_rel"), :dash,  "with relief"),
]
const H_MID    = 1.0           # headroom of the line
const H_BAND   = (0.25, 3.5)   # the band spans the gains at every computed headroom in this range

# typical (base line) mortality rate m̄ of each life history, copied from parameters/V2/<lh>.jl
const LH_MBAR  = Dict("RA_long" => 0.11, "RA_intermidiate" => 0.2, "RA_short" => 0.4)
const LH_LABEL = Dict("RA_long" => "long", "RA_intermidiate" => "intermediate", "RA_short" => "short")

# One entry per panel (left to right).
#   ra, no_ra -> analysis names (results/V2/value_diffs/<name>.csv)
#   x         -> row -> x value
#   lh        -> only rows of this life history (nothing: all)
#   baseline  -> x of the shared baseline scenario (RA_intermidiate, q = 0.025, b_limit = 0.2,
#                low_survival = 0.333, P(stay high) = 0.5)
#   contrasts -> (contrast, line style, label) of each line per series
const PANELS = [
    (title = "(a) Life history", xlabel = "typical mortality rate m̄",
     ra = "variable_strike", no_ra = "variable_strike_no_RA",
     x = r -> LH_MBAR[r.lh], lh = nothing, baseline = 0.2, contrasts = [(CONTRAST, :solid, "")]),
    (title = "(b) Event frequency", xlabel = "probability of a high mortality event q",
     ra = "mortality_prob_RA", no_ra = "mortality_prob_no_RA",
     x = r -> parse(Float64, r.q), lh = "RA_intermidiate", baseline = 0.025, contrasts = [(CONTRAST, :solid, "")]),
    (title = "(c) Limit reference point", xlabel = "limit reference point b_limit",
     ra = "limit_ref_RA", no_ra = "limit_ref_no_RA",
     x = r -> parse(Float64, r.q), lh = "RA_intermidiate", baseline = 0.2, contrasts = [(CONTRAST, :solid, "")]),
    (title = "(d) Insurance with disaster relief", xlabel = "typical mortality rate m̄",
     ra = "variable_strike", no_ra = "variable_strike_no_RA",
     x = r -> LH_MBAR[r.lh], lh = nothing, baseline = 0.2, contrasts = RELIEF_CONTRASTS),
    (title = "(e) Event severity", xlabel = "fraction surviving a high mortality event",
     ra = "mortality_severity_RA", no_ra = "mortality_severity_no_RA",
     x = r -> parse(Float64, r.q), lh = "RA_intermidiate", baseline = 0.333, contrasts = [(CONTRAST, :solid, "")]),
    (title = "(f) Event persistence", xlabel = "probability a high mortality event persists",
     ra = "mortality_persistence_RA", no_ra = "mortality_persistence_no_RA",
     x = r -> parse(Float64, r.q), lh = "RA_intermidiate", baseline = 0.5, contrasts = [(CONTRAST, :solid, "")]),
]

const SERIES = [ # (field of PANELS, legend label, colour)
    (:ra,    "risk averse",        :steelblue),
    (:no_ra, "no risk aversion",   :darkorange),
]

#####################################################################
###  Code
#####################################################################
using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using Plots, Printf
const ROOT = joinpath(@__DIR__, "..")
const VD_DIR = joinpath(ROOT, "results", "V2", "value_diffs")

# Minimal CSV reader (no CSV dependency): rows as NamedTuples of strings, keyed by the header,
# so CSVs written before or after a column was added both read.
function read_value_diffs(analysis)
    path = joinpath(VD_DIR, "$analysis.csv")
    isfile(path) || error("no value diffs at $path: run `bash runs/value_diffs_sensitivity.sh`")
    lines = filter(!isempty, readlines(path))
    hdr = Tuple(Symbol.(split(lines[1], ",")))
    return [NamedTuple{hdr}(Tuple(String.(split(l, ",")))) for l in lines[2:end]]
end

"""
    series(panel, analysis, contrast) -> (x, g_mid, g_lo, g_hi, oog)

Gain (%) of contrast = (arm, reference) per x value, sorted by x: at H_MID, and the
min/max over the headrooms in H_BAND.
"""
function series(panel, analysis, contrast)
    rows = filter(r -> (r.arm, r.reference) == contrast &&
                       (panel.lh === nothing || r.lh == panel.lh), read_value_diffs(analysis))
    isempty(rows) && error("$analysis: no rows for contrast $(contrast)")
    xs = sort(unique(panel.x.(rows)))
    gain(x, h) = begin
        m = [r for r in rows if panel.x(r) == x && parse(Float64, r.headroom) == h]
        length(m) == 1 || error("$analysis: expected one row at x = $x, h = $h, found $(length(m))")
        parse(Float64, m[1].pct_gain)
    end
    oog(x) = parse(Float64, first(r for r in rows if panel.x(r) == x).frac_out_of_grid)
    g_mid = [gain(x, H_MID) for x in xs]
    # every headroom in [H_BAND...]: the gain is not monotone in headroom without risk aversion
    hs    = sort(unique(h for h in parse.(Float64, getfield.(rows, :headroom)) if H_BAND[1] <= h <= H_BAND[2]))
    all(in(hs), H_BAND) || error("$analysis: headrooms $(H_BAND) not all computed (have $hs)")
    g_b   = [[gain(x, h) for h in hs] for x in xs]
    return (x = xs, g_mid = g_mid, g_lo = minimum.(g_b), g_hi = maximum.(g_b), oog = oog.(xs))
end

# per panel: (series, (contrast, line style, label), data) per line
data = [[(s, c, series(pn, getfield(pn, s[1]), c[1])) for s in SERIES for c in pn.contrasts] for pn in PANELS]

# diagnostics
println(rpad("analysis", 24), rpad("contrast", 24), lpad("x", 8), lpad("gain h=$(H_MID)", 12), lpad("band lo", 10), lpad("band hi", 10), lpad("out of grid", 13))
printed = Set()
for (pn, ser) in zip(PANELS, data), (s, c, d) in ser
    a = getfield(pn, s[1])
    (a, c[1]) in printed ? continue : push!(printed, (a, c[1])) # panel (d) repeats (a)'s no-relief lines
    for i in eachindex(d.x)
        @printf("%-24s%-24s%8.3g%11.2f%%%9.2f%%%9.2f%%%12.1f%%\n", a, join(c[1], " - "), d.x[i], d.g_mid[i], d.g_lo[i], d.g_hi[i], 100d.oog[i])
        d.oog[i] > 0.05 && @warn "$a x = $(d.x[i]): $(round(100d.oog[i], digits = 1))% of stationary states outside the stock grid"
    end
end
# the baseline is the same problem in every panel: the gains should agree up to solve noise
println("\nbaseline (RA_intermidiate, q = 0.025, b_limit = 0.2, low_survival = 0.333, P(stay high) = 0.5), gain at h = $(H_MID):")
for s in SERIES
    vals = [d.g_mid[findfirst(==(pn.baseline), d.x)] for (pn, ser) in zip(PANELS, data) for (s2, c, d) in ser if s2 == s && c[1] == CONTRAST]
    println("  ", rpad(s[2], 18), join([@sprintf("%-28s %.2f%%", getfield(pn, s[1]), v) for (pn, v) in zip(PANELS, vals)], "  "))
end

# shared y axis
allg = vcat([[d.g_lo; d.g_hi; d.g_mid] for ser in data for (_, _, d) in ser]...)
lo, hi = min(0.0, minimum(allg)), maximum(allg)
pad = 0.05 * (hi - lo)
ylims_shared = (lo - pad, hi + pad)

panels = map(enumerate(zip(PANELS, data))) do (k, (pn, ser))
    xs = vcat([d.x for (_, _, d) in ser]...)
    xpad = 0.08 * (maximum(xs) - minimum(xs))
    plt = plot(; title = pn.title, xlabel = pn.xlabel, ylabel = isodd(k) ? "welfare gain from insurance (%)" : "",
               ylims = ylims_shared, xlims = (minimum(xs) - xpad, maximum(xs) + xpad), legend = k == 1 || length(pn.contrasts) > 1 ? :topleft : false, titlefontsize = 13,
               guidefontsize = 11, tickfontsize = 9, legendfontsize = 9, grid = false,
               left_margin = 8Plots.mm, bottom_margin = 8Plots.mm)
    hline!(plt, [0.0]; color = :grey, lw = 0.8, label = "")
    vline!(plt, [pn.baseline]; color = :grey, ls = :dash, lw = 0.8, label = "")
    for (s, c, d) in ser
        plot!(plt, d.x, d.g_mid; ribbon = (d.g_mid .- d.g_lo, d.g_hi .- d.g_mid), fillalpha = 0.2,
              color = s[3], ls = c[2], lw = 2, marker = :circle, ms = 4, markerstrokewidth = 0,
              label = isempty(c[3]) ? s[2] : "$(s[2]), $(c[3])")
    end
    if pn.lh === nothing # label the life histories
        for (lh, m) in LH_MBAR
            annotate!(plt, m, ylims_shared[1] + 0.04 * (ylims_shared[2] - ylims_shared[1]),
                      text(LH_LABEL[lh], 8, :grey, :center))
        end
    end
    plt
end
fig = plot(panels...; layout = (3, 2), size = (1100, 1300))

const PNG_DPI = 600
function save_figure(plt, stem)
    savefig(plt, stem * ".pdf")
    savefig(plot(plt, dpi = PNG_DPI), stem * ".png")
end
outdir = joinpath(ROOT, "figures", "outputs"); mkpath(outdir)
save_figure(fig, joinpath(outdir, "value_diff_sensitivity"))
println("\nwrote $(joinpath(outdir, "value_diff_sensitivity")).{pdf,png}")
