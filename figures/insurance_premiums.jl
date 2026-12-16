#####################################################################
### Figure: insurance premiums and loadings as a function of the stock
### state, for each of the three life histories (short, intermediate, long).
###
### Builds the interpolation object from `iterpolate_losses`
### (src/insurnace_contracts.jl), then plots it at the grid
### points and over a fine grid of stock states. Premium = 1 + c_v + c_k; the loading is the premium
### above the expected claims (normalised to 1), c_v + c_k.
### Premium = (1 + c_v + c_k) x E[losses]; loading = premium / E[losses] - 1.
### Outputs (expected losses, premium, loading for each mortality state), one per life history:
###   figures/outputs/insurance_premiums_grid_<life history>.png    values at the grid points
###   figures/outputs/insurance_premiums_smooth_<life history>.png  smooth interpolation
### and one figure with the loading in baseline mortality, a panel per life history:
###   figures/outputs/insurance_loading_baseline.png
#####################################################################

using Pkg, Random, Serialization
Pkg.activate(joinpath(@__DIR__, ".."))
using Distributions, Statistics, StatsBase, Roots, Plots
using Interpolations

include(joinpath(@__DIR__, "../src/model.jl"))      # also includes insurnace_contracts.jl
include(joinpath(@__DIR__, "../src/insurer_capital_model.jl"))
include(joinpath(@__DIR__, "../parameters/V2/insurer_capital_model.jl"))  # n, Q_base, CV, α, τ, K, c_v

# Analysis (parameters/V2/analyses/<analysis>.jl): variable strike, strike = ξ * current biomass, ξ = 0.75
analysis = "variable_strike"

# Life histories: (label, parameter file) -- each file defines `p`
life_histories = (("short",        "RA_short"),
                  ("intermediate", "RA_intermidiate"),
                  ("long",         "RA_long"))

# State grid: (log stock, change in log stock, mortality state)
bt_grid = range(log(0.05), log(1.0); length = 25)
Δb_grid = range(-0.8, 0.5; length = 17)   # -0.8 covers the short life history's largest decline, -(m̄ + f_target) = -0.79
mt_grid = 1.0:1.0:2.0     # 1 = baseline mortality, 2 = high mortality event

mortality = ((1.0, "Baseline mortality"), (2.0, "High mortality event"))

b_grid_plot  = exp.(bt_grid);               Δb_grid_plot  = collect(Δb_grid)
b_smooth     = range(0.05, 1.0; length = 150); Δb_smooth   = range(-0.8, 0.5; length = 130)

# Loading per unit of expected losses, premium / E[losses] - 1 = c_v + c_k.
# Left blank (NaN) where E[losses] is ~0 and the ratio is meaningless.
El_min = 1e-3
unit_loading(η, El) = [e > El_min ? p / e - 1 : NaN for (p, e) in zip(η, El)]

evaluate(f, b, Δb) = [m => [f(log(bi), Δbj, m) for Δbj in Δb, bi in b] for (m, _) in mortality]
rng(vals) = extrema(filter(!isnan, vcat([vec(P) for (_, P) in vals]...)))

"""
    compute_life_history(file) -> NamedTuple

Build the premium and expected loss interpolation objects for the parameter set in
`parameters/V2/<file>.jl` and evaluate them on the grid nodes and on a fine grid.
"""
function compute_life_history(file)
    include(joinpath(@__DIR__, "../parameters/V2", file * ".jl"))   # defines `p`
    pars = add_insurer_parameters(p, insurer_pars)
    strike = make_strike(strike_type)   # set by the analysis file
    Random.seed!(1234)
    X, Xmc = init_ranom_variables(pars)

    # Premium (unit premium x expected losses) and expected losses on the grid, both
    # from premium_per_coverage (src/insurnace_contracts.jl).
    @time interp = iterpolate_premiums(bt_grid, Δb_grid, mt_grid, X, pars, index, strike)

    El_grid = zeros(length(bt_grid), length(Δb_grid), length(mt_grid))
    for (i, j, k) in Iterators.product(eachindex(bt_grid), eachindex(Δb_grid), eachindex(mt_grid))
        s = [bt_grid[i], Δb_grid[j], mt_grid[k]]
        El_grid[i, j, k] = premium_per_coverage(s, X, pars, index, strike)[2]
    end
    interp_El = extrapolate(Interpolations.scale(interpolate(El_grid, BSpline(Cubic(Line(OnGrid())))),
                                                 bt_grid, Δb_grid, mt_grid), Flat())

    # Evaluate on (a) the grid nodes, where the cubic interpolation passes through the
    # computed values, and (b) a fine grid.
    grid   = (b = b_grid_plot, Δb = Δb_grid_plot,
              El = evaluate(interp_El, b_grid_plot, Δb_grid_plot),
              η  = evaluate(interp,    b_grid_plot, Δb_grid_plot))
    smooth = (b = b_smooth, Δb = Δb_smooth,
              El = evaluate(interp_El, b_smooth, Δb_smooth),
              η  = evaluate(interp,    b_smooth, Δb_smooth))
    return (grid = grid, smooth = smooth)
end

"""
    panel_figure(d, ranges) -> Plot

3 x 2 heatmaps: expected losses, total premium and loading per unit of expected losses (rows) for each
mortality state (columns), using the values in `d`. `ranges` = (El, premium, loading)
colour ranges, common to the grid and smooth figures of one life history.
"""
function panel_figure(d, ranges)
    rows = ((d.El, "Expected losses\nΔ log stock", ranges.El,   "E[losses]", identity),
            (d.η,  "Premium\nΔ log stock",          ranges.prem, "Premium",    identity),
            (d.η,  "Loading\nΔ log stock",          ranges.load, "Loading",    nothing))
    plots = []
    for (r, (vals, ylab, clim, cbar, tf)) in enumerate(rows), (c, (m, label)) in enumerate(mortality)
        P = tf === nothing ? unit_loading(Dict(d.η)[m], Dict(d.El)[m]) : tf(Dict(vals)[m])
        push!(plots, heatmap(d.b, d.Δb, P; clims = clim, c = :viridis,
            title  = r == 1 ? label : "",
            ylabel = c == 1 ? ylab : "",
            xlabel = r == 3 ? "Stock (biomass)" : "",
            colorbar_title = cbar))
    end
    # plots were pushed row by row
    return plot(plots...; layout = (3, 2), size = (900, 900), margin = 4Plots.mm)
end

mkpath(joinpath(@__DIR__, "outputs"))
results = Dict{String,Any}()

# Computed results (premium and expected loss on the grid and the fine grid) are saved to
# `results_file` so the figures can be redrawn without the ~15 minute computation. A saved
# result is reused only if it was made with the same analysis and state grid; set
# RECOMPUTE=1 in the environment to force a recompute.
results_file = joinpath(@__DIR__, "outputs", "insurance_premiums_results.jls")
settings = (analysis = analysis, bt_grid = collect(bt_grid), Δb_grid = collect(Δb_grid),
            mt_grid = collect(mt_grid), b_smooth = collect(b_smooth), Δb_smooth = collect(Δb_smooth))
saved = Dict{String,Any}()
if isfile(results_file) && get(ENV, "RECOMPUTE", "0") != "1"
    s = Serialization.deserialize(results_file)
    if s.settings == settings
        saved = s.results
        println("Reusing saved results from $results_file")
    else
        println("Saved results were made with different settings; recomputing")
    end
end

for (name, file) in life_histories
    res = haskey(saved, name) ? saved[name] : compute_life_history(file)
    results[name] = res
    Serialization.serialize(results_file, (settings = settings, results = results))
    g = res.grid
    ranges = (El   = rng(g.El), prem = rng(g.η),
              load = rng([m => unit_loading(Dict(g.η)[m], Dict(g.El)[m]) for (m, _) in mortality]))
    panel_figure(res.grid,   ranges); savefig(joinpath(@__DIR__, "outputs", "insurance_premiums_grid_$name.png"))
    panel_figure(res.smooth, ranges); savefig(joinpath(@__DIR__, "outputs", "insurance_premiums_smooth_$name.png"))
end

# One figure: loading in baseline mortality, a panel per life history, on a common
# colour scale so the life histories can be compared.
# The largest plausible one-period decline in a stock is set by mortality and fishing alone, so
# the stock multiplies by at most exp(-(m̄ + f_target)): Δ log stock is trimmed to
# [-(m̄ + f_target), ∞) for each life history (percentage change (exp(-(m̄ + f_target)) - 1) × 100%).
Δb_min = Dict{String,Float64}()
for (name, file) in life_histories
    include(joinpath(@__DIR__, "../parameters/V2", file * ".jl"))   # defines `p`
    Δb_min[name] = -(p.m̄ + p.f_target)
end

# Loading with the implausible declines (Δ log stock below Δb_min) blanked out.
function loading_baseline(d, name)
    L = unit_loading(Dict(d.η)[1.0], Dict(d.El)[1.0])
    L[d.Δb .< Δb_min[name], :] .= NaN
    return L
end
pct_change(Δb) = 100 .* (exp.(Δb) .- 1)

load_lims = extrema(filter(!isnan, vcat([vec(loading_baseline(results[name].grid, name)) for (name, _) in life_histories]...)))
for (which, file) in ((:smooth, "insurance_loading_baseline.png"), (:grid, "insurance_loading_baseline_grid.png"))
    # y axis: percentage change in stock, (exp(Δ log stock) - 1) × 100%
    panels = [heatmap(getproperty(results[name], which).b, pct_change(getproperty(results[name], which).Δb),
                      loading_baseline(getproperty(results[name], which), name);
                      clims = load_lims, c = :viridis, title = titlecase(name),
                      ylims = (pct_change(max(Δb_min[name], minimum(Δb_grid))), pct_change(maximum(Δb_grid))),
                      ylabel = i == 1 ? "Change in stock (%)" : "", xlabel = "Stock (biomass)",
                      colorbar = false)
              for (i, (name, _)) in enumerate(life_histories)]
    # The colorbar is its own narrow panel so the three heatmaps have the same width.
    cbar = heatmap([0.0, 1.0], [0.0, 1.0], [load_lims[1] load_lims[2]; load_lims[1] load_lims[2]];
                   clims = load_lims, c = :viridis, framestyle = :none, colorbar = true,
                   colorbar_title = "Loading", xlims = (5, 6), ylims = (5, 6), right_margin = 8Plots.mm)
    plot(panels..., cbar; layout = Plots.grid(1, 4; widths = (0.3, 0.3, 0.3, 0.1)), size = (1300, 450),
         margin = 4Plots.mm, bottom_margin = 8Plots.mm, left_margin = 8Plots.mm)
    savefig(joinpath(@__DIR__, "outputs", file))
end
