#####################################################################
### Policy functions of the spline_RA solves (runs/spline_order.sh): the
### optimal consumption κ and insurance premium spending η of the solve
### with a linear and with a cubic B-spline value function, overlaid.
### Companion of figures/spline_comparison.jl (the value functions).
###
### One figure per action, laid out as the value function figure:
###   Top row:    action vs stock biomass, one column per savings level.
###   Bottom row: action vs savings, one column per reference stock level.
### Solvent firm, mortality state IM, Δ log stock = DLOGB.
###
### The policy in sol.jld2 (`Pfun`) is the optimal action at each grid
### node, interpolated piecewise constant (ValueFunctionIterations'
### default order_policy = BSpline(Constant()); run_scenario.jl does not
### change it). So this plots the node values (markers; the lines only
### guide the eye), and each panel's fixed savings / stock is snapped to
### the nearest grid node; the titles give the node actually used.
###
### Usage (from anywhere):  julia figures/spline_policy_comparison.jl [analysis]   (default spline_RA)
### Also a heat map of each action over the whole stock x savings grid:
### linear, cubic and cubic - linear (policy_heatmap_spline_comparison).
### Output: results/V2/<analysis>/policy_<consumption|premium|heatmap>_spline_comparison.{pdf,png}
#####################################################################

#####################################################################
###  SETTINGS: edit this block
#####################################################################
const ANALYSIS  = isempty(ARGS) ? "spline_RA" : ARGS[1]
const LH        = "RA_intermidiate"
const CASE      = "ins_norel"
const ORDERS    = [("linear", "linear spline", :darkorange, :solid, :circle),
                   ("cubic",  "cubic spline",  :steelblue,  :dash,  :utriangle)]
const SAVINGS   = [-1.75, -1.0, 1.5]   # top row columns (snapped to the nearest savings node)
const STOCKS    = [(0.2, "b_limit"), (0.4, "b_target"), (1.0, "b0")] # bottom row (snapped to the nearest stock node)
const ACTIONS   = [(1, "consumption", "consumption κ"), (2, "premium", "premium spending η")] # (index in Pfun, file tag, label)
const IM        = 0      # mortality state: 0 typical, 1 high
const DLOGB     = 0.0    # Δ log stock (snapped to the nearest node)

#####################################################################
###  Code
#####################################################################
using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using Plots, Printf
const ROOT = normpath(joinpath(@__DIR__, ".."))
include(joinpath(ROOT, "src", "model.jl"))          # the types in sol.jld2
include(joinpath(ROOT, "src", "value_diffs_V2.jl")) # load_value_function, solvent_disc

analysis = ANALYSIS; analysis_args = [ORDERS[1][1]] # p as run_scenario.jl built it (s̄)
include(joinpath(ROOT, "parameters", "V2", "$LH.jl"))

solve_dir(order) = joinpath(ROOT, "results", "V2", ANALYSIS, "$(LH)_$(CASE)_q$(order)")
sols = [ValueFunctionIterations.JLD2.load(joinpath(solve_dir(o[1]), "sol.jld2")) for o in ORDERS]
Vs = [s["Vfun"] for s in sols]
Ps = [s["Pfun"] for s in sols]

disc = solvent_disc(Vs[1]; IM = IM)
hgrid, bgrid, dgrid = Vs[1].Bslines[disc].grid # log headroom, log stock, Δ log stock
all(V -> V.Bslines[disc].grid == (hgrid, bgrid, dgrid), Vs) || error("the solves have different grids")

nearest(g, x) = g[argmin(abs.(collect(g) .- x))]
d0 = nearest(dgrid, DLOGB)
h_cols = [nearest(hgrid, log(s - p.s̄)) for s in SAVINGS]
b_cols = [nearest(bgrid, log(b)) for (b, _) in STOCKS]
for (s, h) in zip(SAVINGS, h_cols); @printf("savings %5.2f -> node %.3f\n", s, p.s̄ + exp(h)); end
for ((b, _), lb) in zip(STOCKS, b_cols); @printf("stock %4.2f -> node %.3f\n", b, exp(lb)); end
d0 == DLOGB || @printf("Δ log stock %.2f -> node %.3f\n", DLOGB, d0)

action(P, a, h, lb) = P([disc, h, lb, d0])[a]

function panel(x, ys; title, xlabel, ylims, ylabel, legend)
    plt = plot(; title, xlabel, ylabel, ylims, legend, titlefontsize = 12, guidefontsize = 10,
               tickfontsize = 8, legendfontsize = 9, grid = false, left_margin = 6Plots.mm,
               bottom_margin = 6Plots.mm)
    for ((_, lab, col, ls, mk), y) in zip(ORDERS, ys)
        plot!(plt, x, y; color = col, ls = ls, lw = 1.5, marker = mk, ms = 4,
              markerstrokewidth = 0, label = lab)
    end
    plt
end
yr(cs) = (v = vcat(vcat(cs...)...); lo = minimum(v); hi = maximum(v); pad = max(0.05(hi - lo), 1e-3);
          (lo - pad, hi + pad))

for (a, tag, lab) in ACTIONS
    curves_b = [[[action(P, a, h, lb) for lb in bgrid] for P in Ps] for h in h_cols]
    curves_s = [[[action(P, a, h, lb) for h in hgrid] for P in Ps] for lb in b_cols]
    ylim_b, ylim_s = yr(curves_b), yr(curves_s)

    top = [panel(exp.(bgrid), curves_b[k]; title = @sprintf("savings = %.2f", p.s̄ + exp(h)),
                 xlabel = "stock biomass", ylims = ylim_b, ylabel = k == 1 ? lab : "",
                 legend = k == 1 ? :topleft : false) for (k, h) in enumerate(h_cols)]
    bot = [panel(p.s̄ .+ exp.(hgrid), curves_s[k]; title = @sprintf("stock = %.2f (%s)", exp(lb), STOCKS[k][2]),
                 xlabel = "savings", ylims = ylim_s, ylabel = k == 1 ? lab : "",
                 legend = false) for (k, lb) in enumerate(b_cols)]
    fig = plot(top..., bot...; layout = (2, 3), size = (1400, 850),
               plot_title = "$ANALYSIS policy, $lab: $(LH) $(CASE), $(IM == 0 ? "typical" : "high") mortality, Δ log stock = $(round(d0, digits = 2))",
               plot_titlefontsize = 13)

    println("\n$lab: max |cubic - linear| at the grid nodes")
    for (k, h) in enumerate(h_cols)
        d = curves_b[k][2] .- curves_b[k][1]; i = argmax(abs.(d))
        @printf("  savings %5.2f: %.4f at stock %.3f\n", p.s̄ + exp(h), abs(d[i]), exp(bgrid[i]))
    end
    for (k, lb) in enumerate(b_cols)
        d = curves_s[k][2] .- curves_s[k][1]; i = argmax(abs.(d))
        @printf("  stock %5.3f:   %.4f at savings %.3f\n", exp(lb), abs(d[i]), p.s̄ + exp(hgrid[i]))
    end

    stem = joinpath(ROOT, "results", "V2", ANALYSIS, "policy_$(tag)_spline_comparison")
    savefig(fig, stem * ".pdf")
    savefig(plot(fig, dpi = 600), stem * ".png")
    println("wrote $stem.{pdf,png}")
end

#####################################################################
### Heat maps: each action over the whole stock x savings grid (node
### values), one row per action; columns linear, cubic (one colour
### scale per row) and cubic - linear (symmetric diverging scale).
#####################################################################
# both grids are uniform in logs, so the axes are log scaled: stock and headroom = savings - s̄
b_nodes, h_nodes = exp.(bgrid), exp.(hgrid)
hm_panels = Any[]
for (r, (a, _, lab)) in enumerate(ACTIONS)
    M = [[action(P, a, h, lb) for h in hgrid, lb in bgrid] for P in Ps] # savings x stock
    clim = (min(minimum.(M)...), max(maximum.(M)...))
    D = M[2] .- M[1]
    dmax = max(maximum(abs.(D)), 1e-6)
    common = (xlabel = "stock biomass", ylabel = "savings - s̄ (s̄ = $(p.s̄))", xscale = :log10, yscale = :log10,
              titlefontsize = 11, guidefontsize = 9,
              tickfontsize = 7, left_margin = 5Plots.mm, bottom_margin = 5Plots.mm)
    for (k, o) in enumerate(ORDERS)
        push!(hm_panels, heatmap(b_nodes, h_nodes, M[k]; title = "$lab, $(o[2])", color = :viridis,
                                 clims = clim, common...))
    end
    push!(hm_panels, heatmap(b_nodes, h_nodes, D; title = "$lab, cubic - linear", color = :RdBu,
                             clims = (-dmax, dmax), common...))
    @printf("%s: nodes where |cubic - linear| > 5%% of the range: %.0f%%\n", lab,
            100 * count(abs.(D) .> 0.05 * (clim[2] - clim[1])) / length(D))
end
hm = plot(hm_panels...; layout = (length(ACTIONS), 3), size = (1500, 420 * length(ACTIONS)),
          plot_title = "$ANALYSIS policy at the grid nodes: $(LH) $(CASE), $(IM == 0 ? "typical" : "high") mortality, Δ log stock = $(round(d0, digits = 2))",
          plot_titlefontsize = 12)
stem = joinpath(ROOT, "results", "V2", ANALYSIS, "policy_heatmap_spline_comparison")
savefig(hm, stem * ".pdf")
savefig(plot(hm, dpi = 600), stem * ".png")
println("wrote $stem.{pdf,png}")
