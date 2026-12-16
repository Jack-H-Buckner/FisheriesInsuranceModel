#####################################################################
### Value function of the spline_RA solves (runs/spline_order.sh): the
### linear and cubic B-spline interpolations overlaid.
###
### Top row:    value vs stock biomass, one column per savings level.
### Bottom row: value vs savings, one column per reference stock level.
### Solvent firm, mortality state IM, Δ log stock = DLOGB. Thin grey
### ticks mark the solve's grid nodes on the x variable, where both
### splines pass through the solved values; any over/undershoot of the
### cubic spline is between them. A dotted line marks the value of
### bankruptcy (the floor a solvent firm's value cannot fall below)
### when it lies within the plotted range.
###
### Usage (from anywhere):  julia figures/spline_comparison.jl [analysis]   (default spline_RA)
### Output: results/V2/<analysis>/value_function_spline_comparison.{pdf,png} (PNG at 600 dpi)
#####################################################################

#####################################################################
###  SETTINGS: edit this block
#####################################################################
const ANALYSIS  = isempty(ARGS) ? "spline_RA" : ARGS[1]
const LH        = "RA_intermidiate"
const CASE      = "ins_norel"
const ORDERS    = [("linear", "linear spline", :darkorange, :solid),
                   ("cubic",  "cubic spline",  :steelblue,  :dash)]
const SAVINGS   = [-1.75, -1.0, 1.5]   # top row columns (savings; s̄ = -2, so headroom 0.25, 1, 3.5)
const STOCKS    = [(0.2, "b_limit"), (0.4, "b_target"), (1.0, "b0")] # bottom row columns (biomass)
const IM        = 0      # mortality state: 0 typical, 1 high
const DLOGB     = 0.0    # Δ log stock
const NPTS      = 600    # evaluation points per curve

#####################################################################
###  Code
#####################################################################
using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using Plots, Printf
const ROOT = normpath(joinpath(@__DIR__, ".."))
include(joinpath(ROOT, "src", "model.jl"))          # utility, the types in sol.jld2
include(joinpath(ROOT, "src", "value_diffs_V2.jl")) # load_value_function, solvent_disc

# parameters as run_scenario.jl built them (the spline order does not change p)
analysis = ANALYSIS; analysis_args = [ORDERS[1][1]]
include(joinpath(ROOT, "parameters", "V2", "$LH.jl"))

solve_dir(order) = joinpath(ROOT, "results", "V2", ANALYSIS, "$(LH)_$(CASE)_q$(order)")
Vs = [load_value_function(joinpath(solve_dir(o[1]), "sol.jld2")) for o in ORDERS]

disc = solvent_disc(Vs[1]; IM = IM)
hgrid, bgrid, _ = Vs[1].Bslines[disc].grid # log headroom, log stock, Δ log stock
all(V -> V.Bslines[disc].grid[1:2] == (hgrid, bgrid), Vs) || @warn "the solves have different grids"
value(V, s, b) = V([disc, log(s - p.s̄), log(b), DLOGB])
V_bankrupt = utility(p.κ_bankrupt, 2.0, p.κ_bankrupt, p.γ) / (1 - p.δ)

b_eval = exp.(range(first(bgrid), last(bgrid), length = NPTS))
s_eval = p.s̄ .+ exp.(range(first(hgrid), last(hgrid), length = NPTS)) # dense where the value bends

curves_b = [[value.(Ref(V), s, b_eval) for V in Vs] for s in SAVINGS]
curves_s = [[value.(Ref(V), s_eval, b) for V in Vs] for (b, _) in STOCKS]

# one y range per row, so the columns compare
yr(cs) = (lo = minimum(minimum.(vcat(cs...))); hi = maximum(maximum.(vcat(cs...)));
          pad = 0.05(hi - lo); (lo - pad, hi + pad))
ylim_b, ylim_s = yr(curves_b), yr(curves_s)

function panel(x, ys, nodes; title, xlabel, ylims, ylabel, legend)
    plt = plot(; title, xlabel, ylabel, ylims, legend, titlefontsize = 12, guidefontsize = 10,
               tickfontsize = 8, legendfontsize = 9, grid = false, left_margin = 6Plots.mm,
               bottom_margin = 6Plots.mm)
    tick = ylims[1] .+ [0, 0.03] .* (ylims[2] - ylims[1])
    for n in nodes
        plot!(plt, [n, n], tick; color = :grey, lw = 0.8, label = "")
    end
    # far below the curves in the risk averse runs (≈ -52): drawn only when it is in range
    ylims[1] <= V_bankrupt <= ylims[2] &&
        hline!(plt, [V_bankrupt]; color = :grey, ls = :dot, lw = 1, label = legend === false ? "" : "bankruptcy value")
    for ((_, lab, col, ls), y) in zip(ORDERS, ys)
        plot!(plt, x, y; color = col, ls = ls, lw = 2, label = lab)
    end
    plt
end

top = [panel(b_eval, curves_b[k], exp.(bgrid); title = @sprintf("savings = %.2f", s),
             xlabel = "stock biomass", ylims = ylim_b, ylabel = k == 1 ? "value" : "",
             legend = k == 1 ? :bottomright : false) for (k, s) in enumerate(SAVINGS)]
bot = [panel(s_eval, curves_s[k], p.s̄ .+ exp.(hgrid); title = "stock = $b ($name)",
             xlabel = "savings", ylims = ylim_s, ylabel = k == 1 ? "value" : "",
             legend = false) for (k, (b, name)) in enumerate(STOCKS)]
fig = plot(top..., bot...; layout = (2, 3), size = (1400, 850),
           plot_title = "$ANALYSIS: $(LH) $(CASE), $(IM == 0 ? "typical" : "high") mortality, Δ log stock = $(DLOGB)",
           plot_titlefontsize = 13)

# largest gap between the splines, as a quick summary
for (k, s) in enumerate(SAVINGS)
    d = curves_b[k][2] .- curves_b[k][1]; i = argmax(abs.(d))
    @printf("savings %5.2f: max |cubic - linear| = %.3f at stock %.3f\n", s, abs(d[i]), b_eval[i])
end
for (k, (b, _)) in enumerate(STOCKS)
    d = curves_s[k][2] .- curves_s[k][1]; i = argmax(abs.(d))
    @printf("stock %4.2f:    max |cubic - linear| = %.3f at savings %.3f\n", b, abs(d[i]), s_eval[i])
end

stem = joinpath(ROOT, "results", "V2", ANALYSIS, "value_function_spline_comparison")
savefig(fig, stem * ".pdf")
savefig(plot(fig, dpi = 600), stem * ".png")
println("wrote $stem.{pdf,png}")
