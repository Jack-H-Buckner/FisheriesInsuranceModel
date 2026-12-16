#####################################################################
### Figure: profit-maximizing harvest, effort and profit as a function of
### stock biomass, subject to the harvest control rule
### (fisher_response in src/harvest_effort_model.jl).
### Columns: harvest, effort, profit. Rows: short, intermediate and long
### life history, using each parameter set's price, natural mortality and
### control rule. Lines are different values of the cost of effort μ_Ce, the same
### values in every row. For each cost the price μ_P is recalibrated
### (calibrate_price) so that average fishing income stays at y_target.
### Output: figures/outputs/harvest_effort_calibrated.png
#####################################################################

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using ComponentArrays, Distributions, StatsBase, Plots
include(joinpath(@__DIR__, "../src/population_model.jl"))

cases  = ["Short" => "RA_short", "Intermediate" => "RA_intermidiate", "Long" => "RA_long"]
costs  = [0.0, 4.0, 8.0, 12.0, 18.0, 24.0]         # cost per unit effort, μ_Ce
b_grid = range(0.0, 1.5, length = 200)

plots = []
for (r, (label, file)) in enumerate(cases)
    include(joinpath(@__DIR__, "../parameters/$file.jl"))   # defines `p`
    ctrl = (b_limit = p.b_limit, b_target = p.b_target, f_target = p.f_target)

    h_plt = plot(ylabel = "$label\nHarvest h", legend = false)
    f_plt = plot(ylabel = "Effort f",          legend = false)
    π_plt = plot(ylabel = "Profit",            legend = r == 1 ? :topleft : false)
    for c in costs
        q = copy(p); q.μ_Ce = c
        q = calibrate_price(q; target = y_target)
        println(label, ": μ_Ce = ", c, " -> price ", round(q.μ_P, digits = 2))
        res = [fisher_response(q.μ_P, c, p.m̄, b; ctrl...) for b in b_grid]
        plot!(h_plt, b_grid, [x.harvest for x in res])
        plot!(f_plt, b_grid, [x.effort  for x in res])
        plot!(π_plt, b_grid, [x.profit  for x in res], label = "μ_Ce = $c, price = $(round(q.μ_P, digits = 1))")
    end
    for pl in (h_plt, f_plt, π_plt)
        r == 3 && plot!(pl, xlabel = "Biomass b")
    end
    append!(plots, [h_plt, f_plt, π_plt])
end

plot(plots...; layout = (3, 3), size = (1200, 900), margin = 5Plots.mm, linewidth = 2)

mkpath(joinpath(@__DIR__, "outputs"))
savefig(joinpath(@__DIR__, "outputs", "harvest_effort_calibrated.png"))
