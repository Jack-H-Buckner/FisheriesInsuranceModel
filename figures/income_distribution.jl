#####################################################################
### Figure: distribution of fishing income and stock abundance for the
### intermediate life history with cost of effort μ_Ce = 0, 8, 16 and 24.
### For each cost the price is calibrated so average income equals 1
### (calibrate_price), then the same long simulation is used for the
### histograms, so the average income is 1 in both cases.
### Rows: income y, stock biomass. Columns: μ_Ce = 0, 8, 16, 24.
### Output: figures/outputs/income_distribution.png
#####################################################################

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using ComponentArrays, Distributions, StatsBase, Statistics, Plots
include(joinpath(@__DIR__, "../src/population_model.jl"))
include(joinpath(@__DIR__, "../parameters/RA_intermidiate.jl"))   # defines `p`

costs    = [0.0, 8.0, 16.0, 24.0]
n_burnin = 50
n_years  = 10_000      # long enough to resolve the tails
seed     = 1

sims = []
for c in costs
    q = copy(p); q.μ_Ce = c
    q = calibrate_price(q; T = n_years, burnin = n_burnin, seed = seed)
    states, m, f, h, y = simulate_trajectory(q, n_burnin + n_years; seed = seed)
    keep = (n_burnin+1):(n_burnin+n_years)
    push!(sims, (cost = c, price = q.μ_P, y = y[keep], b = exp.(states[1, keep .+ 1]), f = f[keep]))
end

# summary of the tails
println(rpad("μ_Ce", 6), rpad("price", 9), rpad("mean y", 9), rpad("sd y", 8), rpad("1% y", 8),
        rpad("5% y", 8), rpad("P(y<0.5)", 10), rpad("P(y<0)", 8), "mean b")
for s in sims
    println(rpad(s.cost, 6), rpad(round(s.price, digits = 2), 9), rpad(round(mean(s.y), digits = 3), 9),
            rpad(round(std(s.y), digits = 3), 8), rpad(round(quantile(s.y, 0.01), digits = 3), 8),
            rpad(round(quantile(s.y, 0.05), digits = 3), 8), rpad(round(mean(s.y .< 0.5), digits = 4), 10),
            rpad(round(mean(s.y .< 0), digits = 4), 8), round(mean(s.b), digits = 3))
end

# common bins per row so the columns can be compared
y_edges = range(min(minimum(minimum(s.y) for s in sims), 0.0), quantile(vcat([s.y for s in sims]...), 0.999); length = 61)
b_edges = range(0.0, quantile(vcat([s.b for s in sims]...), 0.999); length = 61)

plots = []
for s in sims
    push!(plots, histogram(s.y; bins = y_edges, normalize = :pdf, label = "", c = 1, linecolor = :white,
        title = "μ_Ce = $(s.cost),  price = $(round(s.price, digits = 1))",
        xlabel = "Fishing income y", ylabel = s === sims[1] ? "Density" : ""))
    vline!(plots[end], [mean(s.y)]; label = "", c = :black, lw = 2, ls = :dash)
end
for s in sims
    push!(plots, histogram(s.b; bins = b_edges, normalize = :pdf, label = "", c = 2, linecolor = :white,
        xlabel = "Stock biomass", ylabel = s === sims[1] ? "Density" : ""))
    vline!(plots[end], [mean(s.b)]; label = "", c = :black, lw = 2, ls = :dash)
end
plot(plots...; layout = (2, 4), size = (1600, 650), margin = 5Plots.mm)

mkpath(joinpath(@__DIR__, "outputs"))
savefig(joinpath(@__DIR__, "outputs", "income_distribution.png"))
