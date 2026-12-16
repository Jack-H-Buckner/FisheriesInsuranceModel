#####################################################################
### Figure: calibrated price as a function of the cost of effort.
### For each life history (short, intermediate, long) and each effort cost
### μ_Ce, `calibrate_price` finds the price μ_P at which average fishing
### income equals 1 (50 year burn in, 2000 years, common random numbers).
###   (a) calibrated price μ_P
###   (b) average fishing mortality at the calibrated price
### Output: figures/outputs/price_calibration.png
#####################################################################

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using ComponentArrays, Distributions, StatsBase, Plots
include(joinpath(@__DIR__, "../src/population_model.jl"))

cases = ["Short" => "RA_short", "Intermediate" => "RA_intermidiate", "Long" => "RA_long"]
cost_range = 0.0:0.5:12.0
n_burnin, n_years = 50, 2000   # (not `T`: the parameter files define a global T)

price_plt = plot(xlabel = "Cost of effort: μ_Ce", ylabel = "Calibrated price: μ_P",
                 title = "(a)", titlelocation = :left, legend = :topleft)
effort_plt = plot(xlabel = "Cost of effort: μ_Ce", ylabel = "Average fishing mortality",
                  title = "(b)", titlelocation = :left, legend = false)

for (label, file) in cases
    include(joinpath(@__DIR__, "../parameters/$file.jl"))   # defines `p`
    prices = Float64[]; efforts = Float64[]
    for c in cost_range
        q = copy(p); q.μ_Ce = c
        try
            q = calibrate_price(q; T = n_years, burnin = n_burnin)
            f = simulate_trajectory(q, n_burnin + n_years; seed = 1)[3]
            push!(prices, q.μ_P); push!(efforts, mean(f[(n_burnin+1):end]))
        catch err   # no price gives average income 1 at this cost
            @warn "$label, μ_Ce = $c: no solution" exception = err
            push!(prices, NaN); push!(efforts, NaN)
        end
    end
    println(label, ": price ", round.(prices[[1, 5, 9, 17, 25]], digits = 1), " at μ_Ce = ", collect(cost_range)[[1, 5, 9, 17, 25]], "; failures: ", count(isnan, prices))
    plot!(price_plt, cost_range, prices; label = label, lw = 2)
    plot!(effort_plt, cost_range, efforts; lw = 2)
end

plot(price_plt, effort_plt; layout = (1, 2), size = (900, 380), margin = 5Plots.mm)
mkpath(joinpath(@__DIR__, "outputs"))
savefig(joinpath(@__DIR__, "outputs", "price_calibration.png"))
