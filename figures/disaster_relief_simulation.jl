#####################################################################
### Figure: simulation of the stock and fishing income with the
### disaster relief mechanism, for one life history.
###
### A high mortality event (mortality switches from low to high)
### declares a disaster. Relief `p.Relief` is paid after a random delay
### (the earliest is the year after the event, then a geometric wait with
### probability p.pR each year), see `relief` in src/disaster_relief.jl.
### The time between the loss event and the payout is shaded grey.
###
### Top panel:    stock biomass, with high mortality years marked in red.
### Bottom panel: fishing income, with the relief payment stacked on top
###               of income in the year it is paid.
### Output: figures/outputs/disaster_relief_simulation_<life history>.png
#####################################################################

using Pkg, Random
Pkg.activate(joinpath(@__DIR__, ".."))
using ComponentArrays, Distributions, StatsBase, Statistics, Plots
include(joinpath(@__DIR__, "../src/population_model.jl"))
include(joinpath(@__DIR__, "../src/disaster_relief.jl"))

"""
    relief_timeline(p, m, rng) -> (IM, ID, payout, spans)

Run the declaration / relief dynamics along a mortality path `m` (natural mortality in
each year, `p.m̲` in a high mortality year). `payout[t]` is the relief paid in year `t`
and `spans` lists `(declared, paid)` year pairs: the year the disaster was declared and
the year relief arrived. A disaster still waiting for relief at the end of the
simulation is returned with `paid = nothing`.
"""
function relief_timeline(p, m, rng)
    T = length(m)
    IM = Int.(m .> p.m̄)               # 1 in high mortality years
    ID = zeros(Int, T)                # declaration status at the end of each year
    payout = zeros(T)
    spans = Tuple{Int,Union{Int,Nothing}}[]
    ID_prev = 0; declared = 0
    for t in 1:T
        ID[t], payout[t] = relief(ID_prev, IM[t], rand(rng), p)
        if payout[t] > 0                       # relief arrives: close the open span
            push!(spans, (declared, t))
        end
        if ID[t] == 1 && (ID_prev == 0 || payout[t] > 0)
            declared = t                       # a new disaster is declared this year
        end
        ID_prev = ID[t]
    end
    if ID_prev == 1
        push!(spans, (declared, nothing))      # still waiting for relief
    end
    return IM, ID, payout, spans
end

"""
    disaster_relief_figure(file; T = 60, burnin = 50, seed = 1, relief_seed = 1)

Simulate `burnin + T` years of the life history in `parameters/V2/<file>.jl`, discard the
burn in, and plot the last `T` years.
"""
function disaster_relief_figure(file; T = 60, burnin = 50, seed = 1, relief_seed = 1)
    include(joinpath(@__DIR__, "../parameters/V2", file * ".jl"))        # defines `p`
    include(joinpath(@__DIR__, "../parameters/V2/disaster_relief.jl"))   # pR
    q = ComponentArray(merge(NamedTuple(p), (pR = pR,)))

    states, m, f, h, y = simulate_trajectory(q, burnin + T; seed = seed)
    keep = (burnin + 1):(burnin + T)
    b = exp.(states[1, keep .+ 1])        # stock after the year's update
    y = y[keep]; m = m[keep]

    IM, ID, payout, spans = relief_timeline(q, m, Random.Xoshiro(relief_seed))
    years = 1:T

    shade!(plt) = for (declared, paid) in spans
        # shade from the loss event to the payout year (or the end of the plot)
        vspan!(plt, [declared, something(paid, T)]; color = :grey, alpha = 0.3, label = "")
    end

    p1 = plot(years, b; color = :black, marker = :circle, markersize = 3, lw = 1,
              label = "Stock", ylabel = "Biomass", ylims = (0, 1.15 * maximum(b)))
    shade!(p1)
    high = findall(==(1), IM)
    scatter!(p1, years[high], fill(1.1 * maximum(b), length(high)); color = :red, alpha = 0.75,
             markersize = 4, label = "High mortality")

    p2 = bar(years, y; color = :grey60, linecolor = :grey60, label = "Fishing income",
             ylabel = "Income", xlabel = "Year", bar_width = 0.8)
    paid_years = findall(>(0), payout)    # only draw bars in years relief is paid
    # stacked on top of income: the bar spans income to income + relief
    bar!(p2, years[paid_years], y[paid_years] .+ payout[paid_years]; fillrange = y[paid_years],
         color = :steelblue, linecolor = :steelblue, label = "Relief payment", bar_width = 0.8)
    hline!(p2, [1.0]; color = :black, ls = :dash, lw = 1, label = "Mean income")
    shade!(p2)
    # a legend entry for the shading
    plot!(p2, [NaN], [NaN]; seriestype = :shape, color = :grey, alpha = 0.3, label = "Declared, awaiting relief")

    plt = plot(p1, p2; layout = (2, 1), size = (900, 550), margin = 4Plots.mm,
               xlims = (0.5, T + 0.5), legend = :outerright, legend_foreground_color = :transparent)
    mkpath(joinpath(@__DIR__, "outputs"))
    savefig(plt, joinpath(@__DIR__, "outputs", "disaster_relief_simulation_$(replace(file, "RA_" => "")).png"))

    waits = [paid - declared for (declared, paid) in spans if paid !== nothing]
    println(file, ": ", length(spans), " disasters in ", T, " years; mean wait for relief ",
            isempty(waits) ? "n/a" : round(mean(waits), digits = 2), " years; Relief = ", round(q.Relief, digits = 3))
    return plt
end

for file in ("RA_short", "RA_intermidiate", "RA_long")
    disaster_relief_figure(file; T = 200, seed = 2)
end
