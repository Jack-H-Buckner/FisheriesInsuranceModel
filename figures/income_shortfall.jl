#####################################################################
### Figure: how the disaster aid amount is calculated from the income
### shortfall after a high mortality event.
###
### For each switch of mortality from low to high, the shortfall is the sum
### over the `window` years starting in the first high mortality year of
###     max((trailing running mean of income) - (realized income), 0),
### see `average_running_mean_shortfall` in src/derived_parameters.jl. Only
### years with income below the running mean count, i.e. each year contributes
### max(running mean - income, 0). The average of this sum across events is the
### relief payment `p.Relief`.
###
### Grey bars:  fishing income.
### Black line: trailing `window`-year running mean of income.
### Red bars:   shortfall counted in the calculation, between the running mean
###             and income when income is below the mean. Years in the window
###             with income above the running mean count as zero.
### Each window is labelled with its total shortfall (the sum of the red bars).
### Output: figures/outputs/income_shortfall_<life history>.png
#####################################################################

using Pkg, Random
Pkg.activate(joinpath(@__DIR__, ".."))
using ComponentArrays, Distributions, StatsBase, Statistics, Plots
include(joinpath(@__DIR__, "../src/population_model.jl"))
include(joinpath(@__DIR__, "../src/derived_parameters.jl"))

"""
    income_shortfall_figure(file; T = 120, burnin = 50, seed = 2, window = 5)

Simulate `burnin + T` years of the life history in `parameters/V2/<file>.jl`, discard the
burn in, and plot the remaining `T` years with the shortfall calculation. Uses the same
definition of the running mean, events and windows as `average_running_mean_shortfall`.
"""
function income_shortfall_figure(file; T = 120, burnin = 50, seed = 2, window = 5)
    include(joinpath(@__DIR__, "../parameters/V2", file * ".jl"))   # defines `p`
    states, m, f, h, y = simulate_trajectory(p, burnin + T; seed = seed)
    m = m[(burnin+1):end]; y = y[(burnin+1):end]

    # trailing running mean, defined from year `window` on
    y5 = vcat(fill(NaN, window - 1), [mean(y[(t-window+1):t]) for t in window:T])

    # low to high mortality switches; the window starts in the first high mortality year
    events = [t for t in (findall(>(0), m[2:end] .- m[1:(end-1)]) .+ 1)
              if t >= window && t + window - 1 <= T]
    shortfalls = [sum(max.(y5[t:(t+window-1)] .- y[t:(t+window-1)], 0.0)) for t in events]

    years = 1:T
    plt = bar(years, y; color = :grey70, linecolor = :grey70, bar_width = 0.8, label = "Income",
              xlabel = "Year", ylabel = "Income", xlims = (0.5, T + 0.5))
    plot!(plt, years, y5; color = :black, lw = 2, label = "$(window)-year running mean")

    # shortfall counted in each event window: running mean above income
    first_loss = true
    for t in events, k in t:(t+window-1)
        if y5[k] > y[k]
            bar!(plt, [k], [y5[k]]; fillrange = [y[k]], color = :red, linecolor = :red, bar_width = 0.8,
                 label = first_loss ? "Shortfall (counted)" : "")
            first_loss = false
        end
    end

    # mark each event and label its total shortfall
    ytop = maximum(filter(!isnan, vcat(y, y5)))
    for (t, s) in zip(events, shortfalls)
        scatter!(plt, [t], [1.04 * ytop]; marker = :dtriangle, color = :red, markersize = 5, label = "")
        annotate!(plt, t + (window - 1) / 2, 1.12 * ytop, text("Σ = $(round(s, digits = 2))", 8, :black))
    end
    scatter!(plt, [NaN], [NaN]; marker = :dtriangle, color = :red, markersize = 5, label = "Start of high mortality")
    plot!(plt; ylims = (0, 1.2 * ytop), size = (900, 380), margin = 4Plots.mm,
          legend = :outerright, legend_foreground_color = :transparent)

    mkpath(joinpath(@__DIR__, "outputs"))
    savefig(plt, joinpath(@__DIR__, "outputs", "income_shortfall_$(replace(file, "RA_" => "")).png"))

    # cross-check against the function that calibrates p.Relief (same seed, burn in, and length)
    check = average_running_mean_shortfall(p; window = window, T = T, burnin = burnin, seed = seed)
    println(file, ": ", length(events), " events in ", T, " years; shortfalls ",
            round.(shortfalls, digits = 2), "; mean ", round(mean(shortfalls), digits = 3),
            " (average_running_mean_shortfall: ", round(check, digits = 3), ")")
    return plt
end

for file in ("RA_short", "RA_intermidiate", "RA_long")
    income_shortfall_figure(file)
end
