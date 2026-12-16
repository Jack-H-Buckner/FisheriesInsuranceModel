#####################################################################
### Insurance loading as a function of stock biomass for different strike
### fractions ξ (0.5, 0.75, 1.0), intermediate life history, Δ log stock = 0 and
### the typical mortality state. One figure per strike rule:
###   fixed     strike = ξ * b_target
###   variable  strike = ξ * current biomass
### Exploratory: uses few Monte Carlo draws/seeds, so curves are noisier than
### loading_by_stock.jl.
###   figures/outputs/loading_by_stock_xi_{fixed,variable}.png
### Usage (repo root):  julia --project=. figures/loading_by_stock_xi.jl
#####################################################################
using Pkg, Plots, LaTeXStrings
using Plots.Measures: mm

const ROOT = joinpath(@__DIR__, "..")
analysis = "fixed_strike"   # needed by the life-history file; ξ is overridden below
include(joinpath(ROOT, "src/model.jl"))
isdefined(Main, :savefig_dpi) || include(joinpath(ROOT, "index_model/analysis/png_dpi.jl"))
include(joinpath(ROOT, "parameters/V2/insurer_capital_model.jl"))
include(joinpath(ROOT, "parameters/V2/RA_intermidiate.jl"))   # defines p
p0 = copy(p)

B_grid = range(0.02, 1.2, length = 80)
Δb, mt = 0.0, 1.0
ξs = [0.5, 0.75, 1.0]
colors = [:firebrick, :goldenrod, :royalblue]

Nmc, seeds, min_pay = 5_000, 1:3, 0.005

mkpath(joinpath(@__DIR__, "outputs"))
for st in ("fixed", "variable")
    strike = make_strike(st)
    fig = Plots.plot(; xlabel = "Stock biomass (fraction of unfished)", ylabel = "Insurance loading",
        legend = :outerbottom, legend_columns = -1, framestyle = :box, xlims = (0, 1.2), ylims = (0, 2),
        size = (700, 500), dpi = 300, legend_foreground_color = :transparent,
        legendfontsize = 10, tickfontsize = 10, guidefontsize = 12,
        left_margin = 5mm, bottom_margin = 5mm, top_margin = 3mm, right_margin = 3mm)
    Plots.hline!(fig, [1 + c_v]; color = :grey, linestyle = :dash, label = "")
    for (ξ, col) in zip(ξs, colors)
        pp = copy(p0); pp.ξ = ξ
        l = fill(NaN, length(B_grid))
        for (i, B) in enumerate(B_grid)
            s0 = [log(B), Δb, mt]
            zc = strike(s0, pp)
            vals = Float64[]
            for seed in seeds
                _, x = insurer_samples(s0, zc, pp, round(Int, n), Q_base, CV; Nmc = Nmc, seed = seed)
                mean(x .> 0) < min_pay && break
                push!(vals, unit_premiums(s0, zc, pp, K, round(Int, n), Q_base, CV, α, τ, c_v; Nmc = Nmc, seed = seed))
            end
            length(vals) == length(seeds) && (l[i] = mean(vals))
        end
        Plots.plot!(fig, B_grid, l; color = col, linewidth = 2, label = "ξ = $ξ")
        st == "fixed" && Plots.vline!(fig, [ξ * pp.b_target]; color = col, linestyle = :dot, label = "")
        println("[$st] ξ = $ξ done")
    end
    savefig_dpi(fig, joinpath(@__DIR__, "outputs/loading_by_stock_xi_$(st).png"); dpi = 300)
end
