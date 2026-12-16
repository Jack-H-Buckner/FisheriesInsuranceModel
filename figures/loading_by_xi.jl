#####################################################################
### Insurance loading as a function of the coverage level ξ (strike as a
### fraction of the reference biomass), one colour per life history
### (short, intermediate, long), at B = b_target, Δ log stock = 0 and the
### typical mortality state.
###
### At B = b_target the fixed strike (ξ * b_target) and the variable strike
### (ξ * current biomass) coincide, so a single figure covers both:
###   figures/outputs/loading_by_xi.png
###
### Usage (repo root):  julia --project=. figures/loading_by_xi.jl
#####################################################################
using Pkg, Plots, LaTeXStrings
using Plots.Measures: mm

const ROOT = joinpath(@__DIR__, "..")
analysis = "fixed_strike"   # read by the life-history files; ξ is overridden below
include(joinpath(ROOT, "src/model.jl"))
isdefined(Main, :savefig_dpi) || include(joinpath(ROOT, "index_model/analysis/png_dpi.jl"))
include(joinpath(ROOT, "parameters/V2/insurer_capital_model.jl"))

Δb, mt = 0.0, 1.0
ξ_grid = [0.5, 0.75, 1.0]   # ξ = 0.25 is dropped: it never triggers a payout

life_histories = [
    (file = "RA_short",         label = "Short",        color = :firebrick),
    (file = "RA_intermidiate",  label = "Intermediate", color = :goldenrod),
    (file = "RA_long",          label = "Long",         color = :royalblue),
]

Nmc, seeds, min_pay = 10_000, 1:5, 0.005
strike = make_strike("fixed")

# Loading at stock B and coverage ξ (NaN if too few draws pay out)
function loading_at(B, ξ, strike, p)
    pp = copy(p); pp.ξ = ξ
    s0 = [log(B), Δb, mt]
    zc = strike(s0, pp)
    vals = Float64[]
    for seed in seeds
        _, x = insurer_samples(s0, zc, pp, round(Int, n), Q_base, CV; Nmc = Nmc, seed = seed)
        mean(x .> 0) < min_pay && return NaN
        push!(vals, unit_premiums(s0, zc, pp, K, round(Int, n), Q_base, CV, α, τ, c_v;
                                  Nmc = Nmc, seed = seed))
    end
    return mean(vals)
end

mkpath(joinpath(@__DIR__, "outputs"))
fig = Plots.plot(; xlabel = "Payout threshold (ξ, strike / reference biomass)",
    ylabel = "Premiums per unit of\nexpected losses", legend = :outerbottom, legend_columns = -1,
    framestyle = :box, xlims = (0.4, 1.1), xticks = ξ_grid, size = (700, 500), dpi = 300,
    legend_foreground_color = :transparent,
    legendfontsize = 10, tickfontsize = 10, guidefontsize = 12,
    left_margin = 5mm, bottom_margin = 5mm, top_margin = 3mm, right_margin = 3mm)
Plots.hline!(fig, [1 + c_v]; color = :grey, linestyle = :dash, label = "")

for lh in life_histories
    include(joinpath(ROOT, "parameters/V2/$(lh.file).jl"))   # defines p
    l = [loading_at(p.b_target, ξ, strike, p) for ξ in ξ_grid]
    Plots.plot!(fig, ξ_grid, l; color = lh.color, linewidth = 2, label = lh.label,
        marker = :circle, markersize = 7, markerstrokecolor = lh.color)
    println("$(lh.label): ", round.(l, digits = 4))
end
savefig_dpi(fig, joinpath(@__DIR__, "outputs/loading_by_xi.png"); dpi = 300)
