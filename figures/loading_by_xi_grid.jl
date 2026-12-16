#####################################################################
### Loading vs coverage level ξ (as in loading_by_xi.jl: three life histories,
### B = b_target, Δ log stock = 0, typical mortality state) for a 3 x 3 grid of
### insurer-portfolio parameters:
###   columns  Q_base  high (left) | base (centre) | low (right)
###   rows     K       high (top)  | base (middle) | low (bottom)
### The centre panel is the base case (= loading_by_xi.png). "High"/"low" are
### the base value times / divided by `fac`.
###
###   figures/outputs/loading_by_xi_grid.png
### Usage (repo root):  julia --project=. figures/loading_by_xi_grid.jl
#####################################################################
using Pkg, Plots, LaTeXStrings
using Plots.Measures: mm

const ROOT = joinpath(@__DIR__, "..")
analysis = "fixed_strike"   # read by the life-history files; ξ is overridden below
include(joinpath(ROOT, "src/model.jl"))
isdefined(Main, :savefig_dpi) || include(joinpath(ROOT, "index_model/analysis/png_dpi.jl"))
include(joinpath(ROOT, "parameters/V2/insurer_capital_model.jl"))

Δb, mt = 0.0, 1.0
ξ_grid = [0.5, 0.75, 1.0]
fac = 2.0
Q_vals = [Q_base * fac, Q_base, Q_base / fac]   # columns: high, base, low
K_vals = [K * fac, K, K / fac]                  # rows:    high, base, low

life_histories = [
    (file = "RA_short",         label = "Short",        color = :firebrick),
    (file = "RA_intermidiate",  label = "Intermediate", color = :goldenrod),
    (file = "RA_long",          label = "Long",         color = :royalblue),
]

Nmc, seeds, min_pay = 10_000, 1:5, 0.005
strike = make_strike("fixed")

# Loading at B, ξ for insurer parameters Qb, Kk (NaN if too few draws pay out)
function loading_at(B, ξ, Qb, Kk, p)
    pp = copy(p); pp.ξ = ξ
    s0 = [log(B), Δb, mt]
    zc = strike(s0, pp)
    vals = Float64[]
    for seed in seeds
        _, x = insurer_samples(s0, zc, pp, round(Int, n), Qb, CV; Nmc = Nmc, seed = seed)
        mean(x .> 0) < min_pay && return NaN
        push!(vals, unit_premiums(s0, zc, pp, Kk, round(Int, n), Qb, CV, α, τ, c_v;
                                  Nmc = Nmc, seed = seed))
    end
    return mean(vals)
end

# data[(row, col)][life history file] = loadings over ξ_grid
data = Dict{Tuple{Int,Int},Dict{String,Vector{Float64}}}()
for lh in life_histories
    include(joinpath(ROOT, "parameters/V2/$(lh.file).jl"))   # defines p
    for i in 1:3, j in 1:3
        d = get!(data, (i, j), Dict{String,Vector{Float64}}())
        d[lh.file] = [loading_at(p.b_target, ξ, Q_vals[j], K_vals[i], p) for ξ in ξ_grid]
    end
    println("$(lh.label) done")
end

allvals = filter(isfinite, vcat([v for d in values(data) for v in values(d)]...))
ylo, yhi = minimum(allvals), maximum(allvals)
ylims_ = (1.0, ceil(yhi * 20) / 20)   # starts at 1 so the 1 + c_v floor is visible

rowlab = ["high", "base", "low"]
panels = []
for i in 1:3, j in 1:3
    pn = Plots.plot(; framestyle = :box, legend = false, ylims = ylims_,
        xlims = (0.4, 1.1), xticks = ξ_grid, tickfontsize = 8, guidefontsize = 10,
        titlefontsize = 9, title = "Q_base = $(round(Q_vals[j], digits = 3)), K = $(round(K_vals[i], sigdigits = 3))",
        xlabel = i == 3 ? "Payout threshold (ξ, strike / reference biomass)" : "", ylabel = j == 1 ? "Premiums per unit of\nexpected losses" : "")
    Plots.hline!(pn, [1 + c_v]; color = :grey, linestyle = :dash, label = "")
    for lh in life_histories
        Plots.plot!(pn, ξ_grid, data[(i, j)][lh.file]; color = lh.color, linewidth = 2,
            marker = :circle, markersize = 4, markerstrokecolor = lh.color, label = "")
    end
    # highlight the base case
    (i == 2 && j == 2) && Plots.plot!(pn; foreground_color_subplot = :black, framestyle = :box)
    push!(panels, pn)
end

# Legend-only panel
leg = Plots.plot(; framestyle = :none, legend = :top, legend_columns = -1,
    legendfontsize = 10, legend_foreground_color = :transparent, grid = false)
for lh in life_histories
    Plots.plot!(leg, [NaN], [NaN]; color = lh.color, linewidth = 2, marker = :circle,
        markerstrokecolor = lh.color, label = lh.label)
end

l = @layout [grid(3, 3); a{0.06h}]
fig = Plots.plot(panels..., leg; layout = l, size = (1300, 1150), dpi = 300, plot_title = " ", plot_titlefontsize = 12,
    left_margin = 4mm, bottom_margin = 3mm, top_margin = 6mm, right_margin = 2mm)
mkpath(joinpath(@__DIR__, "outputs"))
savefig_dpi(fig, joinpath(@__DIR__, "outputs/loading_by_xi_grid.png"); dpi = 300)
