#####################################################################
### Sensitivity of the insurance loading to the insurer-portfolio parameters,
### at ξ = 0.75, the intermediate life history, B = b_target, Δ log stock = 0
### and the typical mortality state (fixed strike = ξ * b_target).
###
###   left   loading vs Q_base (expected loss of each of the n other lines)
###   right  loading vs K      (fixed participation cost per insurer)
### The other parameter is held at its baseline (parameters/V2/insurer_capital_model.jl);
### the dotted vertical line marks the baseline value.
###
###   figures/outputs/loading_by_insurer_params.png
### Usage (repo root):  julia --project=. figures/loading_by_insurer_params.jl
#####################################################################
using Pkg, Plots, LaTeXStrings
using Plots.Measures: mm

const ROOT = joinpath(@__DIR__, "..")
analysis = "fixed_strike"   # read by the life-history file; ξ = 0.75 there
include(joinpath(ROOT, "src/model.jl"))
isdefined(Main, :savefig_dpi) || include(joinpath(ROOT, "index_model/analysis/png_dpi.jl"))
include(joinpath(ROOT, "parameters/V2/insurer_capital_model.jl"))
include(joinpath(ROOT, "parameters/V2/RA_intermidiate.jl"))   # defines p

Δb, mt = 0.0, 1.0
Nmc, seeds, min_pay = 10_000, 1:5, 0.005

pp = copy(p); pp.ξ = 0.75
s0 = [log(pp.b_target), Δb, mt]
zc = make_strike("fixed")(s0, pp)

# Loading for given Q_base and K (NaN if too few draws pay out)
function loading_with(Qb, Kk)
    vals = Float64[]
    for seed in seeds
        _, x = insurer_samples(s0, zc, pp, round(Int, n), Qb, CV; Nmc = Nmc, seed = seed)
        mean(x .> 0) < min_pay && return NaN
        push!(vals, unit_premiums(s0, zc, pp, Kk, round(Int, n), Qb, CV, α, τ, c_v;
                                  Nmc = Nmc, seed = seed))
    end
    return mean(vals)
end

Q_grid = range(0.5, 10.0, length = 20)
K_grid = 10 .^ range(log10(0.001), log10(0.1), length = 20)

l_Q = [loading_with(Qb, K) for Qb in Q_grid]
println("Q_base: ", round.(l_Q, digits = 4))
l_K = [loading_with(Q_base, Kk) for Kk in K_grid]
println("K: ", round.(l_K, digits = 4))

common = (framestyle = :box, legend = false, tickfontsize = 10, guidefontsize = 12,
          ylabel = "Insurance loading", ylims = (1.0, :auto))
p1 = Plots.plot(Q_grid, l_Q; xlabel = "Q_base (expected loss per line)",
    color = :goldenrod, linewidth = 2, marker = :circle, markersize = 4,
    markerstrokecolor = :goldenrod, common...)
Plots.hline!(p1, [1 + c_v]; color = :grey, linestyle = :dash)
Plots.vline!(p1, [Q_base]; color = :grey, linestyle = :dot)
p2 = Plots.plot(K_grid, l_K; xlabel = "K (fixed participation cost)", xscale = :log10,
    color = :goldenrod, linewidth = 2, marker = :circle, markersize = 4,
    markerstrokecolor = :goldenrod, common...)
Plots.hline!(p2, [1 + c_v]; color = :grey, linestyle = :dash)
Plots.vline!(p2, [K]; color = :grey, linestyle = :dot)

fig = Plots.plot(p1, p2; layout = (1, 2), size = (1100, 450), dpi = 300,
    left_margin = 5mm, bottom_margin = 5mm, top_margin = 3mm, right_margin = 3mm)
mkpath(joinpath(@__DIR__, "outputs"))
savefig_dpi(fig, joinpath(@__DIR__, "outputs/loading_by_insurer_params.png"); dpi = 300)
