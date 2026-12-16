#####################################################################
### Figure: characterising the insurer market equilibrium.
### Fixes stock biomass at 0.4 (intermediate life history) and varies
### the fixed participation (friction) cost K. Panels:
###   (a) number of insurers F = 1/Q*  (market size normalised to 1)
###   (b) surplus capital cost per unit of exposure, R'(Q*)
### Output: figures/outputs/insurer_equilibrium.png
#####################################################################

using Pkg, Random
Pkg.activate(joinpath(@__DIR__, ".."))
using Distributions, Statistics, StatsBase, Roots, Plots

include(joinpath(@__DIR__, "../src/population_model.jl"))
include(joinpath(@__DIR__, "../src/model.jl"))
include(joinpath(@__DIR__, "../src/insurer_capital_model.jl"))
include(joinpath(@__DIR__, "../parameters/insurer_capital_model.jl"))  # n, Q_base, CV, α, τ, K
include(joinpath(@__DIR__, "../parameters/RA_intermidiate.jl"))        # defines `p`
pars = p

strike_ = 0.3
biomass = 0.4
s0      = [log(biomass), 0.0, 1.0]   # (log stock, change in log stock, mortality state)
Nmc     = 100_000

# samples are the same for every K, so the curves are smooth in K
L0, x = insurer_samples(s0, strike_, pars, n, Q_base, CV; Nmc = Nmc)
Rq  = q -> R(q, L0, x, α, τ)
dRq = q -> dR(q, L0, x, α, τ)

K_range = 0.005:0.005:0.2
Q_star  = [equilibrium_Q(k, Rq, dRq) for k in K_range]

F       = 1 ./ Q_star        # number of insurers
capcost = dRq.(Q_star)       # surplus capital cost per unit of exposure

p1 = plot(K_range, F; xlabel = "Friction costs: K", ylabel = "Number of insurers: F",
          label = "", title = "(a)", titlelocation = :left, lw = 2)
p2 = plot(K_range, capcost; xlabel = "Friction costs: K",
          ylabel = "Surplus capital costs \n per unit of exposure",
          label = "", title = "(b)", titlelocation = :left, lw = 2)
plot(p1, p2; layout = (1, 2), size = (900, 380), margin = 5Plots.mm)

mkpath(joinpath(@__DIR__, "outputs"))
savefig(joinpath(@__DIR__, "outputs", "insurer_equilibrium.png"))
