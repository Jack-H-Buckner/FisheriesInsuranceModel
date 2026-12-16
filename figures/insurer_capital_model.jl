#####################################################################
### Figure: marginal capital cost per unit of exposure, R'(Q*), as a
### function of stock biomass, for the short, intermediate and long
### lived stock parameter sets.
### Output: figures/outputs/insurer_capital_costs.png
#####################################################################

using Pkg, Random
Pkg.activate(joinpath(@__DIR__, ".."))
using Distributions, Statistics, StatsBase, Roots, Plots

include(joinpath(@__DIR__, "../src/population_model.jl"))
include(joinpath(@__DIR__, "../src/model.jl"))
include(joinpath(@__DIR__, "../src/insurer_capital_model.jl"))
include(joinpath(@__DIR__, "../parameters/insurer_capital_model.jl"))  # n, Q_base, CV, α, τ, K

Random.seed!(1234)

strike_ = 0.3     # strike of the parametric contract
T_      = 250     # years simulated
burnin  = 50

"""
    build_sampler(p) -> Function

Zero-argument closure drawing `[μZ, μ_P, μ_Ce, ε_R]`, with `ε_R ~ Normal(0, σ_R)`,
used as the sampler of an `MCRandomVariable`.
"""
function build_sampler(p)
    function sampler()
        return [p.μZ, p.μ_P, p.μ_Ce, rand(Distributions.Normal(0, p.σ_R))]
    end
    return sampler
end

"""
    capital_cost_series(param_file, strike_, K, n, Q_base, CV, α, τ, T_, burnin; Nmc)

Simulate the stock under `parameters/param_file`, then compute the equilibrium
marginal capital cost at each year after `burnin`. Returns `(biomass, costs)`.
"""
function capital_cost_series(param_file, strike_, K, n, Q_base, CV, α, τ, T_, burnin; Nmc)
    include(joinpath(@__DIR__, "../parameters/$param_file.jl"))   # defines `p`
    pars = p
    Xmc  = MCRandomVariable(build_sampler(pars), MarkovChain(pars.T), 1)
    states, = simulate_trajectory(pars, Xmc, T_)

    costs   = zeros(T_ - burnin + 1)
    biomass = zeros(T_ - burnin + 1)
    for i in burnin:T_
        costs[i-burnin+1]   = capital_costs(states[:, i], strike_, pars, K, n, Q_base, CV, α, τ; Nmc = Nmc)
        biomass[i-burnin+1] = exp(states[1, i])
    end
    return biomass, costs
end

biomass,       costs       = capital_cost_series("RA_intermidiate", strike_, K, n, Q_base, CV, α, τ, T_, burnin; Nmc = 20_000)
biomass_short, costs_short = capital_cost_series("RA_short",        strike_, K, n, Q_base, CV, α, τ, T_, burnin; Nmc = 10_000)
biomass_long,  costs_long  = capital_cost_series("RA_long",         strike_, K, n, Q_base, CV, α, τ, T_, burnin; Nmc = 1_000)

# Years with no equilibrium return a cost of 0; drop them
scatter(biomass[costs.!=0], costs[costs.!=0], label = "Intermidiate")
scatter!(biomass_short[costs_short.!=0], costs_short[costs_short.!=0], label = "Short")
scatter!(biomass_long[costs_long.!=0], costs_long[costs_long.!=0], label = "Long")
plot!(xlabel = "Stock (Biomass)", ylabel = "Capital costs \n per unit of exposure")

mkpath(joinpath(@__DIR__, "outputs"))
savefig(joinpath(@__DIR__, "outputs", "insurer_capital_costs.png"))
