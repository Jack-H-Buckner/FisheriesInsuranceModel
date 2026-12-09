#####################################################################
#####################################################################
### Stock-only simulations (no fisher decisions, no insurance):
### every method of `simulate_trajectory`, in one place.
###
### Included at the end of population_model.jl, so these are available
### wherever the population model is: in the parameter files (price and
### relief calibration) and in model.jl, model_index.jl and
### model_with_relief.jl.
###
### Methods, by how the random numbers are drawn:
###   simulate_trajectory(p, T; seed)          own RNG: Normal recruitment shock + uniform
###                                            mortality draw (calibrate_price, mean_income,
###                                            average_running_mean_shortfall)
###   simulate_trajectory(p, X::RandomVariableFunction, T)
###                                            the solver's quadrature nodes, sampled by
###                                            weight, so recruitment takes Nquad values
###                                            (grid checks in run*.jl, analysis.jl, tables)
###   simulate_trajectory(p, Xmc::MCRandomVariable, T)
###                                            Monte Carlo draws from the simulation random
###                                            variable (stationary start states in
###                                            analysis.jl, bankruptcy tables)
###   simulate_trajectory(p, X::AbstractVector, T)
###                                            one fixed shock every year, states only
###
### All of them start at the target biomass in the typical mortality state,
### use `update_stock` (profit maximizing effort capped by the control rule)
### and a 2x2 mortality chain p.T. The index model keeps p.T as the 2x2
### marginal chain (its joint chain lives in p.T_joint), and the joint chain
### gives the same mortality draw for every uniform number, so these work for
### it unchanged.
### Jack H. Buckner, Oregon State University, 2025
#####################################################################
#####################################################################

using Random, StatsBase, ValueFunctionIterations

# Shared loop. `draw(t)` returns the stock shocks [recruitment shock, uniform
# mortality draw] for year t. Records natural mortality, fishing mortality,
# harvest and fishing income at the new stock.
function _simulate_stock(p, T::Int, draw)
    states = zeros(3,T+1)
    states[:,1] = [log(p.b_target),0.0,1.0]
    y = zeros(T); h = zeros(T); f = zeros(T); m = zeros(T)
    for t in 1:T
        states[:,t+1] = update_stock(states[:,t],draw(t),p)[1]
        m[t] = environment_mortaltiy(states[3,t+1],p.m̄,p.m̲)
        f[t] = profit_max_effort(exp(states[1,t+1]),m[t],p)
        h[t] = baranov(exp(states[1,t+1]),m[t],f[t])
        y[t] = income(h[t], f[t], p.μ_P, p.μ_Ce)
    end
    return states, m, f, h, y
end

"""
    simulate_trajectory(p, T; seed = nothing) -> (states, m, f, h, y)

Simulate `T` years of the stock under the parameter set `p`, starting from the
target biomass, with fishing mortality set by `profit_max_effort`. Draws its own
random numbers (a recruitment shock `ε_R ~ Normal(0, p.σ_R)` and a uniform draw for
the mortality Markov chain), so it needs no random variable object and can be used
while parameters are being built, e.g. for calibrating parameters.

`seed` fixes the random numbers (common random numbers across calls and across
values of the parameters being tuned); `nothing` uses the global RNG.

# Returns
- `states`: 3 x (T+1) matrix of (log stock, change in log stock, mortality state)
- `m`, `f`, `h`, `y`: natural mortality, fishing mortality, harvest and fishing income
  (price x harvest - cost x effort), for years 1..T, evaluated at the new stock.
"""
function simulate_trajectory(p,T::Int; seed = nothing)
    rng = seed === nothing ? Random.default_rng() : Random.Xoshiro(seed)
    return _simulate_stock(p, T, _ -> [p.σ_R*randn(rng), rand(rng)])
end

"""
    simulate_trajectory(p, X::RandomVariableFunction, T) -> (states, m, f, h, y)

As above, but each year one node of the solver's random variable `X` (from
`init_ranom_variables`) is sampled with probability equal to its weight, so the
simulation uses exactly the discretised shocks the dynamic program integrates over.
Used to check that the state grids cover the stock's range.
"""
function simulate_trajectory(p,X::ValueFunctionIterations.RandomVariableFunction,T::Int)
    # X only reads s[1] (odd = solvent), so the rest of this dummy state is arbitrary
    s_solvent = [1.0, 1.0, 0.0, 0.0]
    function draw(_)
        Xt = X(s_solvent,p)
        ind = sample(1:length(Xt.weights),Weights(Xt.weights))
        return Xt.nodes[4:5,ind]
    end
    return _simulate_stock(p, T, draw)
end

"""
    simulate_trajectory(p, Xmc::MCRandomVariable, T) -> (states, m, f, h, y)

As above, but each year the Monte Carlo random variable `Xmc` (from
`init_ranom_variables`) is redrawn and one of its nodes sampled by weight.
"""
function simulate_trajectory(p,X::ValueFunctionIterations.MCRandomVariable,T::Int)
    function draw(_)
        X()
        ind = sample(1:length(X.weights),Weights(X.weights))
        return X.nodes[4:5,ind]
    end
    return _simulate_stock(p, T, draw)
end

"""
    simulate_trajectory(p, X::AbstractVector, T) -> states

Deterministic path under the same shock `X[1:2]` = [recruitment shock, uniform
mortality draw] every year, for `T+1` years. Returns only the 3 x (T+2) state matrix.
Not currently called anywhere.
"""
function simulate_trajectory(p,X::AbstractVector,T::Int)
    states = zeros(3,T+2)
    states[:,1] = [log(p.b_target),0.0,1.0]
    for t in 1:(T+1)
        states[:,t+1] = update_stock(states[:,t],X[1:2],p)[1]
    end
    return states
end
