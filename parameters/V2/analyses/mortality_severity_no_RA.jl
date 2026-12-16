# Analysis "mortality_severity_no_RA": variable strike (ξ*b_t), no risk aversion in the utility function
# (risk aversion only through bankruptcy, as in variable_strike_no_RA), and a varying severity of high
# mortality events: low_survival, the fraction of the stock surviving a high mortality year
# (the high mortality rate is m̲ = m̄ - log(low_survival)).
# low_survival is passed as the first extra argument of run_scenario.jl (`analysis_args[1]`, no default).
# The mortality chain T is the universal_params.jl default (q = 0.025, P(stay high) = 0.5).
strike_type = "variable"
ξ = 0.75
y0 = y0_no_RA
κ_bankrupt = κ_bankrupt_no_RA
γ = γ_no_RA
vf_interp = vf_interp_no_RA # linear value function interpolation (universal_params.jl)
low_survival = parse(Float64, analysis_args[1])
