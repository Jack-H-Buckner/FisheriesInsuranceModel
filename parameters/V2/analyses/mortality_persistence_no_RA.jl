# Analysis "mortality_persistence_no_RA": variable strike (ξ*b_t), no risk aversion in the utility function
# (risk aversion only through bankruptcy, as in variable_strike_no_RA), and a varying persistence of high
# mortality events: p_stay, the probability of staying in the high mortality state (mean event length
# 1/(1 - p_stay) years).
# p_stay is passed as the first extra argument of run_scenario.jl (`analysis_args[1]`, no default).
# The onset probability (low -> high) is held at q = 0.025, so the long-run share of high mortality
# years rises with p_stay.
# Columns of T are the from-state: T[:,1] = from low mortality, T[:,2] = from high mortality.
strike_type = "variable"
ξ = 0.75
y0 = y0_no_RA
κ_bankrupt = κ_bankrupt_no_RA
γ = γ_no_RA
vf_interp = vf_interp_no_RA # linear value function interpolation (universal_params.jl)
p_stay = parse(Float64, analysis_args[1])
T = [0.975 1-p_stay; 0.025 p_stay]
