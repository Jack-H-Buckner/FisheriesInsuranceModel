# Analysis "mortality_persistence_RA": variable strike (ξ*b_t), risk averse utility (universal_params.jl
# defaults), and a varying persistence of high mortality events: p_stay, the probability of staying in
# the high mortality state (mean event length 1/(1 - p_stay) years).
# p_stay is passed as the first extra argument of run_scenario.jl (`analysis_args[1]`, no default).
# The onset probability (low -> high) is held at q = 0.025, so the long-run share of high mortality
# years rises with p_stay.
# Columns of T are the from-state: T[:,1] = from low mortality, T[:,2] = from high mortality.
strike_type = "variable"
ξ = 0.75
p_stay = parse(Float64, analysis_args[1])
T = [0.975 1-p_stay; 0.025 p_stay]
