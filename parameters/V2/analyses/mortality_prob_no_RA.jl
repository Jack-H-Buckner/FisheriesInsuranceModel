# Analysis "mortality_prob_no_RA": variable strike (ξ*b_t), no risk aversion in the utility function
# (risk aversion only through bankruptcy, as in variable_strike_no_RA), and a varying probability q of
# moving from the low to the high mortality state.
# q is passed as the first extra argument of run_scenario.jl (`analysis_args[1]`, no default).
# The probability of moving from the high to the low state is held at 0.5.
# Columns of T are the from-state: T[:,1] = from low mortality, T[:,2] = from high mortality.
strike_type = "variable"
ξ = 0.75
y0 = y0_no_RA
κ_bankrupt = κ_bankrupt_no_RA
γ = γ_no_RA
vf_interp = vf_interp_no_RA # linear value function interpolation (universal_params.jl)
q = parse(Float64, analysis_args[1])
T = [1-q 0.5; q 0.5]
