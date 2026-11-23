# Analysis "mortality_prob_RA": variable strike (ξ*b_t), risk averse utility (universal_params.jl
# defaults), and a varying probability q of moving from the low to the high mortality state.
# q is passed as the first extra argument of run_scenario.jl (`analysis_args[1]`, no default).
# The probability of moving from the high to the low state is held at 0.5.
# Columns of T are the from-state: T[:,1] = from low mortality, T[:,2] = from high mortality.
strike_type = "variable"
ξ = 0.75
q = parse(Float64, analysis_args[1])
T = [1-q 0.5; q 0.5]
