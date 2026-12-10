# Analysis "borrowing_rate_no_RA": variable strike (ξ*b_t), no risk aversion in the utility function
# (risk aversion only through bankruptcy, as in variable_strike_no_RA), and a varying inflation
# adjusted borrowing rate kb.
# kb is passed as the first extra argument of run_scenario.jl (`analysis_args[1]`, no default).
# y0 stays at y0_no_RA for every kb.
strike_type = "variable"
ξ = 0.75
y0 = y0_no_RA
κ_bankrupt = κ_bankrupt_no_RA
γ = γ_no_RA
vf_interp = vf_interp_no_RA # linear value function interpolation (universal_params.jl)
kb = parse(Float64, analysis_args[1])
