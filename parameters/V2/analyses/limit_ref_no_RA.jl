# Analysis "limit_ref_no_RA": variable strike (ξ*b_t), no risk aversion in the utility function
# (risk aversion only through bankruptcy, as in variable_strike_no_RA), and a varying limit
# reference point b_limit of the harvest control rule.
# b_limit is passed as the first extra argument of run_scenario.jl (`analysis_args[1]`, no default).
strike_type = "variable"
ξ = 0.75
y0 = y0_no_RA
κ_bankrupt = κ_bankrupt_no_RA
γ = γ_no_RA
vf_interp = vf_interp_no_RA # linear value function interpolation (universal_params.jl)
b_limit = parse(Float64, analysis_args[1])
