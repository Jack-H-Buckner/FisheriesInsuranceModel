# Analysis "fixed_cost_no_RA": variable strike (ξ*b_t), no risk aversion in the utility function
# (risk aversion only through bankruptcy, as in variable_strike_no_RA), and a varying fixed cost.
# The fixed cost c = -y0 (> 0, in units of mean fishing income, which is calibrated to y_target = 1)
# is passed as the first extra argument of run_scenario.jl (`analysis_args[1]`, no default); it is
# given as a positive number so the solve folders (..._q<c>) and --design=<c> carry no minus sign.
# Baseline: c = 0.25 (y0_no_RA = -0.25 in universal_params.jl). Everything else as variable_strike_no_RA.
strike_type = "variable"
ξ = 0.75
κ_bankrupt = κ_bankrupt_no_RA
γ = γ_no_RA
vf_interp = vf_interp_no_RA # linear value function interpolation (universal_params.jl)
fixed_cost = parse(Float64, analysis_args[1])
fixed_cost > 0 || error("fixed_cost_no_RA: give the fixed cost as a positive number (y0 = -cost), got $fixed_cost")
y0 = -fixed_cost
