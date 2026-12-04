# Analysis "limit_ref_RA": variable strike (ξ*b_t), risk averse utility (universal_params.jl
# defaults), and a varying limit reference point b_limit of the harvest control rule (fishing
# mortality is zero below b_limit and rises linearly to f_target at b_target).
# b_limit is passed as the first extra argument of run_scenario.jl (`analysis_args[1]`, no default).
# The price is recalibrated for each b_limit by calibrate_price in the life-history file.
strike_type = "variable"
ξ = 0.75
b_limit = parse(Float64, analysis_args[1])
