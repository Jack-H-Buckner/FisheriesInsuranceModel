# Analysis "variable_strike": the insurance strike is a fraction ξ of the current biomass
# (strike = ξ*b_t). Included by each life-history file right after universal_params.jl,
# so anything set here is in place before `p` is built and the price is calibrated.
strike_type = "variable"
ξ = 0.75
