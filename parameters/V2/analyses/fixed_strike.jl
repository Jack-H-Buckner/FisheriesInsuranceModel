# Analysis "fixed_strike": the insurance strike is a fixed fraction ξ of the target biomass
# (strike = ξ*b_target). ξ = 0.75 with b_target = 0.4 gives a strike of 0.3.
# Included by each life-history file right after universal_params.jl, so anything set
# here is in place before `p` is built and the price is calibrated.
strike_type = "fixed"
ξ = 0.75
