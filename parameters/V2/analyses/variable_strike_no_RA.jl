# Analysis "variable_strike_no_RA": same variable strike as "variable_strike" (strike = ξ*b_t),
# but without risk aversion in the utility function (γ = 0, linear utility). Risk aversion
# arises only from the threat of bankruptcy. Mirrors the V1 no_RA_* parameter sets.
# Life-history parameters and the cost of effort are the same as in the RA runs.
strike_type = "variable"
ξ = 0.75
y0 = y0_no_RA
κ_bankrupt = κ_bankrupt_no_RA
γ = γ_no_RA
vf_interp = vf_interp_no_RA # linear value function interpolation (universal_params.jl)
