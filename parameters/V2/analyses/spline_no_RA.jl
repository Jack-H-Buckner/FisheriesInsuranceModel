# Analysis "spline_no_RA": the "variable_strike_no_RA" setup (strike = ξ*b_t, no risk aversion in the
# utility function), solved with the value function interpolated by a linear or a cubic B-spline
# (runs/spline_order.sh). The order is the first extra argument of run_scenario.jl
# (`analysis_args[1]`): "linear" or "cubic". It overrides vf_interp_no_RA; run_scenario.jl checks it
# and maps `vf_interp` to the B-spline.
strike_type = "variable"
ξ = 0.75
y0 = y0_no_RA
κ_bankrupt = κ_bankrupt_no_RA
γ = γ_no_RA
vf_interp = Symbol(analysis_args[1])
