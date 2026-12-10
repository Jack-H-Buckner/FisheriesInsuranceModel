# Analysis "spline_RA": the "variable_strike" setup (strike = ξ*b_t, risk averse utility), solved with
# the value function interpolated by a linear or a cubic B-spline, to check how much the cubic spline's
# over/undershoot near the bankruptcy threshold changes the solution (runs/spline_order.sh).
# The order is the first extra argument of run_scenario.jl (`analysis_args[1]`): "linear" or "cubic";
# run_scenario.jl checks it and maps `vf_interp` to the B-spline.
strike_type = "variable"
ξ = 0.75
vf_interp = Symbol(analysis_args[1])
