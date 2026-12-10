# Analysis "spline_RA": the "variable_strike" setup (strike = ξ*b_t, risk averse utility), solved with
# the value function interpolated by a linear or a cubic B-spline, to check how much the cubic spline's
# over/undershoot near the bankruptcy threshold changes the solution (runs/spline_order.sh).
# The order is the first extra argument of run_scenario.jl (`analysis_args[1]`): "linear" or "cubic".
# run_scenario.jl passes `vf_order` to init (see the vf_order note in src/model.jl).
strike_type = "variable"
ξ = 0.75
vf_order = analysis_args[1] == "linear" ? BSpline(Linear()) :
           analysis_args[1] == "cubic"  ? BSpline(Cubic(Line(OnGrid()))) :
           error("spline_RA: first analysis argument must be linear or cubic, got $(analysis_args[1])")
