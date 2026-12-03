# Analysis "borrowing_rate_RA": variable strike (ξ*b_t), risk averse utility (universal_params.jl
# defaults), and a varying inflation adjusted borrowing rate kb.
# kb is passed as the first extra argument of run_scenario.jl (`analysis_args[1]`, no default).
# The fixed cost y0 is recomputed from the new kb with the same rule as y0_RA in universal_params.jl
# (income just covers interest at the borrowing limit s̄), so the no-bankruptcy margin is kept.
strike_type = "variable"
ξ = 0.75
kb = parse(Float64, analysis_args[1])
y0 = -s̄*kb + 0.001
