# Analysis "mortality_severity_RA": variable strike (ξ*b_t), risk averse utility (universal_params.jl
# defaults), and a varying severity of high mortality events: low_survival, the fraction of the stock
# surviving a high mortality year (the high mortality rate is m̲ = m̄ - log(low_survival)).
# low_survival is passed as the first extra argument of run_scenario.jl (`analysis_args[1]`, no default).
# The mortality chain T is the universal_params.jl default (q = 0.025, P(stay high) = 0.5).
# The price and relief payment are recalibrated for each value in the life-history file.
strike_type = "variable"
ξ = 0.75
low_survival = parse(Float64, analysis_args[1])
