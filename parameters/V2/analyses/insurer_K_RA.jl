# Analysis "insurer_K_RA": variable strike (ξ*b_t), risk averse utility (universal_params.jl
# defaults, as variable_strike), and a varying fixed participation cost per insurer K.
# K is passed as the first extra argument of run_scenario.jl (`analysis_args[1]`, no default) and
# reaches insurer_pars through K_insurer (parameters/V2/insurer_capital_model.jl; baseline 0.0125).
# Run with the intermediate life history only (runs/insurer_K.sh).
strike_type = "variable"
ξ = 0.75
K_insurer = parse(Float64, analysis_args[1])
K_insurer > 0 || error("insurer_K_RA: K must be positive, got $K_insurer")
