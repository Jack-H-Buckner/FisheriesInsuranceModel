# Analysis "insurer_K_no_RA": variable strike (ξ*b_t), no risk aversion in the utility function
# (risk aversion only through bankruptcy, as in variable_strike_no_RA), and a varying fixed
# participation cost per insurer K.
# K is passed as the first extra argument of run_scenario.jl (`analysis_args[1]`, no default) and
# reaches insurer_pars through K_insurer (parameters/V2/insurer_capital_model.jl; baseline 0.0125).
# Run with the intermediate life history only (runs/insurer_K.sh).
strike_type = "variable"
ξ = 0.75
y0 = y0_no_RA
κ_bankrupt = κ_bankrupt_no_RA
γ = γ_no_RA
vf_interp = vf_interp_no_RA # linear value function interpolation (universal_params.jl)
K_insurer = parse(Float64, analysis_args[1])
K_insurer > 0 || error("insurer_K_no_RA: K must be positive, got $K_insurer")
