# Analysis "index_no_RA": index insurance contract (src/model_index.jl) with no risk
# aversion in the utility function (risk aversion only through bankruptcy, as in
# mortality_prob_no_RA), intermediate life history, no relief.
# The contract pays 1 per unit of coverage when the joint (mortality, payout) draw
# lands in a payout state; its design is set by
#   index_pr  precision, P(high mortality next | payout), given typical mortality
#   index_re  recall,    P(payout | high mortality next), given typical mortality
# passed as the first and second extra arguments of run_scenario.jl
# (`analysis_args[1:2]`, no defaults). See index_RA.jl for how they are applied.
# The mortality chain T is the universal_params.jl default; with it, the uninsured
# index_no_RA run solves the same problem as mortality_prob_no_RA at q = 0.025.
y0 = y0_no_RA
κ_bankrupt = κ_bankrupt_no_RA
γ = γ_no_RA
vf_interp = vf_interp_no_RA # linear value function interpolation (universal_params.jl)
# Arguments after the first two only label the output folder (see index_RA.jl).
length(analysis_args) >= 2 ||
    error("analysis index_no_RA needs at least 2 extra arguments: precision and recall, got $(analysis_args)")
index_pr = parse(Float64, analysis_args[1])
index_re = parse(Float64, analysis_args[2])
