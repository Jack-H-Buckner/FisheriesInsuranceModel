# Analysis "index_RA": index insurance contract (src/model_index.jl), risk averse
# utility (universal_params.jl defaults), intermediate life history, no relief.
# The contract pays 1 per unit of coverage when the joint (mortality, payout) draw
# lands in a payout state; its design is set by
#   index_pr  precision, P(high mortality next | payout), given typical mortality
#   index_re  recall,    P(payout | high mortality next), given typical mortality
# passed as the first and second extra arguments of run_scenario.jl
# (`analysis_args[1:2]`, no defaults). run_scenario.jl selects the index model for
# any analysis whose name starts with "index", and after the parameter file has
# built and calibrated `p` it appends the joint chain with
#   p = set_index_T(p; pr = index_pr, re = index_re)
# The mortality chain T (onset p_low = T[2,1], persistence p_stay = T[2,2]) is the
# universal_params.jl default and is not changed by the contract design.
# strike_type and ξ are not used by the index contract.
# Any arguments after the first two are ignored here and only label the output
# folder (run_scenario.jl appends all of them), e.g. `smoketest` for a test run
# that must not overwrite a real result.
length(analysis_args) >= 2 ||
    error("analysis index_RA needs at least 2 extra arguments: precision and recall, got $(analysis_args)")
index_pr = parse(Float64, analysis_args[1])
index_re = parse(Float64, analysis_args[2])
