#####################################################################
#####################################################################
### Superseded. Bankruptcy rates for the V2 model are computed by
###
###   src/run_bankruptcy.jl        one arm (life history x case) per job
###   runs/bankruptcy_no_RA.sh     the HPC submission, 3 LH x 3 cases
###   src/merge_bankruptcy_V2.jl   pairs the arms, rates and intervals
###   (src/bankruptcy_V2.jl holds the shared simulation code)
###
### and for the index model by index_model/analysis/run_bankruptcy.jl.
###
### The version that was here could not produce a valid number:
###  - N = T = 2 and an unconditional throw() after the second case;
###  - exposure off by one: the first bankrupt index k (k = 1 is t = 0)
###    was used as the exposure, so every event counted one extra year,
###    and events in the last two periods (k = T, T+1) were counted as
###    censored by the T_bank .< T test;
###  - the no insurance interval reused the insured p̂ and σ̂p, so it was
###    the insured interval;
###  - one Monte Carlo sampler shared by every thread (a data race), so
###    runs were not reproducible and the arms did not share shocks;
###  - V1 parameter files and solutions, and data.frame(df), an R idiom.
### See the header of src/merge_bankruptcy_V2.jl for the estimators used now.
#####################################################################
#####################################################################
error("src/calculate_bankruptcy_rate.jl is superseded; see src/run_bankruptcy.jl and src/merge_bankruptcy_V2.jl")
