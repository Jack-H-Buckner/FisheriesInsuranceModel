#!/bin/bash
# Bankruptcy rates, insured vs uninsured (no relief, no risk aversion), across the fixed cost sweep
# (fixed_cost_no_RA, runs/fixed_cost.sh; those solves must have finished). Runs the same pipeline as
# runs/bankruptcy_mortality.sh with ANALYSES=fixed_cost_no_RA: 3 values x 2 cases x 4 chunks = 24 jobs,
# and takes the same options and environment variables (--quick, CASES, START_ID, DRYRUN):
#   bash runs/bankruptcy_fixed_cost.sh [node] [extra run_bankruptcy.jl options]
#   bash runs/bankruptcy_fixed_cost.sh kawashiro05 --quick   # plumbing check first
#   DRYRUN=1 bash runs/bankruptcy_fixed_cost.sh              # print the jobs without submitting them
# then, wherever the parts are (add --quick after a --quick run):
#   julia src/merge_bankruptcy_V2.jl --analysis=fixed_cost_no_RA
# Parts:   results/V2/bankruptcy/fixed_cost_no_RA/parts/RA_intermidiate_<case>_q<c>_<start>.csv
# Results: manuscript/bankruptcy_fixed_cost_no_RA.csv and ..._contrasts.csv (one group per value, column q)

ANALYSES=fixed_cost_no_RA exec bash "$(dirname "$0")/bankruptcy_mortality.sh" "$@"
