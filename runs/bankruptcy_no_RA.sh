#!/bin/bash
# Bankruptcy rates under insurance vs disaster relief vs both vs neither, for the no risk aversion solves of
# analysis "variable_strike_no_RA" (runs/variable_strike_no_RA.sh must have finished: this only
# simulates the saved policies). 3 life histories x 4 cases x CHUNKS jobs on the CQLS HPC; each job
# simulates trajectory ids start..start+CHUNK-1 of one arm (src/run_bankruptcy.jl). Trajectory i has
# the same stock and mortality path in every arm, so the arms are paired by id when merged.
#
# Run from anywhere on the cluster:
#   bash runs/bankruptcy_no_RA.sh [node] [extra run_bankruptcy.jl options]
#   bash runs/bankruptcy_no_RA.sh kawashiro05 --quick     # plumbing check first, ~3 min per job
#   CASES=ins_rel bash runs/bankruptcy_no_RA.sh kawashiro05   # only some arms (default: all four)
#   START_ID=1001 bash runs/bankruptcy_no_RA.sh kawashiro05   # add ids 1001..2000 to an existing run
#     (keep the seed and every other setting the same: the merge pools parts by id and
#      refuses chunks run with different settings; extend all arms or the new ids are dropped)
# then, wherever the parts are:
#   julia src/merge_bankruptcy_V2.jl            (add --quick after a --quick run)
#
# Cost: ~0.25 CPU s per simulated year, so a chunk of 1000 trajectories x up to 250 years is at
# most ~1 h on 20 threads (arms with frequent bankruptcy stop early and finish sooner).
# Parts:   results/V2/bankruptcy/variable_strike_no_RA/parts/<LH>_<case>_<start>.csv
# Results: manuscript/bankruptcy_variable_strike_no_RA.csv and ..._contrasts.csv
# Logs:    bankruptcy-<LH>-<case>-<start>-StdOut  (in the directory you run this from)

ANALYSIS=variable_strike_no_RA
DIRPATH=/home/ceoas/bucknejo/github/
NODE=${1:-kawashiro05}
shift
EXTRA="$@"
PROCS=20
CASES=${CASES:-"ins_norel noins_rel noins_norel ins_rel"} # arms to submit

START_ID=${START_ID:-1} # first trajectory id; set past the last existing id to add trajectories
N_TOTAL=2000   # trajectories per arm (ids START_ID..START_ID+N_TOTAL-1)
CHUNK=500     # trajectories per job
T=250          # years per trajectory (censoring horizon)
if [[ " $EXTRA " == *" --quick "* ]]; then
  N_TOTAL=20; CHUNK=20; T=40   # one tiny job per arm
fi

# grids of the solve (runs/variable_strike_no_RA.sh); the state grids are read from sol.jld2
NKAPPA=20
NETA=15
NQUAD=10

for lh in RA_short RA_intermidiate RA_long; do
  for case in $CASES; do
    for ((start = START_ID; start < START_ID + N_TOTAL; start += CHUNK)); do
      hqsub -P $PROCS "julia --threads=$PROCS ${DIRPATH}FisheriesInsuranceModel/src/run_bankruptcy.jl $lh $case --analysis=$ANALYSIS --start=$start --N=$CHUNK --T=$T --Nkappa=$NKAPPA --Neta=$NETA --Nquad=$NQUAD $EXTRA" \
        -r bankruptcy-$lh-$case-$start-StdOut -q ceoas@$NODE
    done
  done
done
