#!/bin/bash
# Bankruptcy rates, insured vs uninsured (no relief), across the high mortality event sweeps without
# risk aversion: frequency (mortality_prob_no_RA, runs/mortality_prob.sh), severity
# (mortality_severity_no_RA, runs/mortality_severity.sh) and persistence (mortality_persistence_no_RA,
# runs/mortality_persistence.sh); also the fixed cost sweep (fixed_cost_no_RA, runs/fixed_cost.sh), which
# is not in the default ANALYSES: use runs/bankruptcy_fixed_cost.sh. Those solves must have finished: this only simulates the saved
# policies. Per analysis: sweep values x 2 cases x CHUNKS jobs on the CQLS HPC; each job simulates
# trajectory ids start..start+CHUNK-1 of one arm (src/run_bankruptcy.jl --design=<value>). Within one
# sweep value trajectory i has the same stock and mortality path in both arms, so they are paired by
# id when merged; different values have different paths and are merged as separate groups.
# Default: (5 + 3 + 3) values x 2 cases x 4 chunks = 88 jobs.
#
# Run from anywhere on the cluster:
#   bash runs/bankruptcy_mortality.sh [node] [extra run_bankruptcy.jl options]
#   bash runs/bankruptcy_mortality.sh kawashiro05 --quick                  # plumbing check first, ~3 min per job
#   ANALYSES=mortality_prob_no_RA bash runs/bankruptcy_mortality.sh kawashiro05   # only some sweeps
#   CASES=ins_norel bash runs/bankruptcy_mortality.sh kawashiro05          # only some arms
#   START_ID=2001 bash runs/bankruptcy_mortality.sh kawashiro05            # add ids 2001..4000 to an existing run
#     (keep the seed and every other setting the same: the merge pools parts by id and
#      refuses chunks run with different settings; extend both arms or the new ids are dropped)
#   DRYRUN=1 bash runs/bankruptcy_mortality.sh                             # print the jobs without submitting them
# then, wherever the parts are (add --quick after a --quick run):
#   julia src/merge_bankruptcy_V2.jl --analysis=mortality_prob_no_RA
#   julia src/merge_bankruptcy_V2.jl --analysis=mortality_severity_no_RA
#   julia src/merge_bankruptcy_V2.jl --analysis=mortality_persistence_no_RA
#
# Parts:   results/V2/bankruptcy/<analysis>/parts/RA_intermidiate_<case>_q<value>_<start>.csv
# Results: manuscript/bankruptcy_<analysis>.csv and ..._contrasts.csv (one group per sweep value, column q)
# Logs:    bankruptcy-<analysis>-<case>-<value>-<start>-StdOut  (in the directory you run this from)

DIRPATH=/home/ceoas/bucknejo/github/
NODE=${1:-kawashiro05}
shift
EXTRA="$@"
PROCS=20
LH=RA_intermidiate
ANALYSES=${ANALYSES:-"mortality_prob_no_RA mortality_severity_no_RA mortality_persistence_no_RA"}
CASES=${CASES:-"ins_norel noins_norel"} # arms to submit (no relief solves in these sweeps)

# sweep values of each analysis, spelled as in the solve folders (..._q<value>)
values_for() {
  case $1 in
    mortality_prob_no_RA)        echo "0.01 0.025 0.05 0.075 0.1" ;;  # runs/mortality_prob.sh
    mortality_severity_no_RA)    echo "0.2 0.333 0.5" ;;              # runs/mortality_severity.sh
    mortality_persistence_no_RA) echo "0.25 0.5 0.75" ;;              # runs/mortality_persistence.sh
    fixed_cost_no_RA)            echo "0.1 0.25 0.4" ;;               # runs/fixed_cost.sh (runs/bankruptcy_fixed_cost.sh)
    *) echo "unknown analysis '$1'" >&2; return 1 ;;
  esac
}

START_ID=${START_ID:-1} # first trajectory id; set past the last existing id to add trajectories
N_TOTAL=2000   # trajectories per arm (ids START_ID..START_ID+N_TOTAL-1)
CHUNK=500      # trajectories per job
T=250          # years per trajectory (censoring horizon)
if [[ " $EXTRA " == *" --quick "* ]]; then
  N_TOTAL=20; CHUNK=20; T=40   # one tiny job per arm
fi

# grids of the solves (runs/mortality_*.sh); the state grids are read from sol.jld2
NKAPPA=20
NETA=15
NQUAD=10

ROOT=${DIRPATH}FisheriesInsuranceModel
for a in $ANALYSES; do
  vals=$(values_for $a) || exit 1
  for v in $vals; do
    for case in $CASES; do
      for ((start = START_ID; start < START_ID + N_TOTAL; start += CHUNK)); do
        cmd="julia --threads=$PROCS $ROOT/src/run_bankruptcy.jl $LH $case --analysis=$a --design=$v --start=$start --N=$CHUNK --T=$T --Nkappa=$NKAPPA --Neta=$NETA --Nquad=$NQUAD $EXTRA"
        log=bankruptcy-$a-$case-$v-$start-StdOut
        if [ -n "$DRYRUN" ]; then
          echo "$cmd  -> $log"
        else
          hqsub -P $PROCS "$cmd" -r $log -q ceoas@$NODE
        fi
      done
    done
  done
done
