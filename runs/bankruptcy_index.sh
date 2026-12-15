#!/bin/bash
# Bankruptcy rates across the index insurance designs, for the no risk aversion solves of analysis
# "index_no_RA" (runs/index.sh must have finished: this only simulates the saved policies).
# (11 insured designs from parameters/V2/analyses/index_sweep.csv + the uninsured baseline) x CHUNKS
# jobs on the CQLS HPC; each job simulates trajectory ids start..start+CHUNK-1 of one arm
# (src/run_bankruptcy.jl). The joint (mortality, payout) draw gives the same mortality outcome as
# the 2x2 chain (index_contracts.jl, draw_joint), so trajectory i has the same stock and mortality
# path in every design and in the baseline: the arms are paired by id when merged.
#
# Run from anywhere on the cluster:
#   bash runs/bankruptcy_index.sh [node] [extra run_bankruptcy.jl options]
#   bash runs/bankruptcy_index.sh kawashiro05 --quick     # plumbing check first, ~3 min per job
#   DRYRUN=1 bash runs/bankruptcy_index.sh                 # print the jobs without submitting them
# then, wherever the parts are:
#   julia src/merge_bankruptcy_V2.jl --analysis=index_no_RA     (add --quick after a --quick run)
#
# Parts:   results/V2/bankruptcy/index_no_RA/parts/RA_intermidiate_<ins|noins>_norel_q<pr>_<re>_<start>.csv
# Results: manuscript/bankruptcy_index_no_RA.csv and ..._contrasts.csv
#          (contrasts: each design - the uninsured baseline)
# Logs:    bankruptcy-index-<ins|noins>-<pr>_<re>-<start>-StdOut  (in the directory you run this from)

ANALYSIS=index_no_RA
DIRPATH=/home/ceoas/bucknejo/github/
NODE=${1:-kawashiro05}
shift
EXTRA="$@"
PROCS=20
LH=RA_intermidiate

N_TOTAL=1000   # trajectories per arm
CHUNK=250      # trajectories per job
T=250          # years per trajectory (censoring horizon)
if [[ " $EXTRA " == *" --quick "* ]]; then
  N_TOTAL=20; CHUNK=20; T=40   # one tiny job per arm
fi

# grids of the solve (runs/index.sh); the state grids are read from sol.jld2
NKAPPA=20
NETA=15
NQUAD=10

ROOT=${DIRPATH}FisheriesInsuranceModel
SWEEP=$ROOT/parameters/V2/analyses/index_sweep.csv
if [ ! -f "$SWEEP" ]; then
  echo "sweep file not found: $SWEEP" >&2
  exit 1
fi

# submit <case> <pr> <re>: every chunk of one arm
submit() {
  for ((start = 1; start <= N_TOTAL; start += CHUNK)); do
    cmd="julia --threads=$PROCS $ROOT/src/run_bankruptcy.jl $LH $1 --analysis=$ANALYSIS --design=$2_$3 --start=$start --N=$CHUNK --T=$T --Nkappa=$NKAPPA --Neta=$NETA --Nquad=$NQUAD $EXTRA"
    log=bankruptcy-index-${1%%_*}-$2_$3-$start-StdOut
    if [ -n "$DRYRUN" ]; then
      echo "$cmd  -> $log"
    else
      # stdin from /dev/null so hqsub cannot read the sweep lines meant for the loop below
      hqsub -P $PROCS "$cmd" -r $log -q ceoas@$NODE < /dev/null
    fi
  done
}

submit noins_norel 1.0 1.0 # uninsured baseline (runs/index.sh solves it once, as pr = re = 1)
tail -n +2 "$SWEEP" | while IFS=, read -r arm pr re; do
  submit ins_norel $pr $re
done
