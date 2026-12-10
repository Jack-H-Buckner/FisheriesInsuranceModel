#!/bin/bash
# Analyses "index_RA" and "index_no_RA": the index insurance contract (src/model_index.jl),
# intermediate life history, no disaster relief, over a sweep of contract designs
# (precision pr, recall re) read from parameters/V2/analyses/index_sweep.csv. The sweep has two arms:
#   iso_premium   re = pr: the payout rate stays at p_low, so the price is fixed and only hedge
#                 quality varies
#   full_coverage re = 1:  every mortality event is covered and lower precision buys that
#                 coverage with false positives, so only the price varies
# over pr in {1, 0.75, 0.6, 0.5, 0.42, 0.333}; the perfect index (1, 1) belongs to both arms and is
# solved once. Without insurance every design solves the same problem, so the uninsured baseline is
# submitted once per risk setting (as pr = re = 1).
# 2 risk settings x (11 insured designs + 1 uninsured) = 24 jobs, on the CQLS HPC.
# Run from anywhere on the cluster:
#   bash runs/index.sh [node] [RA|no_RA|both]   # default both; no_RA re-solves only the no_RA runs
#   DRYRUN=1 bash runs/index.sh kawashiro05 no_RA   # print the jobs without submitting them
# Results: results/V2/index_<RA|no_RA>/RA_intermidiate_<ins|noins>_norel_q<pr>_<re>/
#          (sol.jld2, simulation.png, value_function.png, index_contract.toml)
# Logs:    scenario-index_<RA|no_RA>-pr<pr>-re<re>-ins<0|1>-StdOut  (in the directory you run this from)

DIRPATH=/home/ceoas/bucknejo/github/
NODE=${1:-kawashiro05}
RISK=${2:-both} # risk setting(s) to submit: RA, no_RA or both
case $RISK in
  RA|no_RA) RISKS=$RISK ;;
  both)     RISKS="RA no_RA" ;;
  *) echo "risk setting must be RA, no_RA or both, got '$RISK'" >&2; exit 1 ;;
esac
PROCS=20
LH=RA_intermidiate
REL=0 # the index contract has no relief variant

# grids (same as the other V2 analyses, so the results are comparable)
NKAPPA=20
NETA=15
NS=20
NB=15
NDELTAB=10
NQUAD=10
MAXITER=100

ROOT=${DIRPATH}FisheriesInsuranceModel
SWEEP=$ROOT/parameters/V2/analyses/index_sweep.csv
if [ ! -f "$SWEEP" ]; then
  echo "sweep file not found: $SWEEP" >&2
  exit 1
fi

# submit <analysis> <pr> <re> <insurance 0|1>
submit() {
  cmd="julia --threads=$PROCS $ROOT/src/run_scenario.jl $LH $4 $REL $NKAPPA $NETA $NS $NB $NDELTAB $NQUAD $MAXITER $1 $2 $3"
  log=scenario-$1-pr$2-re$3-ins$4-StdOut
  if [ -n "$DRYRUN" ]; then
    echo "$cmd  -> $log"
  else
    # stdin from /dev/null so hqsub cannot read the sweep lines meant for the loop below
    hqsub -P $PROCS "$cmd" -r $log -q ceoas@$NODE < /dev/null
  fi
}

for R in $RISKS; do ANALYSIS=index_$R
  submit $ANALYSIS 1.0 1.0 0 # uninsured baseline, once per risk setting
  tail -n +2 "$SWEEP" | while IFS=, read -r arm pr re; do
    submit $ANALYSIS $pr $re 1
  done
done
