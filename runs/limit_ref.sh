#!/bin/bash
# Analyses "limit_ref_RA" and "limit_ref_no_RA": intermediate life history, variable strike,
# no disaster relief, over a grid of the harvest control rule's limit reference point b_limit.
# 2 risk aversion settings x 2 insurance settings x 3 values of b_limit = 12 jobs, on the CQLS HPC.
# Run from anywhere on the cluster:
#   bash runs/limit_ref.sh [node] [RA|no_RA|both]   # default both; no_RA re-solves only the no_RA runs
# Results: results/V2/limit_ref_<RA|no_RA>/RA_intermidiate_<ins|noins>_norel_q<b_limit>/
#          (run_scenario.jl labels every analysis argument with the generic "_q" prefix)
# Logs:    scenario-limit_ref_<RA|no_RA>-blim<b_limit>-ins<0|1>-StdOut  (in the directory you run this from)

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
REL=0

# grids (same for every scenario so the results are comparable)
NKAPPA=20
NETA=15
NS=20
NB=15
NDELTAB=10
NQUAD=10
MAXITER=100

for R in $RISKS; do ANALYSIS=limit_ref_$R
  for blim in 0.2 0.1 0.05; do
    for ins in 0 1; do
      hqsub -P $PROCS "julia --threads=$PROCS ${DIRPATH}FisheriesInsuranceModel/src/run_scenario.jl $LH $ins $REL $NKAPPA $NETA $NS $NB $NDELTAB $NQUAD $MAXITER $ANALYSIS $blim" \
        -r scenario-$ANALYSIS-blim$blim-ins$ins-StdOut -q ceoas@$NODE
    done
  done
done
