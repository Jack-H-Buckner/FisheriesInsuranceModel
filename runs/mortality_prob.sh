#!/bin/bash
# Analyses "mortality_prob_RA" and "mortality_prob_no_RA": intermediate life history, variable strike,
# no disaster relief, over a grid of the probability q of moving from the low to the high mortality
# state (the high -> low probability is held at 0.5). 2 risk aversion settings x 2 insurance settings
# x 5 values of q = 20 jobs, on the CQLS HPC. Run from anywhere on the cluster:
#   bash runs/mortality_prob.sh [node] [RA|no_RA|both]   # default both; no_RA re-solves only the no_RA runs
# Results: results/V2/mortality_prob_<RA|no_RA>/RA_intermidiate_<ins|noins>_norel_q<q>/
# Logs:    scenario-mortality_prob_<RA|no_RA>-q<q>-ins<0|1>-StdOut  (in the directory you run this from)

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

for R in $RISKS; do ANALYSIS=mortality_prob_$R
  for q in 0.01 0.025 0.05 0.075 0.1; do
    for ins in 0 1; do
      hqsub -P $PROCS "julia --threads=$PROCS ${DIRPATH}FisheriesInsuranceModel/src/run_scenario.jl $LH $ins $REL $NKAPPA $NETA $NS $NB $NDELTAB $NQUAD $MAXITER $ANALYSIS $q" \
        -r scenario-$ANALYSIS-q$q-ins$ins-StdOut -q ceoas@$NODE
    done
  done
done
