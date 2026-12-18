#!/bin/bash
# Analyses "mortality_persistence_RA" and "mortality_persistence_no_RA": intermediate life history,
# variable strike, no disaster relief, over a grid of the persistence of high mortality events: p_stay,
# the probability of staying in the high mortality state (baseline 0.5; mean event length 1/(1-p_stay)).
# The onset probability is held at q = 0.025, so the long-run share of bad years rises with p_stay.
# 2 risk aversion settings x 2 insurance settings x 3 values = 12 jobs, on the CQLS HPC.
# Run from anywhere on the cluster:
#   bash runs/mortality_persistence.sh [node] [RA|no_RA|both]   # default both
# Results: results/V2/mortality_persistence_<RA|no_RA>/RA_intermidiate_<ins|noins>_norel_q<p_stay>/
#          (run_scenario.jl labels every analysis argument with the generic "_q" prefix)
# Logs:    scenario-mortality_persistence_<RA|no_RA>-ps<p_stay>-ins<0|1>-StdOut  (in the directory you run this from)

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

# grids (same for every scenario so the results are comparable; as runs/mortality_prob.sh)
NKAPPA=20
NETA=15
NS=20
NB=15
NDELTAB=10
NQUAD=10
MAXITER=100

for R in $RISKS; do ANALYSIS=mortality_persistence_$R
  for ps in 0.25 0.5 0.75; do
    for ins in 0 1; do
      hqsub -P $PROCS "julia --threads=$PROCS ${DIRPATH}FisheriesInsuranceModel/src/run_scenario.jl $LH $ins $REL $NKAPPA $NETA $NS $NB $NDELTAB $NQUAD $MAXITER $ANALYSIS $ps" \
        -r scenario-$ANALYSIS-ps$ps-ins$ins-StdOut -q ceoas@$NODE
    done
  done
done
