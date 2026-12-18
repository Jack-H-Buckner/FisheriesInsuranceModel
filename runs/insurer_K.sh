#!/bin/bash
# Analyses "insurer_K_RA" and "insurer_K_no_RA": intermediate life history, variable strike, no
# disaster relief, over a grid of the insurer's fixed participation cost K: half the baseline, the
# baseline (0.0125, parameters/V2/insurer_capital_model.jl) and twice the baseline.
# 2 risk aversion settings x 2 insurance settings x 3 values of K = 12 jobs, on the CQLS HPC.
# (K only enters the premiums, so the uninsured solves should match across K; they are kept so each
# value has its own paired reference, as in the other sweeps.)
# Run from anywhere on the cluster:
#   bash runs/insurer_K.sh [node] [RA|no_RA|both]   # default both
# Results: results/V2/insurer_K_<RA|no_RA>/RA_intermidiate_<ins|noins>_norel_q<K>/
#          (run_scenario.jl labels every analysis argument with the generic "_q" prefix)
# Logs:    scenario-insurer_K_<RA|no_RA>-K<K>-ins<0|1>-StdOut  (in the directory you run this from)
# Loading curves for these K (no solve needed): julia --project=. figures/loading_by_stock_K.jl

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

for R in $RISKS; do ANALYSIS=insurer_K_$R
  for K in 0.00625 0.0125 0.025; do
    for ins in 0 1; do
      hqsub -P $PROCS "julia --threads=$PROCS ${DIRPATH}FisheriesInsuranceModel/src/run_scenario.jl $LH $ins $REL $NKAPPA $NETA $NS $NB $NDELTAB $NQUAD $MAXITER $ANALYSIS $K" \
        -r scenario-$ANALYSIS-K$K-ins$ins-StdOut -q ceoas@$NODE
    done
  done
done
