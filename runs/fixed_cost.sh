#!/bin/bash
# Analysis "fixed_cost_no_RA": intermediate life history, variable strike, no disaster relief, no risk
# aversion, over a grid of the fixed cost c = -y0 (baseline 0.25 = -y0_no_RA; in units of mean fishing
# income). 2 insurance settings (ins, noins) x 3 values of c = 6 jobs, on the CQLS HPC.
# Run from anywhere on the cluster:
#   bash runs/fixed_cost.sh [node]
# Results: results/V2/fixed_cost_no_RA/RA_intermidiate_<ins|noins>_norel_q<c>/
#          (run_scenario.jl labels every analysis argument with the generic "_q" prefix)
# Logs:    scenario-fixed_cost_no_RA-c<c>-ins<0|1>-StdOut  (in the directory you run this from)
# Then the bankruptcy rates: bash runs/bankruptcy_fixed_cost.sh [node]

DIRPATH=/home/ceoas/bucknejo/github/
NODE=${1:-kawashiro05}
PROCS=20
LH=RA_intermidiate
REL=0
ANALYSIS=fixed_cost_no_RA

# grids (same for every scenario so the results are comparable; as runs/mortality_prob.sh)
NKAPPA=20
NETA=15
NS=20
NB=15
NDELTAB=10
NQUAD=10
MAXITER=100

for c in 0.1 0.25 0.4; do
  for ins in 0 1; do
    hqsub -P $PROCS "julia --threads=$PROCS ${DIRPATH}FisheriesInsuranceModel/src/run_scenario.jl $LH $ins $REL $NKAPPA $NETA $NS $NB $NDELTAB $NQUAD $MAXITER $ANALYSIS $c" \
      -r scenario-$ANALYSIS-c$c-ins$ins-StdOut -q ceoas@$NODE
  done
done
