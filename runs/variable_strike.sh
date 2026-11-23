#!/bin/bash
# Analysis "variable_strike": strike = ξ * b_t, the current biomass (parameters/V2/analyses/variable_strike.jl).
# Submits the 12 scenarios: 3 life histories x {no insurance, insurance} x {no relief, relief}
# on the CQLS HPC. Run from anywhere on the cluster:  bash runs/variable_strike.sh [node]
# Results: results/V2/variable_strike/<LH>_<ins|noins>_<rel|norel>/
# Logs:    scenario-variable_strike-<LH>-ins<0|1>-rel<0|1>-StdOut  (in the directory you run this from)

ANALYSIS=variable_strike
DIRPATH=/home/ceoas/bucknejo/github/
NODE=${1:-kawashiro05}
PROCS=20

# grids (same for every scenario so the results are comparable)
NKAPPA=20
NETA=15
NS=20
NB=15
NDELTAB=10
NQUAD=10
MAXITER=100

for lh in RA_short RA_intermidiate RA_long; do
  for ins in 0 1; do
    for rel in 0 1; do
      hqsub -P $PROCS "julia --threads=$PROCS ${DIRPATH}FisheriesInsuranceModel/src/run_scenario.jl $lh $ins $rel $NKAPPA $NETA $NS $NB $NDELTAB $NQUAD $MAXITER $ANALYSIS" \
        -r scenario-$ANALYSIS-$lh-ins$ins-rel$rel-StdOut -q ceoas@$NODE
    done
  done
done
