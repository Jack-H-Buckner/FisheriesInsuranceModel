#!/bin/bash
# Analyses "spline_RA" and "spline_no_RA": linear vs cubic B-spline interpolation of the value function
# on the full production grids. Intermediate life history, variable strike (ξ*b_t), insurance, no
# disaster relief. 2 risk aversion settings x 2 spline orders = 4 jobs on the CQLS HPC.
# The cubic solves repeat RA_intermidiate_ins_norel of variable_strike / variable_strike_no_RA, solved
# again here so both orders come from the same code. Run from anywhere on the cluster:
#   bash runs/spline_order.sh [node]
# Results: results/V2/spline_<RA|no_RA>/RA_intermidiate_ins_norel_q<linear|cubic>/
# Logs:    scenario-spline_<RA|no_RA>-<linear|cubic>-StdOut  (in the directory you run this from)

DIRPATH=/home/ceoas/bucknejo/github/
NODE=${1:-kawashiro05}
PROCS=20
LH=RA_intermidiate
INS=1
REL=0

# grids (the production grids of runs/variable_strike.sh)
NKAPPA=20
NETA=15
NS=20
NB=15
NDELTAB=10
NQUAD=10
MAXITER=100

for ANALYSIS in spline_RA spline_no_RA; do
  for order in linear cubic; do
    hqsub -P $PROCS "julia --threads=$PROCS ${DIRPATH}FisheriesInsuranceModel/src/run_scenario.jl $LH $INS $REL $NKAPPA $NETA $NS $NB $NDELTAB $NQUAD $MAXITER $ANALYSIS $order" \
      -r scenario-$ANALYSIS-$order-StdOut -q ceoas@$NODE
  done
done
