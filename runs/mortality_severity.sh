#!/bin/bash
# Analyses "mortality_severity_RA" and "mortality_severity_no_RA": intermediate life history, variable
# strike, no disaster relief, over a grid of the severity of high mortality events: low_survival, the
# fraction of the stock surviving a high mortality year (baseline 0.333; the mortality chain T is held at
# the default q = 0.025, P(stay high) = 0.5). 2 risk aversion settings x 2 insurance settings
# x 3 values = 12 jobs, on the CQLS HPC. Run from anywhere on the cluster:
#   bash runs/mortality_severity.sh [node] [RA|no_RA|both]   # default both
# Results: results/V2/mortality_severity_<RA|no_RA>/RA_intermidiate_<ins|noins>_norel_q<low_survival>/
#          (run_scenario.jl labels every analysis argument with the generic "_q" prefix)
# Logs:    scenario-mortality_severity_<RA|no_RA>-s<low_survival>-ins<0|1>-StdOut  (in the directory you run this from)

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

for R in $RISKS; do ANALYSIS=mortality_severity_$R
  for s in 0.2 0.333 0.5; do
    for ins in 0 1; do
      hqsub -P $PROCS "julia --threads=$PROCS ${DIRPATH}FisheriesInsuranceModel/src/run_scenario.jl $LH $ins $REL $NKAPPA $NETA $NS $NB $NDELTAB $NQUAD $MAXITER $ANALYSIS $s" \
        -r scenario-$ANALYSIS-s$s-ins$ins-StdOut -q ceoas@$NODE
    done
  done
done
