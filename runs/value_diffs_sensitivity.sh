#!/bin/bash
# Welfare gain (% change in CE consumption) for the sensitivity figure
# figures/value_diff_sensitivity.jl: life history (variable_strike*), frequency of
# high mortality events (mortality_prob_*), their severity (mortality_severity_*) and persistence
# (mortality_persistence_*), and limit reference point (limit_ref_*),
# each with and without risk aversion. Only reads finished solves in results/V2/<analysis>/,
# so it runs locally (no hqsub). Run from anywhere:
#   bash runs/value_diffs_sensitivity.sh [extra run_value_diffs_V2.jl options]
#   DRYRUN=1 bash runs/value_diffs_sensitivity.sh   # print the commands only
#   RISK=no_RA bash runs/value_diffs_sensitivity.sh  # only the no_RA analyses (RA, no_RA or both; default both)
# Results: results/V2/value_diffs/<analysis>.csv (overwritten)

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
EXTRA="$@"
RISK=${RISK:-both}
case $RISK in
  RA|no_RA|both) ;;
  *) echo "RISK must be RA, no_RA or both, got '$RISK'" >&2; exit 1 ;;
esac

for a in variable_strike variable_strike_no_RA \
         mortality_prob_RA mortality_prob_no_RA \
         limit_ref_RA limit_ref_no_RA \
         mortality_severity_RA mortality_severity_no_RA \
         mortality_persistence_RA mortality_persistence_no_RA; do
  # variable_strike is the risk averse analysis without the _RA suffix
  [[ $a == *_no_RA ]] && r=no_RA || r=RA
  [[ $RISK == both || $RISK == "$r" ]] || continue
  cmd="julia --threads=auto $ROOT/src/run_value_diffs_V2.jl $a $EXTRA"
  if [ -n "$DRYRUN" ]; then
    echo "$cmd"
  else
    echo "######## $a"
    $cmd || { echo "value diffs failed for $a" >&2; exit 1; }
  fi
done
