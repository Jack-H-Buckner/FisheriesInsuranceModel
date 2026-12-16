#!/bin/bash
# Pull finished HPC results to this machine for one or more runs/*.sh scripts. Run locally:
#   bash runs/sync_results.sh <run> [<run> ...]      e.g.  bash runs/sync_results.sh index spline_order
#   bash runs/sync_results.sh all                     every run script below
#   DRYRUN=1 bash runs/sync_results.sh index          list what would change, copy nothing
#   HPC=user@host bash runs/sync_results.sh index     login host (default below)
#
# results/ is not in git, so a local file that the pull would replace is first moved to
# results/.sync_backup/<timestamp>/ (rsync --backup-dir); nothing local is ever deleted.
# Plots (*.png) and logs (*-StdOut) come along with the solves; pass NOPNG=1 to skip plots.

HPC=${HPC:-bucknejo@hpc.ceoas.oregonstate.edu}
REMOTE_ROOT=${REMOTE_ROOT:-/home/ceoas/bucknejo/github/FisheriesInsuranceModel}
LOCAL_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# run script -> folders under results/V2 it writes (see each script's "Results:" line)
dirs_for() {
  case $1 in
    bankruptcy_no_RA)      echo "bankruptcy/variable_strike_no_RA" ;;
    bankruptcy_index)      echo "bankruptcy/index_no_RA" ;;
    bankruptcy_mortality)  echo "bankruptcy/mortality_prob_no_RA bankruptcy/mortality_severity_no_RA bankruptcy/mortality_persistence_no_RA" ;;
    borrowing_rate)        echo "borrowing_rate_RA borrowing_rate_no_RA" ;;
    fixed_strike)          echo "fixed_strike" ;;
    index)                 echo "index_RA index_no_RA" ;;
    limit_ref)             echo "limit_ref_RA limit_ref_no_RA" ;;
    mortality_prob)        echo "mortality_prob_RA mortality_prob_no_RA" ;;
    mortality_severity)    echo "mortality_severity_RA mortality_severity_no_RA" ;;
    mortality_persistence) echo "mortality_persistence_RA mortality_persistence_no_RA" ;;
    spline_order)          echo "spline_RA spline_no_RA" ;;
    variable_strike)       echo "variable_strike" ;;
    variable_strike_no_RA) echo "variable_strike_no_RA" ;;
    value_diffs_sensitivity)
      echo "value_diffs_sensitivity runs locally; nothing to sync" >&2 ;;
    *) echo "unknown run '$1'" >&2; return 1 ;;
  esac
}
ALL="bankruptcy_no_RA bankruptcy_index bankruptcy_mortality borrowing_rate fixed_strike index limit_ref mortality_prob mortality_severity mortality_persistence spline_order variable_strike variable_strike_no_RA"

if [ $# -eq 0 ]; then
  echo "usage: bash runs/sync_results.sh <run>... | all   (runs: $ALL)" >&2
  exit 1
fi
[ "$1" == "all" ] && set -- $ALL

OPTS=(-avz --backup --backup-dir="$LOCAL_ROOT/results/.sync_backup/$(date +%Y%m%d-%H%M%S)")
[ -n "$DRYRUN" ] && OPTS+=(--dry-run)
[ -n "$NOPNG" ] && OPTS+=(--exclude='*.png')

status=0
for run in "$@"; do
  dirs=$(dirs_for "$run") || { status=1; continue; }
  for d in $dirs; do
    echo "== $run: results/V2/$d"
    mkdir -p "$LOCAL_ROOT/results/V2/$d"
    rsync "${OPTS[@]}" "$HPC:$REMOTE_ROOT/results/V2/$d/" "$LOCAL_ROOT/results/V2/$d/" || status=1
  done
  if [ "$run" == "bankruptcy_no_RA" ]; then
    echo "   then merge locally:  julia src/merge_bankruptcy_V2.jl"
  elif [ "$run" == "bankruptcy_index" ]; then
    echo "   then merge locally:  julia src/merge_bankruptcy_V2.jl --analysis=index_no_RA"
  elif [ "$run" == "bankruptcy_mortality" ]; then
    for a in mortality_prob_no_RA mortality_severity_no_RA mortality_persistence_no_RA; do
      echo "   then merge locally:  julia src/merge_bankruptcy_V2.jl --analysis=$a"
    done
  fi
done
exit $status
