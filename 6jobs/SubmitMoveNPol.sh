#!/bin/bash
# Splits the folders of build/root into N lists (round robin) and submits one MoveToNPol job per list. The running sims are kept.
# Usage: bash SubmitMoveNPol.sh [N jobs, default 8]; RESUME="folder ..." for half copied folders.
N=${1:-8}
KEEP=" errBudget_P0_100m errBudget_P1_100m "
cd "$(dirname "$0")" || exit 1
mkdir -p move_lists; rm -f move_lists/list_*.txt
i=0
for d in ../build/root/*/; do
  d=$(basename "$d"); [[ "$KEEP" == *" $d "* ]] && continue
  echo "$d" >> "move_lists/list_$((i % N)).txt"; i=$((i + 1))
done
for f in move_lists/list_*.txt; do
  k=$(basename "$f" .txt)
  qsub -N "Mv_$k" -o "$PWD/move_npol_$k.log" -v LISTFILE="$PWD/$f",RESUME="$RESUME" MoveToNPol.pbs
done
