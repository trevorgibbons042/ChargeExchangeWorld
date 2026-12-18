#!/bin/bash
# Moves finished run folders from build/root to NPol/0.00000_Trevor without the raw sim output (output*.root), which is deleted.
# Usage: bash MoveToNPol.sh <file with one folder name per line>; submitted as several jobs by SubmitMoveNPol.sh.
# Per folder: rsync without output*.root, verify with a dry run, then delete the source folder (raw files included).
# RESUME (space separated names) are folders an earlier try half copied; their raw files at the destination are removed first.
SRC=/lcrc/project/eic/tgibbons/G4ChargeExchange/build/root
DST=/lcrc/group/eic/data/NPol/0.00000_Trevor
RESUME=" $RESUME "
cd "$SRC" || exit 1
while read -r d; do
  [ -n "$d" ] || continue
  [ -d "$d" ] && [ ! -L "$d" ] || { echo "skip missing or symlink $d"; continue; }
  if [ -e "$DST/$d" ] && [[ "$RESUME" != *" $d "* ]]; then echo "skip exists at destination $d"; continue; fi
  [[ "$RESUME" == *" $d "* ]] && rm -f "$DST/$d"/output*.root
  echo "copy $d"
  rsync -a --exclude 'output*.root' "$d/" "$DST/$d/" || { echo "FAILED rsync $d"; continue; }
  if [ -z "$(rsync -a -n -i --exclude 'output*.root' "$d/" "$DST/$d/")" ]; then rm -rf "$SRC/$d" && echo "moved $d"; else echo "VERIFY FAILED $d, source kept"; fi
done < "$1"
echo done
