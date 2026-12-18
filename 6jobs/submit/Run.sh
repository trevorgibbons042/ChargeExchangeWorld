#!/bin/bash
# Submits pbs/Run.pbs, the sim, with one macro of 3mac (copied into build/ first: a finished run moves its macro into the run folder, the template stays).
# Usage: bash submit/Run.sh <macro in 3mac>, e.g. bash submit/Run.sh run_0.mac
MAC=$1
[ -n "$MAC" ] || { echo "usage: bash submit/Run.sh <macro in 3mac>"; exit 1; }
cd "$(dirname "$0")/.." || exit 1
T=$(find ../3mac -name "$MAC" | head -1)
[ -n "$T" ] || { echo "no $MAC under ../3mac"; exit 1; }
cp "$T" "../build/$MAC" || exit 1
qsub -N "Run_${MAC%.mac}" -v MAC="$MAC" pbs/Run.pbs
