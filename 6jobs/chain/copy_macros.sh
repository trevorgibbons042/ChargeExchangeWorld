#!/bin/bash
# copy_macros.sh DEST [debug]: copies the macros of 5rootMacros/ flat into DEST (a run folder), so a job calls them by bare name (run F9_PlotReconNew.cpp)
# and they include each other by bare name (#include "FitCore.h"). The subfolders of 5rootMacros/ only organise the repository. python/ is copied as DEST/python/.
# With the second argument debug, debug/ is copied as DEST/debug/ too (its macros include ../FitCore.h, the flat copy). The ACLiC builds (*_cpp.*) are left out.
SRC=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../5rootMacros" && pwd)
DEST=${1:?usage: copy_macros.sh DEST [debug]}
dirs=("$SRC"/hh/ "$SRC"/F/ "$SRC"/tmva/ "$SRC"/analysis/ "$SRC"/studies/ "$SRC"/python)
[ "$2" = debug ] && dirs+=("$SRC"/debug)
rsync -a --exclude __pycache__ --exclude "*_cpp.*" --exclude .DS_Store "${dirs[@]}" "$DEST"/
