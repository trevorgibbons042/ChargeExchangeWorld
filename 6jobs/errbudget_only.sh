#!/bin/zsh
# Rerun only PErrorBudget in a run folder (run inside build/root/<run>/). Drops the ACLiC build first so a newer macro always recompiles.
rm -f PErrorBudget_cpp.*
t0=$SECONDS
root -l -b -q "PErrorBudget.cpp${ACLIC-+O}" || exit 1
echo ">>> PErrorBudget took $((SECONDS-t0)) s"
