#!/bin/zsh
# Misalignment chain at 0.1 mm with 1 seed (run inside build/root/<run>/). Drops stale ACLiC builds first.
rm -f PErrorBudget_cpp.* ReconAngleAll_cpp.*
exec zsh /lcrc/project/eic/tgibbons/G4ChargeExchange/6jobs/scans/misalign.sh 1 0.1
