#!/bin/bash -l
module load root
export LD_LIBRARY_PATH=/lcrc/project/eic/tgibbons/xxhash-install/lib:$LD_LIBRARY_PATH
G=/lcrc/group/eic/data/NPol/0.00000_Trevor
for t in $THICK; do for e in 25 50; do for n in 1 2 3 4 5 6; do
  d=$G/scan2trk_100m_${t}m/${e}GeV/${n}block
  [ -f $d/cuts/cut_angles_all.root ] || { echo "skip $d"; continue; }
  cd $d && ROOT_INCLUDE_PATH=/lcrc/project/eic/tgibbons/G4ChargeExchange/5rootMacros/hh root -l -b -q /lcrc/project/eic/tgibbons/G4ChargeExchange/5rootMacros/studies/CutTubeScan.cpp\(\"/lcrc/group/eic/data/NPol/0.00000_Trevor/cut_scans/tubescan/${t}_${e}_${n}.csv\"\) > /dev/null 2>&1 && echo ok $d || echo FAIL $d
done; done; done
