#!/bin/bash
SRC=/lcrc/project/eic/tgibbons/G4ChargeExchange/build/root
DST=/lcrc/group/eic/data/NPol/0.00000_Trevor
for d in bgrej_test100 errBudget_P0_100m errBudget_P07_100m; do
  [ -e $DST/$d ] && { echo "SKIP $d (dest exists)"; continue; }
  echo "$(date) copy $d"
  rsync -a $SRC/$d $DST/ || { echo "FAIL rsync $d"; continue; }
  sn=$(find $SRC/$d -type f | wc -l); dn=$(find $DST/$d -type f | wc -l)
  sb=$(du -sb $SRC/$d | cut -f1); db=$(du -sb $DST/$d | cut -f1)
  echo "$d files $sn/$dn bytes $sb/$db"
  if [ "$sn" = "$dn" ] && [ "$sb" = "$db" ]; then rm -rf $SRC/$d && echo "DONE $d moved"; else echo "MISMATCH $d, source kept"; fi
done
echo "$(date) all finished"
