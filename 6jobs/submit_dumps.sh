#!/bin/bash
# Submits debug/DumpPhiMiss.cpp (run_dumpphimiss.sh) for every scan2trk and scan4trk run that has its 8_megaCutTube result and no phi_miss_tracks.csv yet. At most 55 jobs of mine are in the queue at a time.
export PATH=$PATH:/opt/pbs/bin
R=/lcrc/project/eic/tgibbons/G4ChargeExchange; B=/lcrc/group/eic/data/NPol/0.00000_Trevor
cd $R/6jobs
n=0
for S in scan2trk scan4trk; do for t in 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8; do for E in 25 50; do for b in 2 3 4 5 6 7 8; do
  p=${S}_100m_${t}m/${E}GeV/${b}block
  if [ -f $B/$p/plots/6_ReconNew_1/8_megaCutTube/scan_stats.csv ]; then d=$B/$p; run=../../../../../../group/eic/data/NPol/0.00000_Trevor/$p
  else continue; fi
  [ -f $d/phi_miss_tracks.csv ] && continue
  while [ "$(qstat -u tgibbons | tail -n +6 | wc -l)" -ge 55 ]; do sleep 60; done
  rsync -a --exclude __pycache__ --exclude CLAUDE.md $R/5rootMacros/ $d/ && cp run_dumpphimiss.sh $d/
  qsub -N dq_${S#scan}_${t}_${E}_${b} -m n -l walltime=00:30:00 -q backfill -v RUN=$run,SCRIPT=run_dumpphimiss.sh Analysis.pbs > /dev/null && n=$((n+1))
done; done; done; done
echo "submitted $n"
