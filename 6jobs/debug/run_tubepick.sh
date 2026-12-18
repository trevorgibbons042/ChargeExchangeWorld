# Tube debug of 4 events picked by their angle miss: debug/PickTubeEvents.cpp writes tube_picks.txt (2 events whose CE recon block angle is close to the physics list angle, 2 that are far), then debug/PlotTubeDebug.cpp draws each into tube_debug/tube_debug_<event>.pdf.
# Needs the raw output0_t*.root of the run (PlotTubeDebug reads TrackerHitsAll) and cuts/cut_angles_all.root, cuts/cut_CE.root. The macros with debug/ must be in the run folder (the pbs/Analysis.pbs rsync leaves debug/ out): rsync -a 5rootMacros/ <run folder>/
# Submit: qsub -v RUN=<run folder in build/root>,SCRIPT=run_tubepick.sh pbs/Analysis.pbs
export ANA_NTHREADS=${NCPUS:-$(nproc)}
root -l -b -q 'debug/PickTubeEvents.cpp' || exit 1
for e in $(cat tube_picks.txt); do root -l -b -q "debug/PlotTubeDebug.cpp($e)"; done
ls tube_debug
