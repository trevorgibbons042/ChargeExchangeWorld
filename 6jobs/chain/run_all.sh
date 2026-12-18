#source ~/.zshrc

source ./run_lib.sh # run <macro>: times it, ACLiC or interpreted, retries in the other mode on Failed to materialize symbols

NCPU=${NCPUS:-$(nproc 2>/dev/null || sysctl -n hw.ncpu)}

sh preflight.sh || exit 1 # ROOT features, compile test, writable cuts/ plots/, disk; PREFLIGHT=0 skips
export PREFLIGHT_DONE=1 # plot.sh below does not repeat it

# Compile the plot macros in the background (ACLiC, nice) while the chain below runs, so the compile step of plot.sh finds them up to date. Only loads and compiles, runs nothing. Same list and mode as plot.sh. Not with ACLIC= (interpreted).
# CalcAPandT is compiled by its own background job (it has no plot step): the chain waits for it before the side-by-side lanes. CutPlots is not on the list: run 'CutPlots.cpp("events")' below compiles it in the foreground, and two ACLiC builds of one .so at once can leave a truncated library.
# Round 4 (D2): CutPlots is built in the background too, by its own job, and waited before 'CutPlots.cpp("events")' below (never two builds of one .so: nothing else builds CutPlots, plot.sh skips its compile with PLOT_COMPILED). Saves the foreground build (up to about 45 s, unmeasured). CUTPLOTS_BG=0 turns it off.
comp_pid=
cap_pid=
cut_pid=
if [ "${ACLIC-+O}" != "" ]; then
    if [ "${CUTPLOTS_BG:-1}" != 0 ]; then
        nice -n 10 root -l -b -q -e ".L CutPlots.cpp${ACLIC-+O}" > /dev/null 2>&1 &
        cut_pid=$!
    fi
    if [ -n "${ALL_PLOTS:-}" ]; then # CalcAPandT is only run with ALL_PLOTS=1 (below)
        nice -n 10 root -l -b -q -e ".L CalcAPandT.cpp${ACLIC-+O}" > /dev/null 2>&1 &
        cap_pid=$!
    fi
    {
        for m in ${ALL_PLOTS:+F1_2_Plot3D F3_ReconCalcVals F4_CEBlock F5_FomCalc F7_SecondaryCE} F8_TrackerFits PErrorBudget F9_PlotReconNew ${USE_BDT:+F10_BDTCuts}; do
            nice -n 10 root -l -b -q -e ".L $m.cpp${ACLIC-+O}" > /dev/null 2>&1
        done
    } &
    comp_pid=$!
fi

mkdir -p cuts # every cut_*.root and the KE cut lists
export ANA_NTHREADS=$NCPU
# One after the other, all the cores each: ReconAngleAll alone on 8 threads took 39 s and CutPlots count (it reads only cut_CE.root) 4 s, against 61 s for the two side by side on half of the cores each
# ReconAngleAll reads only the sim output, so it goes first; CutPlots count needs the cut_CE.root of CutPlots events
# A failed ReconAngleAll or CutPlots events stops the chain: everything after reads their output
run 'ReconAngleAll.cpp' || { echo "!!! ReconAngleAll.cpp failed, chain stopped"; exit 1; }
[ -n "$cut_pid" ] && wait $cut_pid # the background build of CutPlots (started at the top): built long before ReconAngleAll ends; a failed build is simply redone by run below
run 'CutPlots.cpp("events")' || { echo "!!! CutPlots events failed, chain stopped"; exit 1; } # writes the cut files cuts/cut_*.root (CutFiles.h)
# Default run: only what the P fit (F9_PlotReconNew), the error budget (F8_TrackerFits, PErrorBudget) and what they read need: ReconAngleAll (cut_angles_all.root) and CutPlots events (cut_CE.root).
# CutPlots count (CE counts per block, for the CE block plots) and CalcAPandT (beam_errors.csv, cut_APandT.root, for the other plots) are not read by them: they run only with ALL_PLOTS=1, as the other plot lanes of plot.sh.
if [ -n "${ALL_PLOTS:-}" ]; then
# CutPlots count needs only the CutPlots events output, CalcAPandT only the angles: two chains side by side, half of the cores each (as run_norecon.sh)
# Not 50/50: count is the short one (4 s on 8 threads), so it gets an eighth of the cores (at least 1) and CalcAPandT the rest. COUNT_THREADS / APT_THREADS override.
COUNT_THREADS=${COUNT_THREADS:-$(( NCPU / 8 > 0 ? NCPU / 8 : 1 ))}
APT_THREADS=${APT_THREADS:-$(( NCPU - COUNT_THREADS > 0 ? NCPU - COUNT_THREADS : 1 ))}
[ -n "$cap_pid" ] && wait $cap_pid # the background compile of CalcAPandT, started long before: never two builds of one .so
ANA_NTHREADS=$COUNT_THREADS run 'CutPlots.cpp("count")' &
count_pid=$!
{
    ANA_NTHREADS=$APT_THREADS run 'CalcAPandT.cpp' # the detector KE trees of cut_APandT.root
} &
apt_pid=$!
chain_status=0
wait $count_pid || chain_status=1
wait $apt_pid || chain_status=1
[ $chain_status -ne 0 ] && { echo "!!! CutPlots count or CalcAPandT failed"; exit 1; }
fi # ALL_PLOTS
unset ANA_NTHREADS
[ -n "$comp_pid" ] && wait $comp_pid # the background compile of the plot macros, before plot.sh
[ -n "$comp_pid" ] && export PLOT_COMPILED=1 # plot.sh skips its own compile step (same list, already up to date)
zsh plot.sh
plot_status=$? # the exit status of the job is the one of plot.sh, not of the rm -f below
# the all-recon-particles cut file is only read by the 3D plots (plot.sh just drew them), the biggest file of the run after cut_angles_all.root: dropped by default
rm -f cuts/cut_Plot3DAllPart.root
exit $plot_status
