# run_all.sh without ReconAngleAll.cpp: reuses the cuts/cut_angles_all.root already in the run folder (run it once with run_all.sh first)

source ./run_lib.sh # run <macro>: times it, ACLiC or interpreted, retries in the other mode on Failed to materialize symbols

if [ ! -f cuts/cut_angles_all.root ]; then
    echo "cuts/cut_angles_all.root missing: run ReconAngleAll.cpp (run_all.sh) first"
    exit 1
fi

NCPU=${NCPUS:-$(nproc 2>/dev/null || sysctl -n hw.ncpu)}

sh preflight.sh || exit 1 # ROOT features, compile test, writable cuts/ plots/, disk; PREFLIGHT=0 skips
export PREFLIGHT_DONE=1 # plot.sh below does not repeat it

export ANA_NTHREADS=$NCPU
run 'CutPlots.cpp("events")' || { echo "!!! CutPlots events failed, chain stopped"; exit 1; } # rewrites the cut files cuts/cut_*.root (CutFiles.h)

# Default run: only the P fit (F9_PlotReconNew), the error budget (F8_TrackerFits, PErrorBudget) and what they read (cut_angles_all.root, cut_CE.root). CutPlots count and CalcAPandT are not read by them: they run only with ALL_PLOTS=1.
if [ -n "${ALL_PLOTS:-}" ]; then
# CutPlots count needs only the CutPlots events output, CalcAPandT only the angles: two chains side by side, half of the cores each
# Not 50/50: count is the short one, so it gets an eighth of the cores (at least 1) and CalcAPandT the rest. COUNT_THREADS / APT_THREADS override.
COUNT_THREADS=${COUNT_THREADS:-$(( NCPU / 8 > 0 ? NCPU / 8 : 1 ))}
APT_THREADS=${APT_THREADS:-$(( NCPU - COUNT_THREADS > 0 ? NCPU - COUNT_THREADS : 1 ))}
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
zsh plot.sh
plot_status=$? # the exit status of the job is the one of plot.sh, not of the rm -f below
# the all-recon-particles cut file is only read by the 3D plots (plot.sh just drew them), the biggest file of the run after cut_angles_all.root: dropped by default
rm -f cuts/cut_Plot3DAllPart.root
exit $plot_status
