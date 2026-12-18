source ~/.zshrc

source ./run_lib.sh # run <macro>: times it, ACLiC or interpreted, retries in the other mode on Failed to materialize symbols

sh preflight.sh || exit 1 # skipped when run_all.sh already ran it (PREFLIGHT_DONE) or with PREFLIGHT=0
# Cores: CutPlots runs with all of them, each of the 4 lanes with a quarter (the macros read ANA_NTHREADS through NThreads(), FitCore.h).
# PLOT_PIPELINE=1: the macros skip BoxAndCropPlots (FitCore.h), the python steps below run once after every lane.
export PLOT_PIPELINE=1
NCPU=${NCPUS:-$(nproc 2>/dev/null || sysctl -n hw.ncpu)}
export ANA_NTHREADS=$NCPU
# Most root processes started at once by the compile step. The cap applies on the Mac only; elsewhere (LCRC) 1000 means no cap in practice. PLOT_MAXJOBS overrides it.
if [[ $(uname) == Darwin ]]; then MAXJOBS=${PLOT_MAXJOBS:-$(( NCPU / 2 > 0 ? NCPU / 2 : 1 ))}; else MAXJOBS=${PLOT_MAXJOBS:-1000}; fi

total=$SECONDS
# Compile every macro once, at the same time, before the lanes (ACLiC): two lanes never build the same .so, and the lanes skip the dependency check. Not with ACLIC= (interpreted).
if [ "${ACLIC-+O}" != "" ] && [ -z "${PLOT_COMPILED:-}" ]; then # PLOT_COMPILED: run_all.sh already compiled them
    nc=0
    for m in ${ALL_PLOTS:+CutPlots F1_2_Plot3D F3_ReconCalcVals F4_CEBlock F5_FomCalc F7_SecondaryCE} F8_TrackerFits PErrorBudget F9_PlotReconNew ${USE_BDT:+F10_BDTCuts}; do
        nice -n 10 root -l -b -q -e ".L $m.cpp${ACLIC-+O}" > /dev/null 2>&1 &
        (( ++nc % MAXJOBS == 0 )) && wait
    done
    wait
    echo ">>> compile step took $((SECONDS - total)) s"
fi

# The error budget first, with all the cores: F8_TrackerFits.cpp gives plots/8_trackerfits/track_purity.csv (Dtrack), PErrorBudget.cpp plots/11_errorBudget (P_table.md, P_result.csv that F9_PlotReconNew.cpp prints on the total recon fit of 8_megaCutTube). PErrorBudget skips itself when cuts/cut_angles_all.root is missing.
run 'F8_TrackerFits.cpp'
run 'PErrorBudget.cpp'

export ANA_NTHREADS=$(( NCPU / 4 > 0 ? NCPU / 4 : 1 )) # 5 lanes below, the cores are still split by 4

# Lanes run at the same time. A lane holds the macros that write into the same plots/ folders (stats.csv and fit_values.csv are
# truncated per folder) or read another's csv files, in order; no two lanes share a folder.
# Default: only F9_PlotReconNew (plots/6_ReconNew_1). The lanes of the other plot macros run with ALL_PLOTS=1.
if [ -n "${ALL_PLOTS:-}" ]; then
{ # 1_position, 2_energy: the three groups of Plot3D (P3_SUB 0 to 2, F1_2_Plot3D.cpp) side by side
    for sub in 0 1 2; do (export P3_SUB=$sub; run 'F1_2_Plot3D.cpp') & done
    wait
} &
{ # 4_CEblock
    run 'F4_CEBlock.cpp(50, 180, "fDEnergy")' # the block position and CE plots of plots/4_CEblock
} &
{ # 3_ReconCalcVals (CE truth vs recon, cuts/cut_APandT.root) and 5_fomCalc (FOM and purity per theta bin, cuts/cut_angles_all.root), no cuts
    run 'F3_ReconCalcVals.cpp("fDEnergy")'
    run 'F5_FomCalc.cpp'
} &
run 'F7_SecondaryCE.cpp' & # CE of the beam neutron vs the secondary neutrons by creator, plots/7_secondaryCE
fi
# F9 lane threads: F9_THREADS overrides. The default is a quarter of the cores because F9 can die out of memory on a 100 GB cut_angles_all.root; run a test on a finished folder before raising it.
# F9 alone (no ALL_PLOTS, no other lane) gets all the cores: the quarter only keeps 4 lanes from sharing the node. The OOM above dates from the AddFriend days (gone, CLAUDE.md); plot.sh below still stops loudly when scan_stats.csv is missing.
if [ -n "${ALL_PLOTS:-}" ]; then F9_THREADS=${F9_THREADS:-$ANA_NTHREADS}; else F9_THREADS=${F9_THREADS:-$(( NCPU < 32 ? NCPU : 32 ))}; fi # capped at 32: with 128 threads F9 was killed for memory on the 0.7 m 50 GeV 5 to 7 block runs (200 of 250 GB used)
ANA_NTHREADS=$F9_THREADS run 'F9_PlotReconNew.cpp' & # the event recon (ReconAngleAll.cpp, cuts/cut_angles_all.root), plots/6_ReconNew_1; skips itself when that file is missing. With cuts/tmva_scores.root (run_tmva.sh) it also writes the BDT cut folders of plots/10_BDTcuts
wait
ANA_NTHREADS=$F9_THREADS run 'DumpPhiMiss.cpp' || echo "!!! DumpPhiMiss.cpp failed (phi_miss_tracks.csv); no plot of the run reads it" # one row per CE recon track of 8_megaCutTube with its angle miss, the input of the angle miss plots of a scan; needs only cut_angles_all.root and cut_CE.root
[ -n "${USE_BDT:-}" ] && run 'F10_BDTCuts.cpp' # off by default, USE_BDT=1 after run_tmva.sh turns it on. plots/10_BDTcuts: P and efficiencies vs the BDT cut (the csv files F9 just wrote) and the TMVA plots of resultTMVAtraining_SigBkg.root; each part skips itself when its input is missing

# Folder and csv layout of plots/, see tidy_plots.py. Done last: the macros read and append to their csv files while they run.
python3 python/tidy_plots.py plots
python3 python/crop_pdfs.py plots # cuts the blank rest of ROOT's A4 page off every pdf
# to_png.sh (pdf to png) is not run here: run it by hand on the machine you view the plots on
cp settings.csv plots/ # the sim settings of this run beside its plots
# F9_PlotReconNew.cpp can die with no message (a 100 GB+ cut_angles_all.root, out of memory) and leave plots/6_ReconNew_1 without scan_stats.csv: say so loudly and exit 1, so the job and the run folder do not look finished
missing=0
[ -f plots/settings.csv ] || { echo "!!! MISSING plots/settings.csv"; missing=1; }
for d in 1_noCuts 2_KECUT80 3_nPlanesUsedEven 4_Theta0_1 5_avgTrackerHitsPerPlane1 8_megaCutTube; do
    [ -f plots/6_ReconNew_1/$d/scan_stats.csv ] || { echo "!!! MISSING plots/6_ReconNew_1/$d/scan_stats.csv (F9_PlotReconNew.cpp did not finish)"; missing=1; }
done
echo ">>> all plots took $((SECONDS - total)) s"
exit $missing
