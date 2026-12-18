#!/bin/bash
# Submits the analysis chain of 6jobs/chain/run_all.sh for one run folder as PBS jobs (pbs/Plot.pbs), then the plot chain (submit/SubmitPlots.sh), each job waiting for the ones it needs:
#   CutPlots events -> ReconAngleAll -> CalcAPandT, and CutPlots count after CutPlots events, then CutPlots and the plot jobs after both.
# Usage: bash submit/SubmitEvents.sh <folder in build/root>, e.g. bash submit/SubmitEvents.sh Physics_801
# Needs output0_t*.root and settings.csv in the run folder.
# A plot job name (CutPlots, Plot3D, CEblock, SecCE, Pdfs) as the second argument submits no analysis job and starts the plot chain at that job (submit/SubmitPlots.sh), e.g. bash submit/SubmitEvents.sh Physics_801 Cuts.
RUN=$1
[ -n "$RUN" ] || { echo "usage: bash submit/SubmitEvents.sh <run folder> [CutPlots|Plot3D|CEblock|SecCE|Pdfs]"; exit 1; }
MODE=$2
cd "$(dirname "$0")/.." || exit 1
case "$MODE" in
    "") ;;
    CutPlots|Plot3D|CEblock|SecCE|Pdfs) exec bash submit/SubmitPlots.sh "$RUN" "" "$MODE";;
    *) echo "unknown option $MODE (a plot job: CutPlots Plot3D CEblock SecCE Pdfs)"; exit 1;;
esac
source submit/submit_lib.sh
mkdir -p "../build/root/$RUN/cuts"
chain/copy_macros.sh "../build/root/$RUN/" || exit 1 # the jobs run the run folder's copy of the macros
rsync -a ../6jobs/chain/run_all.sh ../6jobs/chain/run_norecon.sh ../6jobs/chain/plot.sh ../6jobs/chain/run_lib.sh ../6jobs/chain/preflight.sh ../6jobs/chain/to_png.sh "../build/root/$RUN/" || exit 1 # the scripts of the chain live in 6jobs/

# CutPlots events, Recon, Calc, CutPlots count and CutPlots run as one job on a whole node, one after the other (pbs/Plot.pbs)
# ANA_AFTER (optional) is a job id this Analysis job waits for, so several runs read the disk one after another (submit/ScanBlockAnalysis.sh); afterany so one failed run does not stall the rest. ANA_ID_FILE (optional) gets this job's id.
ana=$(DEPKIND=afterany submit Analysis analysis "$ANA_AFTER" 128)
[ -n "$ANA_ID_FILE" ] && echo "$ana" > "$ANA_ID_FILE"
# the plot jobs after it start at Plot3D (CutPlots is in the analysis job); submit/SubmitPlots.sh only clears plots/ when it starts at CutPlots, so do it here
rm -rf "../build/root/$RUN/plots"; rm -f ../build/root/$RUN/Plot3D_sub*.log
bash submit/SubmitPlots.sh "$RUN" "$ana" Plot3D
