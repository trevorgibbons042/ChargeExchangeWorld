# PErrorBudget.cpp on 4 windows of 25M events each (PEB_EVENTS), one output folder per window: plots/11_errorBudget_chunks${PEB_TAG}/c0 .. c3. Run in a run folder of 100M events with cuts/cut_angles_all.root, cut_CE.root and cut_events.root.
# PEB_MAXCLS (and PEB_TAG, e.g. _ce) from the job environment pick the sample: 0 = CE only tracks (PErrorBudget.cpp). Unset = every recon track.
# Submit with SubmitPebChunks.sh (qsub -v RUN=<run folder>,SCRIPT=run_peb_chunks.sh pbs/Analysis.pbs).
source ./run_lib.sh
export ANA_NTHREADS=${NCPUS:-$(nproc)}
CHUNK=25000000
for k in 0 1 2 3; do
    export PEB_EVENTS=$((k * CHUNK)):$(((k + 1) * CHUNK))
    export PEB_DIR=plots/11_errorBudget_chunks${PEB_TAG}/c$k
    echo ">>> chunk $k, events $PEB_EVENTS, max class ${PEB_MAXCLS:-2}"
    run 'PErrorBudget.cpp'
done
