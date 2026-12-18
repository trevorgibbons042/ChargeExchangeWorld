export ANA_NTHREADS=${NCPUS:-$(nproc)}
root -l -b -q "debug/PlotTubeDebug.cpp(${EVENT})"
ls tube_debug
