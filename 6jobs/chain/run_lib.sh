# Sourced by run_all.sh, run_norecon.sh and plot.sh: the run function.
# runs one macro and prints how long it took. Compiled with ACLiC (+O: optimized, rebuilt only when the macro or a header changed);
# ACLIC= (empty) runs it interpreted instead, for a ROOT whose compiled macros do not load (the Mac one: runStaticInitializersOnce)
run(){
    local start=$SECONDS log=$(mktemp) rcf=$(mktemp) mode=${ACLIC-+O} other rc
    # root's own exit status goes through a file: it is lost behind the pipe to tee, and run returns it (the caller decides whether a failure stops the chain)
    { nice -n 10 root -l -b -q "${1/.cpp/.cpp$mode}"; echo $? > "$rcf"; } 2>&1 | tee "$log"
    rc=$(cat "$rcf")
    if grep -q "Failed to materialize symbols" "$log"; then # this ROOT cannot load the macro in that mode: rerun it in the other one (compiled <-> interpreted)
        [ -n "$mode" ] && other= || other=+O
        echo ">>> $1: Failed to materialize symbols, rerunning ${other:+compiled (ACLiC)}${other:-interpreted}"
        nice -n 10 root -l -b -q "${1/.cpp/.cpp$other}"
        rc=$?
    fi
    rm -f "$log" "$rcf"
    echo ">>> $1 took $((SECONDS - start)) s"
    [ "${rc:-1}" -eq 0 ] || echo "!!! $1 exited with status ${rc:-1}"
    return ${rc:-1}
}

