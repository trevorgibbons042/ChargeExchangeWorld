#!/bin/zsh
# Run RejectStudy.cpp (which track columns tell the bad block phi tracks apart) in a run folder, run inside build/root/<run>/. Arg: beam KE in MeV (default 25000).
rm -f -- RejectStudy_cpp.*(N)
root -l -b -q "RejectStudy.cpp${ACLIC-+O}(${1:-25000})" || exit 1
