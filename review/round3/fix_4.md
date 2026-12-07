# fix_4

run_all.sh and run_norecon.sh: `zsh plot.sh` status saved in `plot_status`, `rm -f cuts/cut_Plot3DAllPart.root` stays best effort, script ends with `exit $plot_status`. Earlier failures already exit 1. Checked with `zsh -n` and stub plot.sh (exit 1 gives 1, exit 0 gives 0).
