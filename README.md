# G4ChargeExchange

A Geant4 simulation of a polarized neutron beam that charge-exchanges (n + p to p + n) in carbon blocks. The protons that come out are tracked through silicon pixel trackers to a ZDC. A set of ROOT macros then rebuilds the proton angles, applies cuts and fits the azimuthal (phi) distribution to get the beam polarization P.

The simulation runs anywhere Geant4 is installed. The analysis needs ROOT with RDataFrame and implicit multithreading. The batch jobs are written for the LCRC cluster at Argonne (PBS, queue `backfill`).

## What is where

| Folder | What it holds |
| --- | --- |
| `1sim.cc`, `1cc/`, `2hh/` | The Geant4 program: geometry, physics, generator, tracking, stepping and the output files. |
| `3mac/` | Geant4 macros that set up a run. Grouped as `run/`, `trk/`, `scan/`, `errbudget/`, `test/` and `world/`. |
| `5rootMacros/` | The analysis macros, grouped as `hh/` (shared headers), `F/` (plots), `analysis/` (reconstruction and cuts), `tmva/`, `studies/`, `debug/` and `python/`. |
| `6jobs/` | PBS job scripts and the scripts that run the analysis chain. See `6jobs/README.md`. |
| `CUTS.md` | Every cut the analysis applies, and where it is made. |
| `build/` | Created by you. The `sim` executable and one folder per run under `build/root/<run>/`. Not in git. |

## Build the simulation

You need Geant4 (with the UI and vis components) and CMake.

```
cd G4ChargeExchange
mkdir -p build && cd build
cmake ..
make -j8
```

This produces `build/sim`.

## Run the simulation

Run from inside `build/`. All three forms use the macros in `3mac/`:

```
./sim                                  # interactive GUI
./sim ../3mac/run/run_0.mac            # batch run of one macro
./sim ../3mac/world/newworld.mac       # GUI on a simple test world
```

A macro sets the detector, the beam and the output folder through messenger commands, for example `/output/folder <run>`, `/detector/nBlocks`, `/detector/CarbonThickness`, `/Polarization/PPValue`, `/CE/NPCrossSectionFactor`, `/randGun/Energy` and `/run/beamOn <N>`. Look at `3mac/run/run_100m.mac` for a full example with 100 million events.

Each run writes to `build/root/<run>/`: the `output<id>_t<thread>.root` files and a `settings.csv` with the values the run used. The analysis reads `settings.csv`, so the folder is self-contained.

To scan the number of carbon blocks or the thickness, the scripts in `6jobs/` (`ScanBlocks.sh`, `ScanThickness.sh`) write one macro per setting from a template in `3mac/`.

## Analyze a run

The analysis runs inside the run folder. First copy the macros and the chain scripts into it:

```
cd G4ChargeExchange
6jobs/chain/copy_macros.sh build/root/<run>/
cp 6jobs/chain/{run_all,run_norecon,plot,run_lib,preflight,to_png}.sh build/root/<run>/
cd build/root/<run>
```

The macros are kept in subfolders in the repository, and `copy_macros.sh` flattens them into the run folder. Inside a run folder every macro is called by its plain name.

Then run the whole chain, or only part of it:

```
zsh run_all.sh        # reconstruction, cuts, fits and all plots
zsh plot.sh           # plots only, from existing cuts/
zsh run_norecon.sh    # the chain without redoing the reconstruction
```

`run_all.sh` creates `cuts/` (the reconstructed tracks and the cut files) and `plots/` (pdfs and csv files). Each step prints `>>> <macro> took N s`. To rerun one macro, use ROOT directly from the run folder:

```
root -l -b -q 'F9_PlotReconNew.cpp'
```

The main plot macros are `F1_2_Plot3D`, `F3_ReconCalcVals`, `F4_CEBlock`, `F5_FomCalc`, `F7_SecondaryCE`, `F8_TrackerFits`, `F9_PlotReconNew` (the event reconstruction and the polarization fits) and `PErrorBudget` (the error budget). `TmvaSplit`, `TmvaTrain` and `TmvaApply` train and apply a signal versus background BDT.

### ROOT notes

- Macros are compiled with ACLiC by default (`+O`). Set `ACLIC=` in the environment to run them interpreted, for example `ACLIC= zsh run_all.sh`.
- Macros and headers must not define globals that need a runtime initializer (`static const std::string`, `std::vector`, lambdas). On the cluster's ROOT 6.32 they make ROOT fail with `Failed to materialize symbols`. Use `static constexpr const char*` or a function with a local static.
- `std::filesystem` is not available to macros on older GCC. Use `TSystem`.
- `PREFLIGHT=0` skips the machine check that `run_all.sh` and `plot.sh` run first.

## Run on the cluster

The jobs in `6jobs/` run the simulation and the analysis chain on LCRC. Log in, `module load root`, and work from `6jobs/`. Two typical uses:

```
bash Run.sh run_0.mac                        # one simulation run
qsub -v RUN=<run> pbs/Analysis.pbs               # the whole analysis chain on one node
```

`6jobs/README.md` lists every submit script, the one-step-at-a-time jobs, the scan scripts and their options. The subfolders `dumps/`, `move/`, `scans/` and `debug/` hold special-purpose jobs.

## Cuts

`CUTS.md` describes each cut, for example the carbon charge-exchange selection, the kinetic energy cut and the megacut folders `7_megaCutClean` and `8_megaCutTube` in the `F9_PlotReconNew` output. Every plot names the cuts it applies in its title or subtitle, and a plot with no cut says "no cuts".

## Editing

Edit the macros only in `5rootMacros/`. A run folder holds a copy, so copy a changed macro into the run folder before you rerun it. A change to what an output looks like (a folder, a file name, a label or a cut) belongs in the macro that writes it, because anything changed by hand in `plots/` comes back on the next run.
