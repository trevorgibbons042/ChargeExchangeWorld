#include <TTree.h>
#include <TMath.h>

#include <cmath>
#include <cstdio>
#include <unordered_set>
#include <vector>

#include "FitCore.h"
#include "CutFiles.h"

// DtrackCheck: is Dtrack (the CE track purity, PErrorBudget.cpp) the right factor on P?
// review/round1/C_referee.md finding 2: P_all_fixed divides P by f0 * Dtrack * D_block, but Dtrack counts CE protons lost from pure tracks (a loss of N, not of P), and f0 already
// measures the CE-only fraction of the fit tracks. This tallies Dtrack on the events of the P sample (the 8_megaCutTube event cuts of F9_PlotReconNew.cpp, as in PErrorBudget.cpp) and prints it next
// to the Dtrack of the whole run (what P_all_fixed uses) and next to f0 and f1 of the same sample.
//
// Read-only: it writes nothing but the printed lines and plots/11_errorBudget/dtrack_check.csv. Run from a run folder after ReconAngleAll.cpp: root -l -b -q 'DtrackCheck.cpp+O'
// What to read from it:
//  - Dtrack_megaCut close to Dtrack_all: the no-cut Dtrack is a fair number for this sample, and the question is only whether it belongs in the factor on P.
//  - f1 - f0 close to 0 (CE mix is almost empty): the CE protons missing from pure tracks are not sitting in the fit tracks as diluting mixed tracks, so they are lost (N), not diluting (P).
//  - P_factor_noDtrack against P_factor_withDtrack: the shift of P_all_fixed if 1 / Dtrack is dropped.
void DtrackCheck(){
    constexpr double kDeg = 180.0 / M_PI;
    TTree* t = OpenCut("cuts/cut_angles_all.root", "AnglesRaw");
    if (!t){Error("DtrackCheck", "no cuts/cut_angles_all.root (run ReconAngleAll.cpp)"); return;}
    if (!EventsTree()){Error("DtrackCheck", "no cuts/cut_events.root (rerun ReconAngleAll.cpp)"); return;}
    ROOT::EnableImplicitMT(NThreads());
    const auto settings = ReadSettings();
    const double beamKE = settings.at("BeamKE");

    struct Row {double thetaRelND = NAN, phiRelND = NAN, zdcKEAllD = NAN; int eventID = -1, evClass = -1, nPlanesUsed = 0, nPlanesHit = 0, nTrackerHits = 0, nRecoEv = 0;};
    std::vector<Row> rows((size_t)t->GetEntries());
    ForEachRowMT(t, {"thetaRelND", "phiRelND", "zdcKEAllD", "fEvent", "evClass", "nPlanesUsed", "nPlanesHitEv", "nTrackerHitsEv", "nRecoEv"}, "", [&](ULong64_t entry, const ROOT::RVecD& v){
        size_t k = 0;
        Row& x = rows[(size_t)entry];
        x.thetaRelND = v[k++]; x.phiRelND = v[k++]; x.zdcKEAllD = v[k++];
        x.eventID = (int)v[k++]; x.evClass = (int)v[k++]; x.nPlanesUsed = (int)v[k++]; x.nPlanesHit = (int)v[k++]; x.nTrackerHits = (int)v[k++]; x.nRecoEv = (int)v[k++];
    });

    // the rows of the megaCut fit sample, the same selection as Cuts{} in PErrorBudget.cpp: KE 90%, theta 0 to 1 degree, 1 hit per plane, 3+ planes, 1 recon track, phi inside the fit window
    EventCut ec; ec.ke = 0.90 * beamKE; ec.maxPlanes = MaxTrackerHits(); ec.theta = true; ec.thLo = 0.0; ec.thHi = 1.0; ec.avgOne = true; ec.firstTrack = true;
    std::unordered_set<int> sampleEvents;
    double nCls[3] = {0, 0, 0}; // rows of evClass 0, 1, 2
    for (const Row& x : rows){
        if (x.evClass < 0 || x.evClass > 2) continue;
        if (!PassEventCut(ec, x.zdcKEAllD, x.nPlanesUsed, x.nRecoEv, x.thetaRelND * kDeg, x.nPlanesHit, x.nTrackerHits)) continue;
        const double ph = x.phiRelND * kDeg;
        if (!(ph > kBlockPhiLo && ph < kBlockPhiHi) || !BlockPhiKept(ph)) continue; // BlockPhiKept: the grid pile up values 0, 180 and 360 are dropped as in F9 and PErrorBudget.cpp
        sampleEvents.insert(x.eventID);
        nCls[x.evClass]++;
    }
    const double nFit = nCls[0] + nCls[1] + nCls[2];
    if (nFit <= 0){Error("DtrackCheck", "no rows pass the megaCut"); return;}
    const double f0 = nCls[0] / nFit, f1 = (nCls[0] + nCls[1]) / nFit;

    // the tally columns of the Events tree: nPureCEEv, nTrueCEEv (CE child protons with 2+ tracker hits, and those of them in a pure track), and the all particle pair
    const auto tally = ColumnsUnordered(EventsTree(), {"fEvent", "nPureCEEv", "nTrueCEEv", "nPureTrueEv", "nTrueEv"});
    double pureAll = 0, trueAll = 0, pureMc = 0, trueMc = 0, pureAllP = 0, trueAllP = 0, pureMcP = 0, trueMcP = 0;
    for (size_t i = 0; i < tally[0].size(); i++){
        const bool inSample = sampleEvents.count((int)tally[0][i]) > 0;
        pureAll += tally[1][i]; trueAll += tally[2][i]; pureAllP += tally[3][i]; trueAllP += tally[4][i];
        if (inSample){pureMc += tally[1][i]; trueMc += tally[2][i]; pureMcP += tally[3][i]; trueMcP += tally[4][i];}
    }
    const auto ratio = [](double a, double b){return b > 0 ? a / b : NAN;};
    const double dAll = ratio(pureAll, trueAll), dMc = ratio(pureMc, trueMc);

    printf("DtrackCheck: %zu megaCut events, %.0f fit tracks (CE only %.0f, CE mix %.0f, non-CE %.0f)\n", sampleEvents.size(), nFit, nCls[0], nCls[1], nCls[2]);
    printf("  f0 (CE only fraction)            = %.4f\n  f1 (CE + CE mix fraction)        = %.4f   f1 - f0 = %.4f\n", f0, f1, f1 - f0);
    printf("  Dtrack, whole run, CE protons    = %.4f   (%.0f of %.0f)   <- what P_all_fixed divides by\n", dAll, pureAll, trueAll);
    printf("  Dtrack, megaCut events, CE only  = %.4f   (%.0f of %.0f)\n", dMc, pureMc, trueMc);
    printf("  Dtrack, whole run, all particles = %.4f   megaCut events = %.4f\n", ratio(pureAllP, trueAllP), ratio(pureMcP, trueMcP));
    printf("  factor on P without Dtrack  1 / f0                = %.4f\n  factor on P with Dtrack     1 / (f0 * Dtrack_all) = %.4f\n", f0 > 0 ? 1.0 / f0 : NAN, f0 > 0 ? 1.0 / (f0 * dAll) : NAN);

    gSystem->mkdir("plots/11_errorBudget", kTRUE);
    if (FILE* f = std::fopen("plots/11_errorBudget/dtrack_check.csv", "w")){
        std::fprintf(f, "quantity,value\nn_events_megaCut,%zu\nn_fit_tracks,%.0f\nf0,%.6g\nf1,%.6g\nDtrack_all_CE,%.6g\nDtrack_megaCut_CE,%.6g\nDtrack_all_allparticles,%.6g\nDtrack_megaCut_allparticles,%.6g\nP_factor_noDtrack,%.6g\nP_factor_withDtrack,%.6g\n",
                     sampleEvents.size(), nFit, f0, f1, dAll, dMc, ratio(pureAllP, trueAllP), ratio(pureMcP, trueMcP), f0 > 0 ? 1.0 / f0 : NAN, f0 > 0 ? 1.0 / (f0 * dAll) : NAN);
        std::fclose(f);
    }
}
