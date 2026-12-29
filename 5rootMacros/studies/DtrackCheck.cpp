#include <TTree.h>
#include <TMath.h>

#include <cmath>
#include <cstdio>
#include <unordered_set>
#include <vector>

#include "FitCore.h"
#include "CutFiles.h"

// Is Dtrack (CE track purity, PErrorBudget.cpp) the right factor on P?
// Run: root -l -b -q 'DtrackCheck.cpp+O' after ReconAngleAll.cpp
// Prints and writes plots/11_errorBudget/dtrack_check.csv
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

    // megaCut fit sample, same selection as Cuts{} in PErrorBudget.cpp
    EventCut ec; ec.ke = 0.90 * beamKE; ec.maxPlanes = MaxTrackerHits(); ec.theta = true; ec.thLo = 0.0; ec.thHi = 1.0; ec.avgOne = true; ec.firstTrack = true;
    std::unordered_set<int> sampleEvents;
    double nCls[3] = {0, 0, 0}; // rows of evClass 0, 1, 2
    for (const Row& x : rows){
        if (x.evClass < 0 || x.evClass > 2) continue;
        if (!PassEventCut(ec, x.zdcKEAllD, x.nPlanesUsed, x.nRecoEv, x.thetaRelND * kDeg, x.nPlanesHit, x.nTrackerHits)) continue;
        const double ph = x.phiRelND * kDeg;
        if (!(ph > kBlockPhiLo && ph < kBlockPhiHi) || !BlockPhiKept(ph)) continue; // drop grid pile-up phi 0, 180, 360, as F9
        sampleEvents.insert(x.eventID);
        nCls[x.evClass]++;
    }
    const double nFit = nCls[0] + nCls[1] + nCls[2];
    if (nFit <= 0){Error("DtrackCheck", "no rows pass the megaCut"); return;}
    const double f0 = nCls[0] / nFit, f1 = (nCls[0] + nCls[1]) / nFit;

    // Events tally: nPureCEEv, nTrueCEEv and the all particle pair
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
