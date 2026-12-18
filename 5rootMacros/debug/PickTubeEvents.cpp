#include <TFile.h>
#include <TTree.h>
#include <TMath.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <utility>
#include <vector>

#include "../FitCore.h"
#include "../TreeColumns.h"

// Picks events for PlotTubeDebug.cpp by how far the block angle of their CE recon track is from the physics list angle (the CE truth).
// Run in a run folder, with 5rootMacros/ copied in (debug/ included): root -l -b -q 'debug/PickTubeEvents.cpp'
// Sample: the CE recon tracks (evClass 0) of 8_megaCutTube (KE 90%, theta 0 to 1 degree, no other hit on the track's own planes, at least 4 planes, tube radius at most kMegaTubeMax), the megacut as it is, no extra hit minimum.
// Miss: theta miss (degrees) and phi miss (degrees, wrapped to +-180), block minus physics list, as delta_angles.pdf of PErrorBudget.cpp.
// close: both misses small (|theta miss| < 0.003 deg and |phi miss| < 2 deg), far: |theta miss| > 0.03 deg or |phi miss| > 30 deg. The picks are the 25% and 75% positions of each list sorted by event number, so the same run gives the same events.
// Writes tube_picks.txt, the event numbers: 2 close, 2 far, then 2 close and 2 far among the crowded events (the shell reads it), tube_picks_names.txt with the class of each, and prints the misses of every pick.
// Crowded: at least 3 charged particles of the event entered a tracker (nChargedParticle counts the CE proton too), so there are other particles in the event.
void PickTubeEvents(){
    const auto s = ReadSettings();
    const double beamKE = s.at("BeamKE");
    TFile fCE("cuts/cut_CE.root");
    TTree* ceT = (TTree*)fCE.Get("ChargeExchange_values");
    if (!ceT){Error("PickTubeEvents", "no cuts/cut_CE.root"); return;}
    const auto ce = Columns(ceT, {"fEvent", "CEPhiNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "CEThetaNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()"});
    std::map<long long, std::pair<double, double>> phys; // event -> physics list phi, theta
    for (size_t i = 0; i < ce[0].size(); i++) phys.emplace((long long)ce[0][i], std::make_pair(ce[1][i], ce[2][i]));

    TFile fa("cuts/cut_angles_all.root");
    TTree* t = (TTree*)fa.Get("AnglesRaw");
    if (!t){Error("PickTubeEvents", "no AnglesRaw"); return;}
    const std::string filter = Form("evClass == 0 && zdcKEAllD > %g && thetaRelND * 180 / TMath::Pi() >= 0 && thetaRelND * 180 / TMath::Pi() <= 1 && nPlanesUsed >= %d && nSharedPlanes == 0 && tubeRadius <= %g", 0.90 * beamKE, MegaTubeMinPlanes(s), kMegaTubeMax);
    const auto a = Columns(t, {"fEvent", "phiRelND * 180 / TMath::Pi()", "thetaRelND * 180 / TMath::Pi()", "nHits", "nChargedParticle"}, filter);
    const auto wrap = [](double d){d = std::fmod(d, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; return d;};
    struct Pick {long long ev; double dth, dph; int hits, nCharged;};
    std::vector<Pick> close, far, closeX, farX; // X: crowded events, at least kCrowded charged particles entered a tracker (the CE proton and at least 2 others)
    constexpr int kCrowded = 3;
    for (size_t i = 0; i < a[0].size(); i++){
        const auto it = phys.find((long long)a[0][i]);
        if (it == phys.end() || !std::isfinite(it->second.first) || !std::isfinite(it->second.second) || !std::isfinite(a[1][i]) || !std::isfinite(a[2][i])) continue;
        const Pick p{(long long)a[0][i], a[2][i] - it->second.second, wrap(a[1][i] - it->second.first), (int)a[3][i], (int)a[4][i]};
        const bool isClose = std::fabs(p.dth) < 0.003 && std::fabs(p.dph) < 2.0, isFar = std::fabs(p.dth) > 0.03 || std::fabs(p.dph) > 30.0;
        if (isClose) (p.nCharged >= kCrowded ? closeX : close).push_back(p);
        else if (isFar) (p.nCharged >= kCrowded ? farX : far).push_back(p);
    }
    const auto byEvent = [](const Pick& x, const Pick& y){return x.ev < y.ev;};
    for (auto* v : {&close, &far, &closeX, &farX}) std::sort(v->begin(), v->end(), byEvent);
    printf(">>> PickTubeEvents: %zu CE recon tracks in the sample, %zu close (%zu crowded), %zu far (%zu crowded)\n", a[0].size(), close.size(), closeX.size(), far.size(), farX.size());
    if (close.size() < 4 || far.size() < 4){Error("PickTubeEvents", "too few tracks in a class"); return;}
    // 2 each of close, far, close crowded, far crowded (a crowded class with fewer than 4 tracks gives what it has); tube_picks.txt has the event numbers, tube_picks_names.txt "<class> <event>"
    FILE* f = fopen("tube_picks.txt", "w"); FILE* fn = fopen("tube_picks_names.txt", "w");
    const struct {const char* name; const std::vector<Pick>* v;} classes[] = {{"close", &close}, {"far", &far}, {"closeCrowded", &closeX}, {"farCrowded", &farX}};
    for (const auto& c : classes){
        const std::vector<Pick>& v = *c.v;
        if (v.size() < 2) continue;
        for (int k = 0; k < 2; k++){
            const Pick& p = v[(k == 0 ? 1 : 3) * v.size() / 4];
            printf(">>> pick %s event %lld: theta miss %.5f deg, phi miss %.3f deg, %d hits, %d charged particles in a tracker\n", c.name, p.ev, p.dth, p.dph, p.hits, p.nCharged);
            if (f) fprintf(f, "%lld\n", p.ev);
            if (fn) fprintf(fn, "%s %lld\n", c.name, p.ev);
        }
    }
    if (f) fclose(f);
    if (fn) fclose(fn);
}
