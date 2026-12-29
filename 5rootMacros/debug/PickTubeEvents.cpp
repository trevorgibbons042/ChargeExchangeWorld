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

// Picks CE events of 8_megaCutTube for PlotTubeDebug.cpp by block vs physics list miss
// Run: root -l -b -q 'debug/PickTubeEvents.cpp'
// close: |dtheta| < 0.003 and |dphi| < 2 deg; far: |dtheta| > 0.03 or |dphi| > 30 deg
// Writes tube_picks.txt (2 close, 2 far, 2+2 crowded) and tube_picks_names.txt
// crowded: 3+ charged particles entered a tracker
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
    std::vector<Pick> close, far, closeX, farX; // X: crowded events (kCrowded+ charged particles in a tracker)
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
    // 2 of each class (fewer if a crowded class has under 4 tracks)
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
