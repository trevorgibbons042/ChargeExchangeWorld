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

// The phi miss of the block fit (block minus physics list, degrees, wrapped to +-180) in bins of the physics list theta, for the CE recon tracks of 8_megaCutTube.
// Run in a run folder, with 5rootMacros/ copied in (debug/ included): root -l -b -q 'debug/PhiMissByTheta.cpp'
// Sample: the CE recon tracks (evClass 0) of 8_megaCutTube as PickTubeEvents.cpp selects them but with no minimum on the hits: KE 90%, block theta 0 to 1 degree, no other hit on the track's own planes, at least nAdditionalTrackers + 3 planes (MegaTubeMinPlanes, FitCore.h), tube radius at most kMegaTubeMax.
// Bins: the physics list theta (CEThetaNeu, degrees, neutron frame) in kBinDeg wide bins from 0 to 1 degree.
// Writes phi_miss_by_theta.csv: theta_lo_deg,theta_hi_deg,N,phi_rms_deg,phi_half68_deg,theta_half68_deg (half68 = (q84 - q16) / 2).
void PhiMissByTheta(){
    constexpr double kBinDeg = 0.05;
    constexpr int kBins = 20;
    const auto s = ReadSettings();
    const double beamKE = s.at("BeamKE");
    TFile fCE("cuts/cut_CE.root");
    TTree* ceT = (TTree*)fCE.Get("ChargeExchange_values");
    if (!ceT){Error("PhiMissByTheta", "no cuts/cut_CE.root"); return;}
    const auto ce = Columns(ceT, {"fEvent", "CEPhiNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "CEThetaNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()"});
    std::map<long long, std::pair<double, double>> phys; // event -> physics list phi, theta
    for (size_t i = 0; i < ce[0].size(); i++) phys.emplace((long long)ce[0][i], std::make_pair(ce[1][i], ce[2][i]));

    TFile fa("cuts/cut_angles_all.root");
    TTree* t = (TTree*)fa.Get("AnglesRaw");
    if (!t){Error("PhiMissByTheta", "no AnglesRaw"); return;}
    const std::string filter = Form("evClass == 0 && zdcKEAllD > %g && thetaRelND * 180 / TMath::Pi() >= 0 && thetaRelND * 180 / TMath::Pi() <= 1 && nPlanesUsed >= %d && nSharedPlanes == 0 && tubeRadius <= %g", 0.90 * beamKE, MegaTubeMinPlanes(s), kMegaTubeMax);
    const auto a = Columns(t, {"fEvent", "phiRelND * 180 / TMath::Pi()", "thetaRelND * 180 / TMath::Pi()"}, filter);
    const auto wrap = [](double d){d = std::fmod(d, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; return d;};
    const auto quant = [](std::vector<double> v, double q){std::sort(v.begin(), v.end()); return v[(size_t)(q * (v.size() - 1))];};
    std::vector<std::vector<double>> dph(kBins), dth(kBins);
    size_t nAll = 0;
    for (size_t i = 0; i < a[0].size(); i++){
        const auto it = phys.find((long long)a[0][i]);
        if (it == phys.end() || !std::isfinite(it->second.first) || !std::isfinite(it->second.second) || !std::isfinite(a[1][i]) || !std::isfinite(a[2][i])) continue;
        nAll++;
        const int b = (int)(it->second.second / kBinDeg);
        if (b < 0 || b >= kBins) continue;
        dph[b].push_back(wrap(a[1][i] - it->second.first)); dth[b].push_back(a[2][i] - it->second.second);
    }
    printf(">>> PhiMissByTheta: %zu CE recon tracks in the sample\n", nAll);
    FILE* f = fopen("phi_miss_by_theta.csv", "w");
    if (!f){Error("PhiMissByTheta", "cannot write phi_miss_by_theta.csv"); return;}
    fprintf(f, "theta_lo_deg,theta_hi_deg,N,phi_rms_deg,phi_half68_deg,theta_half68_deg\n");
    for (int b = 0; b < kBins; b++){
        const size_t n = dph[b].size();
        double ss = 0; for (const double d : dph[b]) ss += d * d;
        const bool ok = n >= 2;
        fprintf(f, "%g,%g,%zu,%g,%g,%g\n", b * kBinDeg, (b + 1) * kBinDeg, n, ok ? std::sqrt(ss / n) : NAN, ok ? 0.5 * (quant(dph[b], 0.84) - quant(dph[b], 0.16)) : NAN, ok ? 0.5 * (quant(dth[b], 0.84) - quant(dth[b], 0.16)) : NAN);
    }
    fclose(f);
}
