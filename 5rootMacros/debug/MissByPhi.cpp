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

// Does the size of the block miss depend on the azimuth of the CE proton? The sample is that of PickTubeEvents.cpp (CE recon tracks of 8_megaCutTube).
// Run in a run folder, with 5rootMacros/ copied in (debug/ included): root -l -b -q 'debug/MissByPhi.cpp'
// Miss vector: the block fit direction minus the physics list direction, both as (theta cos phi, theta sin phi) in the neutron frame (mrad), so it is defined at any theta and does not blow up at small theta like the phi miss.
// Bins: the physics list phi (0 to 360 degrees) in kBins equal bins. Per bin: N, the 68% quantile of the miss magnitude, the mean of the miss components dx, dy (a bias if not 0), the mean physics theta.
// Writes miss_by_phi.csv: phi_lo_deg,phi_hi_deg,N,mag68_mrad,mean_dx_mrad,mean_dy_mrad,mean_theta_deg.
void MissByPhi(){
    constexpr int kBins = 12;
    constexpr double kMrad = M_PI / 180.0 * 1000.0; // degrees to mrad
    const auto s = ReadSettings();
    const double beamKE = s.at("BeamKE");
    TFile fCE("cuts/cut_CE.root");
    TTree* ceT = (TTree*)fCE.Get("ChargeExchange_values");
    if (!ceT){Error("MissByPhi", "no cuts/cut_CE.root"); return;}
    const auto ce = Columns(ceT, {"fEvent", "CEPhiNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "CEThetaNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()"});
    std::map<long long, std::pair<double, double>> phys; // event -> physics list phi, theta (degrees)
    for (size_t i = 0; i < ce[0].size(); i++) phys.emplace((long long)ce[0][i], std::make_pair(ce[1][i], ce[2][i]));

    TFile fa("cuts/cut_angles_all.root");
    TTree* t = (TTree*)fa.Get("AnglesRaw");
    if (!t){Error("MissByPhi", "no AnglesRaw"); return;}
    const std::string filter = Form("evClass == 0 && zdcKEAllD > %g && thetaRelND * 180 / TMath::Pi() >= 0 && thetaRelND * 180 / TMath::Pi() <= 1 && nPlanesUsed >= %d && nSharedPlanes == 0 && tubeRadius <= %g", 0.90 * beamKE, MegaTubeMinPlanes(s), kMegaTubeMax);
    const auto a = Columns(t, {"fEvent", "phiRelND * 180 / TMath::Pi()", "thetaRelND * 180 / TMath::Pi()"}, filter);
    std::vector<std::vector<double>> mag(kBins);
    std::vector<double> sdx(kBins, 0), sdy(kBins, 0), sth(kBins, 0);
    for (size_t i = 0; i < a[0].size(); i++){
        const auto it = phys.find((long long)a[0][i]);
        if (it == phys.end() || !std::isfinite(it->second.first) || !std::isfinite(it->second.second) || !std::isfinite(a[1][i]) || !std::isfinite(a[2][i])) continue;
        double pp = std::fmod(it->second.first, 360.0); if (pp < 0) pp += 360.0;
        const int b = std::min(kBins - 1, (int)(pp / (360.0 / kBins)));
        const double bx = a[2][i] * std::cos(a[1][i] * M_PI / 180.0), by = a[2][i] * std::sin(a[1][i] * M_PI / 180.0);
        const double px = it->second.second * std::cos(it->second.first * M_PI / 180.0), py = it->second.second * std::sin(it->second.first * M_PI / 180.0);
        const double dx = (bx - px) * kMrad, dy = (by - py) * kMrad;
        mag[b].push_back(std::hypot(dx, dy)); sdx[b] += dx; sdy[b] += dy; sth[b] += it->second.second;
    }
    FILE* f = fopen("miss_by_phi.csv", "w");
    if (!f){Error("MissByPhi", "cannot write miss_by_phi.csv"); return;}
    fprintf(f, "phi_lo_deg,phi_hi_deg,N,mag68_mrad,mean_dx_mrad,mean_dy_mrad,mean_theta_deg\n");
    for (int b = 0; b < kBins; b++){
        const size_t n = mag[b].size();
        std::sort(mag[b].begin(), mag[b].end());
        fprintf(f, "%g,%g,%zu,%g,%g,%g,%g\n", b * 360.0 / kBins, (b + 1) * 360.0 / kBins, n, n ? mag[b][(size_t)(0.68 * (n - 1))] : NAN, n ? sdx[b] / n : NAN, n ? sdy[b] / n : NAN, n ? sth[b] / n : NAN);
    }
    fclose(f);
}
