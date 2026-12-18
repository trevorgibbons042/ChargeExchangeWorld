#include <TFile.h>
#include <TTree.h>
#include <TMath.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <utility>
#include <vector>

#include "FitCore.h"
#include "TreeColumns.h"

// One row per CE recon track of 8_megaCutTube (the sample of debug/PickTubeEvents.cpp): the physics list angles and the miss of the block fit, for the angle miss plots of a scan (phi against delta phi, the miss against theta, the 2D miss plots).
// plot.sh runs it after F9, so every run has its phi_miss_tracks.csv. By hand, in a run folder with 5rootMacros/ copied in: root -l -b -q 'DumpPhiMiss.cpp'
// Writes phi_miss_tracks.csv: phi_phys_deg (0 to 360), theta_phys_deg, dphi_deg (block minus physics list, wrapped to +-180), dtheta_deg.
void DumpPhiMiss(){
    const auto s = ReadSettings();
    const double beamKE = s.at("BeamKE");
    TFile fCE("cuts/cut_CE.root");
    TTree* ceT = (TTree*)fCE.Get("ChargeExchange_values");
    if (!ceT){Error("DumpPhiMiss", "no cuts/cut_CE.root"); return;}
    const auto ce = Columns(ceT, {"fEvent", "CEPhiNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "CEThetaNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()"});
    std::map<long long, std::pair<double, double>> phys; // event -> physics list phi, theta (degrees)
    for (size_t i = 0; i < ce[0].size(); i++) phys.emplace((long long)ce[0][i], std::make_pair(ce[1][i], ce[2][i]));
    TFile fa("cuts/cut_angles_all.root");
    TTree* t = (TTree*)fa.Get("AnglesRaw");
    if (!t){Error("DumpPhiMiss", "no AnglesRaw"); return;}
    const std::string filter = Form("evClass == 0 && zdcKEAllD > %g && thetaRelND * 180 / TMath::Pi() >= 0 && thetaRelND * 180 / TMath::Pi() <= 1 && nPlanesUsed >= %d && nSharedPlanes == 0 && tubeRadius <= %g", 0.90 * beamKE, MegaTubeMinPlanes(s), kMegaTubeMax);
    const auto a = Columns(t, {"fEvent", "phiRelND * 180 / TMath::Pi()", "thetaRelND * 180 / TMath::Pi()"}, filter);
    const auto wrap = [](double d){d = std::fmod(d, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; return d;};
    FILE* f = fopen("phi_miss_tracks.csv", "w");
    if (!f){Error("DumpPhiMiss", "cannot write phi_miss_tracks.csv"); return;}
    fprintf(f, "phi_phys_deg,theta_phys_deg,dphi_deg,dtheta_deg\n");
    for (size_t i = 0; i < a[0].size(); i++){
        const auto it = phys.find((long long)a[0][i]);
        if (it == phys.end() || !std::isfinite(it->second.first) || !std::isfinite(it->second.second) || !std::isfinite(a[1][i]) || !std::isfinite(a[2][i])) continue;
        double pp = std::fmod(it->second.first, 360.0); if (pp < 0) pp += 360.0;
        fprintf(f, "%g,%g,%g,%g\n", pp, it->second.second, wrap(a[1][i] - it->second.first), a[2][i] - it->second.second);
    }
    fclose(f);
}
