// temp: per true (physics list) theta bin, block angle minus physics list angle: median theta gap, median phi gap, share over 20 deg (approx megacut, evClass 0)
#include <TFile.h>
#include <TTree.h>
#include <TMath.h>
#include <cstdio>
#include <algorithm>
#include <map>
#include <string>
#include <vector>
#include "FitCore.h"
#include "CutFiles.h"
#include "TreeColumns.h"
void GapTable(double beamKE = 25000.0)
{
    TTree* ceT = OpenCut("cuts/cut_CE.root", "ChargeExchange_values");
    TTree* aT = OpenCut("cuts/cut_angles_all.root", "AnglesRaw");
    gROOT->cd();
    const auto ce = Columns(ceT, {"fEvent", "CEPhiNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "CEThetaNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "TrackID", "CEHistNElastic", "CEHistNOther"});
    std::map<long long, size_t> byEvent; for (size_t i = 0; i < ce[0].size(); i++) byEvent.emplace((long long)ce[0][i], i);
    const TString flt = Form("evClass == 0 && nPlanesUsed >= 3 && nRecoEv == 1 && zdcKEAllD > %.1f && thetaRelND * 180 / TMath::Pi() < 1.0 && thetaRelND > 0", 0.9 * beamKE);
    const auto v = Columns(aT, {"fEvent", "phiRelND * 180 / TMath::Pi()", "thetaRelND * 180 / TMath::Pi()", "phiRelN * 180 / TMath::Pi()", "thetaRelN * 180 / TMath::Pi()"}, flt.Data());
    const auto wrap = [](double d){d = std::fmod(d, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; return std::fabs(d);};
    double e[22]; for (int j = 0; j <= 20; j++) e[j] = 0.05 * j; e[21] = 100.0;
    struct B {std::vector<double> gT, gP, rel; size_t big = 0;} b[2][21]; // [0] block, [1] true position fit
    for (size_t i = 0; i < v[0].size(); i++){
        const auto it = byEvent.find((long long)v[0][i]); if (it == byEvent.end()) continue;
        const size_t c = it->second; if (ce[3][c] > 1.5 || ce[4][c] + ce[5][c] > 0.5) continue; // drop the scattered tracks: a secondary neutron or an earlier step of the beam neutron
        const double thP = ce[2][c], phP = ce[1][c];
        int k = -1; for (int j = 0; j < 21; j++) if (thP >= e[j] && thP < e[j + 1]) k = j; if (k < 0) continue;
        for (int w = 0; w < 2; w++){
            const double th = w == 0 ? v[2][i] : v[4][i], ph = w == 0 ? v[1][i] : v[3][i];
            if (!std::isfinite(th) || !std::isfinite(ph)) continue;
            b[w][k].gT.push_back(std::fabs(th - thP)); b[w][k].rel.push_back(100.0 * std::fabs(th - thP) / thP); const double g = wrap(ph - phP); b[w][k].gP.push_back(g); b[w][k].big += g > 20.0;
        }
    }
    const auto md = [](std::vector<double>& x, double f){if (x.empty()) return 0.0; std::sort(x.begin(), x.end()); return x[(size_t)(f * (x.size() - 1))];};
    for (int w = 0; w < 2; w++){
        printf(">>> %s angle minus physics list angle, by true (physics list) theta, %s\n", w == 0 ? "block" : "true position fit", "CE recon tracks of the approximate megacut WITHOUT the scattered ones (secondary neutron or earlier step)");
        printf(">>>   true theta (deg) | n | median theta gap (deg) | median theta gap (%% of theta) | p90 theta gap (deg) | median phi gap (deg) | phi gap > 20 deg\n");
        for (int j = 0; j < 21; j++){
            B& t = b[w][j]; if (t.gT.empty()) continue;
            printf(">>>   %.2f to %.2f | %zu | %.4f | %.1f | %.4f | %.2f | %.1f%%\n", e[j], e[j + 1] > 50 ? 99.0 : e[j + 1], t.gT.size(), md(t.gT, 0.5), md(t.rel, 0.5), md(t.gT, 0.9), md(t.gP, 0.5), 100.0 * t.big / t.gT.size());
        }
    }
}
