// temp: median theta gap (block and true position fit vs physics list) by CE block (vertex z), unscattered tracks, true theta 0.2 to 1 deg
#include <TFile.h>
#include <TTree.h>
#include <TMath.h>
#include <cstdio>
#include <algorithm>
#include <map>
#include <vector>
#include "FitCore.h"
#include "CutFiles.h"
#include "TreeColumns.h"
void BlockGap(double beamKE = 25000.0)
{
    TTree* ceT = OpenCut("cuts/cut_CE.root", "ChargeExchange_values");
    TTree* aT = OpenCut("cuts/cut_angles_all.root", "AnglesRaw");
    gROOT->cd();
    const auto ce = Columns(ceT, {"fEvent", "CEPhiNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "CEThetaNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "TrackID", "CEHistNElastic", "CEHistNOther", "fZ"});
    std::map<long long, size_t> byEvent; for (size_t i = 0; i < ce[0].size(); i++) byEvent.emplace((long long)ce[0][i], i);
    const TString flt = Form("evClass == 0 && nPlanesUsed >= 3 && nRecoEv == 1 && zdcKEAllD > %.1f && thetaRelND * 180 / TMath::Pi() < 1.0 && thetaRelND > 0", 0.9 * beamKE);
    const auto v = Columns(aT, {"fEvent", "thetaRelND * 180 / TMath::Pi()", "thetaRelN * 180 / TMath::Pi()", "nPlanesUsed"}, flt.Data());
    const double zEdge[5] = {29000, 30500, 32500, 34500, 36000}; // mm, blocks at 29.4, 31.3, 33.2, 35.1 m
    std::vector<double> gB[4], gT[4], pl[4];
    for (size_t i = 0; i < v[0].size(); i++){
        const auto it = byEvent.find((long long)v[0][i]); if (it == byEvent.end()) continue;
        const size_t c = it->second; if (ce[3][c] > 1.5 || ce[4][c] + ce[5][c] > 0.5) continue;
        const double thP = ce[2][c]; if (thP < 0.2 || thP > 1.0) continue;
        int k = -1; for (int j = 0; j < 4; j++) if (ce[6][c] >= zEdge[j] && ce[6][c] < zEdge[j + 1]) k = j; if (k < 0) continue;
        gB[k].push_back(std::fabs(v[1][i] - thP)); gT[k].push_back(std::fabs(v[2][i] - thP)); pl[k].push_back(v[3][i]);
    }
    const auto md = [](std::vector<double>& x, double f){if (x.empty()) return 0.0; std::sort(x.begin(), x.end()); return x[(size_t)(f * (x.size() - 1))];};
    printf(">>> median theta gap by CE block (unscattered, true theta 0.2 to 1 deg): block | n | block angle gap median / p80 | true position fit gap median / p80 | median planes used\n");
    for (int k = 0; k < 4; k++) printf(">>>   %d | %zu | %.4f / %.4f | %.4f / %.4f | %.0f\n", k + 1, gB[k].size(), md(gB[k], 0.5), md(gB[k], 0.8), md(gT[k], 0.5), md(gT[k], 0.8), md(pl[k], 0.5));
}
