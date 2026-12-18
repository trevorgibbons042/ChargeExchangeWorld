#include <ROOT/RDataFrame.hxx>
#include <TFile.h>
#include <TH1D.h>
#include <TROOT.h>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

// scratch study, run in a run folder (needs settings.csv and cuts/cut_angles_all.root): writes the argument file (default spanscan.csv) with the span (est neutron theta range, thetaRelNDMax - thetaRelNDMin, degrees)
// distribution of the 6_megaCut recon tracks (KE 90%, theta 0 to 1 degree, 3+ planes, 1 hit per hit plane, 1 recon track) by evClass: one row per 0.00005 degree bin, columns span_lo, nCE (evClass 0), nBkg (evClass 2), nMix (evClass 1)
void CutSpanScan(const char* out = "spanscan.csv"){
    ROOT::EnableImplicitMT();
    double beamKE = 0;
    {
        std::ifstream f("settings.csv"); std::string names, vals; std::getline(f, names); std::getline(f, vals);
        std::stringstream sn(names), sv(vals); std::string n, v;
        while (std::getline(sn, n, ',') && std::getline(sv, v, ',')) if (n == "BeamKE" || n == "#BeamKE") beamKE = std::stod(v);
    }
    if (beamKE <= 0){printf("no BeamKE in settings.csv\n"); return;}
    ROOT::RDataFrame df("AnglesRaw", "cuts/cut_angles_all.root");
    const double r2d = 180.0 / M_PI;
    auto sel = df.Filter([=](double ke, double th, int nPl, int nHit, int nPlHit, int nReco, int cls){return ke > 0.9 * beamKE && th * r2d >= 0 && th * r2d <= 1 && nPl >= 3 && nHit == nPlHit && nReco == 1 && cls >= 0 && cls <= 2;},
                    {"zdcKEAllD", "thetaRelND", "nPlanesUsed", "nTrackerHitsEv", "nPlanesHitEv", "nRecoEv", "evClass"})
                 .Define("span", [=](double a, double b){return (b - a) * r2d;}, {"thetaRelNDMin", "thetaRelNDMax"});
    std::vector<ROOT::RDF::RResultPtr<TH1D>> h;
    for (int c = 0; c < 3; c++) h.push_back(sel.Filter([=](int cls){return cls == c;}, {"evClass"}).Histo1D({Form("hs%d", c), "", 400, 0.0, 0.02}, "span"));
    FILE* f = fopen(out, "w");
    fprintf(f, "span_lo,nCE,nMix,nBkg\n");
    for (int b = 1; b <= 400; b++) fprintf(f, "%.5f,%.0f,%.0f,%.0f\n", 0.00005 * (b - 1), h[0]->GetBinContent(b), h[1]->GetBinContent(b), h[2]->GetBinContent(b));
    fprintf(f, "over,%.0f,%.0f,%.0f\n", h[0]->GetBinContent(401), h[1]->GetBinContent(401), h[2]->GetBinContent(401));
    fclose(f);
}
