#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TSystem.h>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "FitCore.h"
#include "CutFiles.h"

namespace {
int ClassColor(int c){return c == 0 ? CbCE() : c == 1 ? CbProton() : CbAll();} // the colors of F9_PlotReconNew.cpp

constexpr double kDeg = 180.0 / M_PI;
constexpr int kNPhiBins = 33;

struct Merged {
    std::vector<std::vector<double>> fit[3]; // fit[k] (k: 0 CE, 1 + CE mix, 2 all): phi, theta, range and block range columns, recon angle
    std::vector<std::vector<double>> trueCols; // the CE recon tracks at the true CE angle: phi, theta, LastAP
    double smN = 0, smRec = 0, smTrue = 0; // for the A_eff bias of the recon theta, like F9
    double totS = 0, totB = 0;
    Merged() : trueCols(3) {for (int k = 0; k < 3; k++) fit[k].assign(8, {});}
};

std::vector<std::string> SplitRuns(const char* list){
    std::vector<std::string> runs;
    std::stringstream ss(list);
    std::string s;
    while (std::getline(ss, s, ':')) if (!s.empty()) runs.push_back(s);
    return runs;
}

// F9 megaCut and phi fit window (block phi strictly inside, theta not NAN)
std::string MegaCutFilter(double keCut){
    return Form("evClass >= 0 && evClass <= 2 && zdcKEAllD > %.17g && thetaRelND * %.17g >= 0 && thetaRelND * %.17g <= 1 && nPlanesHitEv > 0 && nTrackerHitsEv == nPlanesHitEv && nPlanesUsed >= 3 && nRecoEv == 1 && phiRelND * %.17g > %.17g && phiRelND * %.17g < %.17g",
                keCut, kDeg, kDeg, kDeg, kBlockPhiLo, kDeg, kBlockPhiHi);
}

bool AddRun(Merged& m, const std::string& run, const std::string& dir, const std::string& filt, double apScale, std::ofstream& csv){
    TTree* t = OpenCut((dir + "/cuts/cut_angles_all.root").c_str(), "AnglesRaw");
    TTree* ceT = OpenCut((dir + "/cuts/cut_CE.root").c_str(), "ChargeExchange_values");
    if (!t || !ceT){Error("F11_PhiMerged", "no cut_angles_all.root or cut_CE.root in %s", dir.c_str()); return false;}
    gROOT->cd();
    const auto ce = Columns(ceT, {"fEvent", "CEPhiNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "CEThetaNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "LastAP"});
    std::map<long long, size_t> byEvent;
    for (size_t i = 0; i < ce[0].size(); i++) byEvent.emplace((long long)ce[0][i], i);
    const std::vector<std::string> exprs = {Form("phiRelND * %.17g", kDeg), Form("thetaRelND * %.17g", kDeg), Form("thetaRelNDMin * %.17g", kDeg), Form("thetaRelNDMax * %.17g", kDeg), "phiRelNDHalf",
                                            Form("thetaRelNDBMin * %.17g", kDeg), Form("thetaRelNDBMax * %.17g", kDeg), "phiRelNDBHalf", "evClass", "fEvent"};
    const auto c = Columns(t, exprs, filt);
    double nS = 0, nB = 0, nM = 0;
    for (size_t i = 0; i < c[0].size(); i++){
        const int cls = (int)c[8][i];
        if (cls <= 1) nS++; else nB++;
        for (int k = 0; k < 3; k++) if (cls <= k) for (int j = 0; j < 8; j++) m.fit[k][j].push_back(c[j][i]);
        if (cls != 0) continue;
        const auto it = byEvent.find((long long)c[9][i]);
        if (it == byEvent.end()) continue;
        nM++;
        for (int q = 0; q < 3; q++) m.trueCols[q].push_back(ce[q + 1][it->second]);
        m.smN++; m.smRec += AEffOfTheta(c[1][i], apScale); m.smTrue += AEffOfTheta(ce[2][it->second], apScale);
    }
    csv << run << "," << nS << "," << nB << "," << nM << "\n";
    printf(">>> %s: nS %.0f nB %.0f (CE matched %.0f)\n", run.c_str(), nS, nB, nM);
    m.totS += nS; m.totB += nB;
    t->GetCurrentFile()->Close(); ceT->GetCurrentFile()->Close();
    return true;
}

// true CE phi of the passing CE protons, for pfit_root.C (phi in column 1)
void WriteTruePhi(const std::vector<std::vector<double>>& cols){
    std::ofstream ph("ce_true_phi.csv"); ph.precision(10);
    ph << "phi,theta,LastAP\n";
    for (size_t i = 0; i < cols[0].size(); i++) ph << cols[0][i] << "," << cols[1][i] << "," << cols[2][i] << "\n";
}

void FitAtReconAngle(TCanvas& c, const std::string& hist, const std::string& title, const std::string& path, int color, double smearBias, const std::vector<std::vector<double>>& cols){
    PhiCosFit(&c, nullptr, "phiRelNDdeg", "thetaDeg", "", hist, title, path, {}, "", {"rThMin", "rThMax", "rPhHalf"}, {"r2ThMin", "r2ThMax", "r2PhHalf"}, color, smearBias, kNPhiBins, "", &cols);
}
}

// Merges 8_megaCutTube tracks of several runs into one phi cos fit (same cuts as F9)
// Run in an output folder with the sim's settings.csv
// Env: MERGE_RUNS=<dir>:<dir>..., relative ones under MERGE_BASE (default ../../..)
void F11_PhiMerged(){
    const char* envRuns = gSystem->Getenv("MERGE_RUNS");
    if (!envRuns || !*envRuns){Error("F11_PhiMerged", "MERGE_RUNS is empty (run folders separated by :)"); return;}
    const std::vector<std::string> runs = SplitRuns(envRuns);
    const char* envBase = gSystem->Getenv("MERGE_BASE");
    const std::string base = envBase && *envBase ? envBase : "../../..";

    const auto settings = ReadSettings();
    if (settings.count("PPValue")) gPTrue = settings.at("PPValue");
    const double apScale = settings.at("APScale");
    const double keCut = 0.9 * settings.at("BeamKE"); // kMegaKePercent of F9_PlotReconNew.cpp
    ROOT::EnableImplicitMT(NThreads());
    const std::string filt = MegaCutFilter(keCut);

    Merged m;
    std::ofstream csv("merged_counts.csv");
    csv << "run,nS,nB,nCEmatched\n";
    for (const std::string& r : runs){
        const std::string dir = r[0] == '/' ? r : base + "/" + r;
        if (!AddRun(m, r, dir, filt, apScale, csv)) return;
    }
    csv << "total," << m.totS << "," << m.totB << "," << m.smN << "\n";
    csv.close();
    const double smearBias = m.smN > 0 ? (m.smRec - m.smTrue) / m.smN : 0.0;
    printf(">>> merged: nS %.0f nB %.0f purity %.4f over %zu runs\n", m.totS, m.totB, m.totS / (m.totS + m.totB), runs.size());

    const std::string cutText = ", smeared total ZDC KE (all particles) above 90% of the beam KE, theta 0 to 1 degree, average tracker hits per hit plane = 1, exactly 1 reconstructed track in the event, at least 3 planes in the fit, "
                                + std::to_string(runs.size()) + " runs merged (" + Form("%.0f", settings.count("TotalNeutrons") ? settings.at("TotalNeutrons") * runs.size() / 1e6 : 0.0) + "M neutrons)";
    WriteTruePhi(m.trueCols);
    const std::string outDir = "plots/6_ReconNew_1/8_megaCutTube/2_phi_cosfit";
    gSystem->mkdir(outDir.c_str(), true);
    gStyle->SetOptStat(1111); gStyle->SetOptFit(11);
    TCanvas c("cMerged", "", 900, 650);
    // the CE recon protons at the true CE angle (F9 sample 0)
    PhiCosFit(&c, nullptr, "CEPhiNeuTrue", "CEThetaNeuTrue", "", "hPhiMergedCE",
              std::string("CE recon protons, CEPHI_NEUFRAME Distribution, the actual CE angle, A_{eff} from the CE #theta and LastAP") + cutText,
              outDir + "/1_phiBlock_cosfit_CE.pdf", {}, "LastAP", {}, {}, ClassColor(0), 0, kNPhiBins, "", &m.trueCols);
    // same CE protons fitted at the recon angle, as a test
    FitAtReconAngle(c, "hPhiMergedCEReco", std::string("CE recon protons, RECONPHIBL_ESTNEU Distribution, A_{eff} at the recon block #theta") + cutText,
                    outDir + "/4_phiBlock_cosfit_CE_reconAngle.pdf", ClassColor(0), smearBias, m.fit[0]);
    // every recon proton at the recon block angle (F9 sample 2)
    FitAtReconAngle(c, "hPhiMergedAll", std::string("total recon particles, RECONPHIBL_ESTNEU Distribution, A_{eff} at the recon block #theta") + cutText,
                    outDir + "/3_phiBlock_cosfit_all.pdf", ClassColor(2), smearBias, m.fit[2]);
    printf(">>> F11_PhiMerged: 2 plots in %s\n", outDir.c_str());
}
