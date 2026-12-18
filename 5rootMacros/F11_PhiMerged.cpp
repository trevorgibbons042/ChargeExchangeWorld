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
}

// The phi distribution and cos fit of the 8_megaCutTube of several runs merged into one sample (the 10 runs of 100M events of the 1B scan, newPhysics_801_1b_s<i>_0.5m/<E>GeV/4block).
// Run it in an output folder that holds the settings.csv of the sim (BeamKE, APScale, PPValue, nBlocks...); the runs come from the environment:
//   MERGE_RUNS=<folder>:<folder>:...   the run folders (each with cuts/cut_angles_all.root and cuts/cut_CE.root); a relative one is read from MERGE_BASE (default ../../..)
// Same cuts as the megaCut of F9_PlotReconNew.cpp (KE above 90% of the beam KE, theta 0 to 1 degree, average of 1 hit per plane, at least 3 planes, exactly 1 recon track), applied
// while each run is read, so only the rows that pass are kept (about 17k tracks per 100M events) and the 1B never sits in memory. Writes plots/6_ReconNew_1/8_megaCutTube/2_phi_cosfit/1_phiBlock_cosfit_CE.pdf
// (CE recon protons at the true CE angle, like F9) and 3_phiBlock_cosfit_all.pdf (every recon proton), plus merged_counts.csv (nS, nB per run, to check against each run's scan_stats.csv).
void F11_PhiMerged(){
    const char* envRuns = gSystem->Getenv("MERGE_RUNS");
    if (!envRuns || !*envRuns){Error("F11_PhiMerged", "MERGE_RUNS is empty (run folders separated by :)"); return;}
    std::vector<std::string> runs;
    {std::stringstream ss(envRuns); std::string s; while (std::getline(ss, s, ':')) if (!s.empty()) runs.push_back(s);}
    const char* envBase = gSystem->Getenv("MERGE_BASE");
    const std::string base = envBase && *envBase ? envBase : "../../..";

    const double rad = 180.0 / M_PI;
    const auto settings = ReadSettings();
    if (settings.count("PPValue")) gPTrue = settings.at("PPValue");
    const double apScale = settings.at("APScale");
    const double keCut = 0.9 * settings.at("BeamKE"); // kMegaKePercent of F9_PlotReconNew.cpp
    ROOT::EnableImplicitMT(NThreads());

    // the megaCut of F9 (PassEventCut with ke, theta 0 to 1, avgOne, firstTrack) and the fit window (phi strictly inside kBlockPhiLo to kBlockPhiHi, theta not NAN)
    const std::string filt = Form("evClass >= 0 && evClass <= 2 && zdcKEAllD > %.17g && thetaRelND * %.17g >= 0 && thetaRelND * %.17g <= 1 && nPlanesHitEv > 0 && nTrackerHitsEv == nPlanesHitEv && nPlanesUsed >= 3 && nRecoEv == 1 && phiRelND * %.17g > %.17g && phiRelND * %.17g < %.17g",
                                  keCut, rad, rad, rad, kBlockPhiLo, rad, kBlockPhiHi);
    const std::vector<std::string> exprs = {Form("phiRelND * %.17g", rad), Form("thetaRelND * %.17g", rad), Form("thetaRelNDMin * %.17g", rad), Form("thetaRelNDMax * %.17g", rad), "phiRelNDHalf",
                                            Form("thetaRelNDBMin * %.17g", rad), Form("thetaRelNDBMax * %.17g", rad), "phiRelNDBHalf", "evClass", "fEvent"};

    std::vector<std::vector<double>> fit[3]; // fit[k]: phi, theta, rThMin, rThMax, rPhHalf, r2ThMin, r2ThMax, r2PhHalf of the evClass <= k tracks (k = 0: CE only, 1: CE + CE mix, 2: all), all at the recon angle
    for (int k = 0; k < 3; k++) fit[k].assign(8, {});
    std::vector<std::vector<double>> trueCols(3); // the CE recon tracks at the true CE angle: phi, theta, LastAP
    double smN = 0, smRec = 0, smTrue = 0; // for the A_eff bias of the recon theta, like F9
    std::ofstream csv("merged_counts.csv");
    csv << "run,nS,nB,nCEmatched\n";
    double totS = 0, totB = 0;
    for (const std::string& r : runs){
        const std::string dir = (!r.empty() && r[0] == '/') ? r : base + "/" + r;
        TTree* t = OpenCut((dir + "/cuts/cut_angles_all.root").c_str(), "AnglesRaw");
        TTree* ceT = OpenCut((dir + "/cuts/cut_CE.root").c_str(), "ChargeExchange_values");
        if (!t || !ceT){Error("F11_PhiMerged", "no cut_angles_all.root or cut_CE.root in %s", dir.c_str()); return;}
        gROOT->cd();
        const auto ce = Columns(ceT, {"fEvent", "CEPhiNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "CEThetaNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "LastAP"});
        std::map<long long, size_t> byEvent;
        for (size_t i = 0; i < ce[0].size(); i++) byEvent.emplace((long long)ce[0][i], i);
        const auto c = Columns(t, exprs, filt);
        double nS = 0, nB = 0, nM = 0;
        for (size_t i = 0; i < c[0].size(); i++){
            const int cls = (int)c[8][i];
            if (cls <= 1) nS++; else nB++;
            for (int k = 0; k < 3; k++) if (cls <= k) for (int j = 0; j < 8; j++) fit[k][j].push_back(c[j][i]);
            if (cls == 0){
                const auto it = byEvent.find((long long)c[9][i]);
                if (it == byEvent.end()) continue;
                nM++;
                trueCols[0].push_back(ce[1][it->second]); trueCols[1].push_back(ce[2][it->second]); trueCols[2].push_back(ce[3][it->second]);
                smN++; smRec += AEffOfTheta(c[1][i], apScale); smTrue += AEffOfTheta(ce[2][it->second], apScale);
            }
        }
        csv << r << "," << nS << "," << nB << "," << nM << "\n";
        printf(">>> %s: nS %.0f nB %.0f (CE matched %.0f)\n", r.c_str(), nS, nB, nM);
        totS += nS; totB += nB;
        t->GetCurrentFile()->Close(); ceT->GetCurrentFile()->Close();
    }
    csv << "total," << totS << "," << totB << "," << smN << "\n";
    csv.close();
    const double smearBias = smN > 0 ? (smRec - smTrue) / smN : 0.0;
    printf(">>> merged: nS %.0f nB %.0f purity %.4f over %zu runs\n", totS, totB, totS / (totS + totB), runs.size());

    const std::string cutText = ", smeared total ZDC KE (all particles) above 90% of the beam KE, theta 0 to 1 degree, average tracker hits per hit plane = 1, exactly 1 reconstructed track in the event, at least 3 planes in the fit, "
                                + std::to_string(runs.size()) + " runs merged (" + Form("%.0f", settings.count("TotalNeutrons") ? settings.at("TotalNeutrons") * runs.size() / 1e6 : 0.0) + "M neutrons)";
    {   // the true CE phi of the CE recon protons that pass the megaCut (the column of the CE fit below), for the poster style plot (pfit_root.C reads a csv with phi in the first column)
        std::ofstream ph("ce_true_phi.csv"); ph.precision(10);
        ph << "phi,theta,LastAP\n";
        for (size_t i = 0; i < trueCols[0].size(); i++) ph << trueCols[0][i] << "," << trueCols[1][i] << "," << trueCols[2][i] << "\n";
    }
    gSystem->mkdir("plots/6_ReconNew_1/8_megaCutTube/2_phi_cosfit", true);
    gStyle->SetOptStat(1111); gStyle->SetOptFit(11);
    TCanvas c("cMerged", "", 900, 650);
    const int nBins = 33;
    {   // the CE recon protons at the true CE angle (F9 sample 0)
        PhiCosFit(&c, nullptr, "CEPhiNeuTrue", "CEThetaNeuTrue", "", "hPhiMergedCE",
                  std::string("CE recon protons, CEPHI_NEUFRAME Distribution, the actual CE angle, A_{eff} from the CE #theta and LastAP") + cutText,
                  "plots/6_ReconNew_1/8_megaCutTube/2_phi_cosfit/1_phiBlock_cosfit_CE.pdf", {}, "LastAP", {}, {}, ClassColor(0), 0, nBins, "", &trueCols);
    }
    {   // the same CE recon protons, fitted at the recon block angle in the est neutron frame like the all recon fit (a test: CE at the recon angle against the CE at the true angle above)
        PhiCosFit(&c, nullptr, "phiRelNDdeg", "thetaDeg", "", "hPhiMergedCEReco",
                  std::string("CE recon protons, RECONPHIBL_ESTNEU Distribution, A_{eff} at the recon block #theta") + cutText,
                  "plots/6_ReconNew_1/8_megaCutTube/2_phi_cosfit/4_phiBlock_cosfit_CE_reconAngle.pdf", {}, "", {"rThMin", "rThMax", "rPhHalf"}, {"r2ThMin", "r2ThMax", "r2PhHalf"}, ClassColor(0), smearBias, nBins, "", &fit[0]);
    }
    {   // every recon proton at the recon block angle (F9 sample 2)
        PhiCosFit(&c, nullptr, "phiRelNDdeg", "thetaDeg", "", "hPhiMergedAll",
                  std::string("total recon particles, RECONPHIBL_ESTNEU Distribution, A_{eff} at the recon block #theta") + cutText,
                  "plots/6_ReconNew_1/8_megaCutTube/2_phi_cosfit/3_phiBlock_cosfit_all.pdf", {}, "", {"rThMin", "rThMax", "rPhHalf"}, {"r2ThMin", "r2ThMax", "r2PhHalf"}, ClassColor(2), smearBias, nBins, "", &fit[2]);
    }
    printf(">>> F11_PhiMerged: 2 plots in plots/6_ReconNew_1/8_megaCutTube/2_phi_cosfit\n");
}
