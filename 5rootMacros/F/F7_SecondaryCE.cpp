#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "TF1.h"
#include "TMath.h"
#include "TCanvas.h"
#include "TROOT.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"

#include "CutFiles.h"
#include "FitCore.h"
#include "TreeColumns.h"


static const char* const kGroupName[4] = {"beam neutron", "neutronInelastic", "protonInelastic", "all other creators"};
static const char* const kZdcNote = "event has ZDC KE"; // the cut of every plot built from the ZDC KE, named in its title

// CE groups: 0 beam neutron, 1 neutronInelastic, 2 protonInelastic, 3 other
struct CeInfo {int group; double x, vz;};
typedef std::map<std::pair<int, int>, CeInfo> CeMap; // key (fEvent, CE neutron TrackID)

struct SecPages {
    TCanvas& canvas;
    const std::string outDir;
    std::set<std::string> numbersStarted;

    void save(TH1* h, const std::string& file){
        WritePlotNumbers(h, outDir + file, numbersStarted);
        canvas.SaveAs((outDir + file).c_str());
    }

    // style of the 4 creator curves h[0..3]; h[0] is drawn first and sets the log y range
    static void styleGroups(TH1D* h){
        const int gColor[4] = {kBlack, CbCE(), CbProton(), CbAll()};
        double hMax = 0;
        for (int g = 0; g < 4; g++){h[g].SetLineColor(gColor[g]); h[g].SetLineWidth(2); h[g].SetStats(0); hMax = std::max(hMax, h[g].GetMaximum());}
        h[0].SetMinimum(0.5); h[0].SetMaximum(2.0 * hMax);
    }

    // overlays h[0..3] with legend, writes csv and pdf (caller clears the canvas, sets log y)
    void saveGroups(TH1D* h, const std::string& file, double legLo, const std::function<std::string(int)>& label, TObject* extra = nullptr){
        TLegend leg(0.745, legLo, 0.99, 0.88); leg.SetTextSize(0.016);
        for (int g = 0; g < 4; g++){h[g].Draw(g ? "hist same" : "hist"); leg.AddEntry(&h[g], label(g).c_str(), "l");}
        if (extra) extra->Draw();
        leg.Draw();
        save(&h[0], file);
    }

    std::function<std::string(int)> countLabel(TH1D* h){
        return [h](int g){return std::string(Form("%s (%.0f)", kGroupName[g], h[g].GetEntries()));};
    }
};

// f(group, event, CE neutron TrackID, smeared KE, CE) for every CE with a group and a ZDC KE
template <class F> static void ForEachCeWithKE(const CeMap& ces, const std::map<int, double>& evKE, F f){
    for (const auto& [key, ce] : ces){
        const auto it = evKE.find(key.first);
        if (it != evKE.end()) f(ce.group, key.first, ce, it->second);
    }
}

static std::string CutNote80(double cutKE){return Form("%s, 80%% KE cut = %.0f MeV", kZdcNote, cutKE);}

// fEvent -> RECONPHI_ESTNEU, RECONTHETA_ESTNEU (deg) of CE recon events with a tube;
// then theta min, max (deg), phi half width (rad)
static std::map<int, std::array<double, 5>> ReadReconEst(TTree* raw){
    std::map<int, std::array<double, 5>> reconEst;
    const auto rr = Columns(raw, {"fEvent", "phiRelN * 180 / TMath::Pi()", "thetaRelN * 180 / TMath::Pi()", "thetaRelNMin * 180 / TMath::Pi()", "thetaRelNMax * 180 / TMath::Pi()", "phiRelNHalf"}, "isFromCE == 1 && thetaRelN >= 0");
    for (size_t i = 0; i < rr[0].size(); i++) reconEst[(int)rr[0][i]] = {rr[1][i], rr[2][i], rr[3][i], rr[4][i], rr[5][i]};
    gROOT->cd();
    return reconEst;
}

// y component of the CE neutron polarization, every CE: beam neutron (black) and secondary neutrons (red), log y
static void PlotPolY(SecPages& pages, TH1D& hYprim, TH1D& hYsec, long long nPrim, long long nSec){
    const std::string polYFile = "2_polarization/3_CEpolY_distribution.pdf";
    pages.canvas.SetLogy(1);
    hYprim.SetLineColor(kBlack); hYsec.SetLineColor(CbCE());
    hYprim.SetLineWidth(2); hYsec.SetLineWidth(2); hYprim.SetStats(0);
    hYprim.SetMinimum(0.5);
    hYprim.SetMaximum(2.0 * std::max(hYprim.GetMaximum(), hYsec.GetMaximum()));
    hYprim.SetTitle(PlotTitle(polYFile, "y component of the polarization of the neutron doing CE in the carbon blocks, no cuts;CEPolY;Count").c_str());
    hYprim.Draw("hist"); hYsec.Draw("hist same");
    TLegend legY(0.745, 0.75, 0.99, 0.88); legY.SetTextSize(0.016);
    legY.AddEntry(&hYprim, Form("beam neutron (%lld), mean %.3f", nPrim, hYprim.GetMean()), "l");
    legY.AddEntry(&hYsec, Form("secondary (%lld), mean %.3f", nSec, hYsec.GetMean()), "l");
    legY.Draw();
    pages.save(&hYprim, polYFile);
    pages.canvas.SetLogy(0);
}

static void SaveCountHist(SecPages& pages, TH1D& h, const std::string& file, double labelSize, const std::string& title){
    h.SetLineColor(kBlack); h.SetLineWidth(2); h.SetStats(0);
    h.SetMinimum(0.5);
    h.GetXaxis()->SetLabelSize(labelSize); h.GetXaxis()->SetTitleOffset(1.6); // creator names are long, keep them clear of the axis title
    h.SetTitle(PlotTitle(file, title).c_str());
    pages.canvas.Clear(); pages.canvas.SetLogy(1);
    h.Draw("hist");
    pages.save(&h, file);
}

static void PlotCreatorCounts(SecPages& pages, const std::map<std::string, long long>& byCreator, long long nPrim, long long nSec, double fracSec){
    const int nCreators = byCreator.size();
    TH1D hCreator("hCreator", "", nCreators, 0, nCreators);
    int bin = 1;
    // beam neutron ("primary") on the left, then by count
    std::vector<std::pair<std::string, long long>> ordered(byCreator.begin(), byCreator.end());
    std::sort(ordered.begin(), ordered.end(), [](const auto& l, const auto& r){return l.second > r.second;});
    for (const auto& [name, n] : ordered){hCreator.SetBinContent(bin, n); hCreator.GetXaxis()->SetBinLabel(bin, name.c_str()); bin++;}
    pages.canvas.SetBottomMargin(0.15);
    SaveCountHist(pages, hCreator, "1_counts/2_CE_count_by_creator.pdf", 0.025, Form("CE in the carbon blocks by the process that made the CE neutron, %.1f%% from secondary neutrons, no cuts;Creator process;Count", fracSec));

    TH1D hSplit("hSplit", "", 2, 0, 2);
    hSplit.SetBinContent(1, nPrim); hSplit.GetXaxis()->SetBinLabel(1, "primary");
    hSplit.SetBinContent(2, nSec); hSplit.GetXaxis()->SetBinLabel(2, "all other neutron sources");
    SaveCountHist(pages, hSplit, "1_counts/4_CE_count_primary_vs_secondary.pdf", 0.03, Form("CE in the carbon blocks, beam neutron and all other neutron sources, %.1f%% from the other sources, no cuts;Neutron source;Count", fracSec));
}

// 5_P_fit_if_inelastic_fixed.pdf: P now, and estimated if inelastic neutrons were polarized like beam ones
// P = 2 <cos phi> / <A>; P_est = P(beam neutron CE) * (N_beam + N_fixed) / N_all
// returns the P line printed at the end
static std::string PlotPFix(SecPages& pages, std::map<std::string, long long> byCreator, long long nPrim, long long nSec, const double sA[2], const double sCos[2]){
    const std::string pFile = "2_polarization/5_P_fit_if_inelastic_fixed.pdf";
    const double ppValue = ReadSettings().at("PPValue");
    const double nAll = nPrim + nSec, pPrim = std::clamp(2 * sCos[0] / sA[0], -1.0, 1.0), pAll = std::clamp(2 * (sCos[0] + sCos[1]) / (sA[0] + sA[1]), -1.0, 1.0); // P is a polarization
    const double errPrim = std::sqrt(2.0 / nPrim) / std::fabs(sA[0] / nPrim), errAll = std::sqrt(2.0 / nAll) / std::fabs((sA[0] + sA[1]) / nAll);
    const long long nNeutronInel = byCreator.count("neutronInelastic") ? byCreator["neutronInelastic"] : 0, nProtonInel = byCreator.count("protonInelastic") ? byCreator["protonInelastic"] : 0;
    TH1D hP("hPfix", "", 5, 0, 5);
    const char* pName[5] = {"input PPValue", "now, all CE", "neutronInelastic fixed (est.)", "neutron + protonInelastic fixed (est.)", "beam neutron CE only"};
    const double pVal[5] = {ppValue, pAll, pPrim * (nPrim + nNeutronInel) / nAll, pPrim * (nPrim + nNeutronInel + nProtonInel) / nAll, pPrim};
    const double pErr[5] = {0, errAll, errPrim * (nPrim + nNeutronInel) / nAll, errPrim * (nPrim + nNeutronInel + nProtonInel) / nAll, errPrim};
    for (int i = 0; i < 5; i++){hP.SetBinContent(i + 1, pVal[i]); hP.SetBinError(i + 1, pErr[i]); hP.GetXaxis()->SetBinLabel(i + 1, pName[i]);}
    hP.SetLineColor(kBlack); hP.SetLineWidth(2); hP.SetStats(0);
    hP.SetMinimum(0); hP.SetMaximum(1.0);
    hP.GetXaxis()->SetLabelSize(0.022); hP.GetXaxis()->SetTitleOffset(1.6);
    hP.SetTitle(PlotTitle(pFile, "Fitted polarization P of the CE protons, CEPHI_NEUFRAME (true neutron frame), now and if the neutronInelastic and protonInelastic neutrons were polarized like the beam neutron, no cuts;;P").c_str());
    pages.canvas.Clear(); pages.canvas.SetLogy(0);
    hP.Draw("hist");
    TLine pRef(0, ppValue, 5, ppValue); pRef.SetLineStyle(3); pRef.SetLineWidth(2); pRef.SetLineColor(CbCE()); pRef.Draw(); // input PPValue
    pages.save(&hP, pFile);
    return Form("P: all %.3f +- %.3f, beam only %.3f, est fix nInel %.3f, est fix n+p inel %.3f", pAll, errAll, pPrim, pVal[2], pVal[3]);
}

static void PlotKE(SecPages& pages, const CeMap& ces, const std::map<int, double>& evKE, double cutKE){
    TH1D hKE[4]; // smeared ZDC KE
    for (int g = 0; g < 4; g++) hKE[g] = TH1D(Form("hKE%d", g), "", 100, 0, KeAxisMax()); // 30000 MeV at 25 GeV/c, FitCore.h
    long long nAbove[4] = {0, 0, 0, 0}; // CE of each creator whose event is above the cut
    ForEachCeWithKE(ces, evKE, [&](int g, int, const CeInfo&, double piDE){hKE[g].Fill(piDE); if (piDE > cutKE) nAbove[g]++;});
    SecPages::styleGroups(hKE);
    const std::string cutFile = "3_energy/8_CE_proton_smeared_KE_cut80_by_creator.pdf";
    pages.canvas.Clear(); pages.canvas.SetLogy(1);
    hKE[0].SetTitle(PlotTitle(cutFile, Form("Smeared ZDC KE sum of the event, one entry per CE, by the process that made the CE neutron, %s, 80%% KE cut = %.0f MeV;Smeared ZDC KE zdcKEAllD (MeV);Count", kZdcNote, cutKE)).c_str());
    TLine cutLine(cutKE, 0.5, cutKE, hKE[0].GetMaximum()); cutLine.SetLineStyle(2); cutLine.SetLineWidth(2);
    pages.saveGroups(hKE, cutFile, 0.55, [&](int g){return std::string(Form("%s %lld/%.0f (%.0f%%)", kGroupName[g], nAbove[g], hKE[g].GetEntries(), 100.0 * nAbove[g] / std::max(1.0, hKE[g].GetEntries())));}, &cutLine);
    pages.canvas.SetLogy(0);
}

static void PlotCeX(SecPages& pages, const std::vector<double> (&xs)[4], double xLo, double xHi, const CeMap& ces, const std::map<int, double>& evKE, double cutKE){
    const std::string xFile = "4_position/9_CE_x_position_by_creator.pdf";
    const double xPad = 0.02 * (xHi - xLo) + 1e-6;
    TH1D hX[4];
    for (int g = 0; g < 4; g++){
        hX[g] = TH1D(Form("hX%d", g), "", 100, xLo - xPad, xHi + xPad);
        for (double x : xs[g]) hX[g].Fill(x);
    }
    SecPages::styleGroups(hX);
    hX[0].SetTitle(PlotTitle(xFile, "x position of the neutron at the CE in the carbon blocks, by the process that made the CE neutron, no cuts;x (mm);Count").c_str());
    pages.canvas.Clear(); pages.canvas.SetLogy(1);
    pages.saveGroups(hX, xFile, 0.65, pages.countLabel(hX));
    const std::string xCutFile = "4_position/10_CE_x_position_cut80_by_creator.pdf";
    TH1D hXc[4];
    for (int g = 0; g < 4; g++) hXc[g] = TH1D(Form("hXc%d", g), "", 100, xLo - xPad, xHi + xPad);
    ForEachCeWithKE(ces, evKE, [&](int g, int, const CeInfo& ce, double piDE){if (piDE > cutKE) hXc[g].Fill(ce.x);});
    SecPages::styleGroups(hXc);
    hXc[0].SetTitle(PlotTitle(xCutFile, "x position of the neutron at the CE, by the process that made the CE neutron, " + CutNote80(cutKE) + ";x (mm);Count").c_str());
    pages.canvas.Clear();
    pages.saveGroups(hXc, xCutFile, 0.65, [&](int g){return std::string(Form("%s %.0f/%.0f (%.0f%%)", kGroupName[g], hXc[g].GetEntries(), hX[g].GetEntries(), 100.0 * hXc[g].GetEntries() / std::max(1.0, hX[g].GetEntries())));});
}

// cos phi fit, only P free, A_eff fixed: beam neutron CE (red) and all carbon CE (black)
// keep(k) picks CE rows, what is added to the title
static void PlotPhiFit(SecPages& pages, const std::string& phiFile, const std::string& what, const std::vector<double>& ceEvent, const std::vector<double>& ceTrack,
                       const std::map<int, std::array<double, 5>>& reconEst, double apScaleCE, const std::function<bool(Long64_t)>& keep){
    TH1D hPhi[2] = {TH1D("hPhiAll", "", 50, 0, 360), TH1D("hPhiBeam", "", 50, 0, 360)};
    PhiRange phiRng[2]; AMean sAng[2]; long long nPhi[2] = {0, 0}; // sAng: A_eff per proton, mean and error fix A in the fit
    std::vector<double> phiV[2];
    for (Long64_t k = 0; k < (Long64_t)ceEvent.size(); k++){
        if (!keep(k)) continue;
        const auto est = reconEst.find((int)ceEvent[k]); // the recon fit of the event of this CE, in the estimated neutron frame
        if (est == reconEst.end()) continue;
        const double phiDeg = est->second[0], aEff = AEffOfTheta(est->second[1], apScaleCE), aLo = AEffOfTheta(est->second[2], apScaleCE), aHi = AEffOfTheta(est->second[3], apScaleCE); const int trackID = (int)ceTrack[k];
        for (int g = 0; g < 2; g++){
            if (g == 1 && trackID != 1) continue;
            hPhi[g].Fill(phiDeg); phiV[g].push_back(phiDeg); nPhi[g]++;
            if (std::isfinite(aLo) && std::isfinite(aHi)){sAng[g].Add(aEff, aLo, aHi); if (std::isfinite(est->second[4])) phiRng[g].Add(est->second[4]);}
            else sAng[g].Add(aEff);
        }
    }
    const char* phiName[2] = {"all CE", "beam neutron CE (TrackID 1)"};
    const int phiColor[2] = {kBlack, CbCE()};
    TF1 phiFit[2];
    PFit ufBox[2];
    double phiMax = 0;
    for (int g = 0; g < 2; g++){
        ufBox[g] = UnbinnedP(phiV[g], sAng[g], 0, 360, nullptr, true, &phiRng[g]); // unbinned fit (FitCore.h), A fixed to the mean
        phiFit[g] = *AddUnbinnedFit(&hPhi[g], Form("fPhiCos%d", g), ufBox[g], sAng[g].Mean(), sAng[g].Err(), false); // in the function list for fit_values.csv, a copy here for the dashed curve
        phiFit[g].ResetBit(TF1::kNotDraw);
        hPhi[g].SetLineColor(phiColor[g]); hPhi[g].SetLineWidth(2); hPhi[g].SetStats(0);
        phiFit[g].SetLineColor(phiColor[g]); phiFit[g].SetLineStyle(2); phiFit[g].SetLineWidth(2);
        phiMax = std::max(phiMax, hPhi[g].GetMaximum());
    }
    hPhi[0].SetMinimum(0); hPhi[0].SetMaximum(1.5 * phiMax); // headroom for the fit text
    hPhi[0].SetTitle(PlotTitle(phiFile, "CE recon protons, RECONPHI_ESTNEU (estimated neutron frame), unbinned cos fit N(#phi) #propto 1 + P A_{eff} cos#phi with A_{eff} fixed, beam neutron CE vs all CE" + what + ";Angle (degrees);Count").c_str());
    pages.canvas.Clear(); pages.canvas.SetLogy(0);
    hPhi[0].Draw("hist"); hPhi[1].Draw("hist same");
    phiFit[0].DrawCopy("same"); phiFit[1].DrawCopy("same");
    TLegend legPhi(0.745, 0.45, 0.99, 0.55); legPhi.SetTextSize(0.016);
    for (int g = 0; g < 2; g++) legPhi.AddEntry(&hPhi[g], Form("%s (%lld)", g ? "beam CE" : "all CE", nPhi[g]), "l");
    legPhi.Draw();
    // the fit results go in the plot area, the legend box is too narrow for them
    TLatex txPhi; txPhi.SetNDC(); txPhi.SetTextSize(0.022);
    for (int g = 0; g < 2; g++){ // two lines per curve, inside the plot area
        txPhi.SetTextColor(phiColor[g]);
        txPhi.DrawLatex(0.13, 0.875 - 0.10 * g, Form("%s,   P = %.3f #pm %.3f", phiName[g], ufBox[g].p, ufBox[g].err));
        txPhi.DrawLatex(0.13, 0.845 - 0.10 * g, Form("%s = %.4f #pm %.4f,   %lld CE protons", AEffEq(), sAng[g].Mean(), sAng[g].Err(), nPhi[g]));
    }
    pages.save(&hPhi[0], phiFile);
}

// 16, 17: CE neutron vertex z (CEVertexZ, mm) by creator; 17 above the 80% KE cut
static void PlotVertexZ(SecPages& pages, const CeMap& ces, double vLo, double vHi, const std::map<int, double>& evKE, double cutKE){
    const double vPad = 0.02 * (vHi - vLo) + 1e-6;
    const std::string vFile[2] = {"4_position/16_CE_neutron_vertex_z_by_creator.pdf", "4_position/17_CE_neutron_vertex_z_cut80_by_creator.pdf"};
    TH1D hV[2][4];
    for (int q = 0; q < 2; q++) for (int g = 0; g < 4; g++) hV[q][g] = TH1D(Form("hV%d_%d", q, g), "", 100, vLo - vPad, vHi + vPad);
    for (const auto& [key, ce] : ces) hV[0][ce.group].Fill(ce.vz);
    ForEachCeWithKE(ces, evKE, [&](int g, int, const CeInfo& ce, double piDE){if (piDE > cutKE) hV[1][g].Fill(ce.vz);});
    for (int q = 0; q < 2; q++){
        SecPages::styleGroups(hV[q]);
        const std::string cutNote = q ? ", " + CutNote80(cutKE) : ", no cuts";
        hV[q][0].SetTitle(PlotTitle(vFile[q], "z position where the CE neutron was made, by the process that made it" + cutNote + ";z (mm);Count").c_str());
        pages.canvas.Clear(); pages.canvas.SetLogy(1);
        pages.saveGroups(hV[q], vFile[q], 0.65, pages.countLabel(hV[q]));
    }
    pages.canvas.SetLogy(0);
}

// 14, 15: x of the CE proton at its first tracker by creator; 15 above the 80% KE cut
// protons are matched to their CE neutron on (fEvent, ParentID)
static void PlotFirstTrackerX(SecPages& pages, TTree* pt, const CeMap& ces, const std::map<int, double>& evKE, double cutKE){
    struct FirstHit {double z, x, y; int group;};
    std::map<std::pair<int, int>, FirstHit> firstHit;
    const auto ptCol = Columns(pt, {"fEvent", "ParentID", "TrackID", "fX", "fY", "fZ"}); // read once, multithreaded, every row in entry order
    for (size_t k = 0; k < ptCol[0].size(); k++){
        const int piEvent = (int)ptCol[0][k], piParent = (int)ptCol[1][k], piTrack = (int)ptCol[2][k]; const double piX = ptCol[3][k], piY = ptCol[4][k], piZ = ptCol[5][k];
        const auto it = ces.find({piEvent, piParent});
        if (it == ces.end()) continue;
        const auto [hit, isNew] = firstHit.try_emplace({piEvent, piTrack}, FirstHit{piZ, piX, piY, it->second.group});
        if (!isNew && piZ < hit->second.z) hit->second = {piZ, piX, piY, it->second.group};
    }
    const std::string trkFile[2] = {"4_position/14_first_tracker_x_by_creator.pdf", "4_position/15_first_tracker_x_cut80_by_creator.pdf"};
    for (int q = 0; q < 2; q++){
        TH1D hT[4];
        std::vector<double> tx[4];
        double tLo = 1e30, tHi = -1e30;
        for (const auto& [key, h] : firstHit){
            if (q && !(evKE.count(key.first) && evKE.at(key.first) > cutKE)) continue;
            tx[h.group].push_back(h.x); tLo = std::min(tLo, h.x); tHi = std::max(tHi, h.x);
        }
        const double tPad = 0.02 * (tHi - tLo) + 1e-6;
        for (int g = 0; g < 4; g++){
            hT[g] = TH1D(Form("hT%d_%d", q, g), "", 100, tLo - tPad, tHi + tPad);
            for (double x : tx[g]) hT[g].Fill(x);
        }
        SecPages::styleGroups(hT);
        const std::string cutNote = q ? ", hit tracker and " + CutNote80(cutKE) : ", hit tracker (cut_ParentTracker)";
        hT[0].SetTitle(PlotTitle(trkFile[q], "x position where the CE proton first enters a tracker, by the process that made the CE neutron" + cutNote + ";x (mm);Count").c_str());
        pages.canvas.Clear(); pages.canvas.SetLogy(1);
        pages.saveGroups(hT, trkFile[q], 0.65, pages.countLabel(hT));
    }
    pages.canvas.SetLogy(0);
}

// 12, 13: the same count by creator, over events with a CE of that creator
static void PlotCePerEvent(SecPages& pages, const CeMap& ces, const std::map<int, double>& evKE, double cutKE){
    std::map<int, int> nEvG[2][4]; // [0] every CE, [1] above the cut
    ForEachCeWithKE(ces, evKE, [&](int g, int piEvent, const CeInfo&, double piDE){nEvG[0][g][piEvent]++; if (piDE > cutKE) nEvG[1][g][piEvent]++;});
    const std::string nGFile[2] = {"1_counts/12_CE_protons_per_event_by_creator.pdf", "1_counts/13_CE_protons_per_event_cut80_by_creator.pdf"};
    for (int q = 0; q < 2; q++){
        TH1D hNG[4];
        for (int g = 0; g < 4; g++){
            hNG[g] = TH1D(Form("hNG%d_%d", q, g), "", 10, 0.5, 10.5);
            for (const auto& [ev, n] : nEvG[q][g]) hNG[g].Fill(n);
        }
        SecPages::styleGroups(hNG);
        const std::string cutNote = q ? ", " + CutNote80(cutKE) : std::string(", ") + kZdcNote + ", no KE cut";
        hNG[0].SetTitle(PlotTitle(nGFile[q], "CE per event by the process that made the CE neutron" + cutNote + ";CE of that creator in the event;Events").c_str());
        pages.canvas.Clear(); pages.canvas.SetLogy(1);
        pages.saveGroups(hNG, nGFile[q], 0.65, [&](int g){return std::string(Form("%s (%.0f events), mean %.3f", kGroupName[g], hNG[g].GetEntries(), hNG[g].GetMean()));});
    }
    pages.canvas.SetLogy(0);
}

void F7_SecondaryCE(){
    FastJit();
    ROOT::EnableImplicitMT(NThreads()); // implicit MT for the file reads (NThreads: ANA_NTHREADS, FitCore.h)
    gStyle->SetOptStat(0);
    // CE and their children's first tracker protons come from cuts/cut_CE.root, so every row passes
    TTree* cePtr = OpenCut("cuts/cut_CE.root", "ChargeExchange_values");
    if (!cePtr){Error("SecondaryCE", "no cuts/cut_CE.root (run CutPlots.cpp (events))"); return;}
    TTree& ce = *cePtr;
    gROOT->cd();
    const std::string outDir = "plots/7_secondaryCE/";
    for (const char* sub : {"1_counts", "2_polarization", "3_energy", "4_position", "5_phi_cosfit"}) gSystem->mkdir((outDir + sub).c_str(), true); // one folder per kind of plot

    // Columns: every row in entry order; CECreator is a char leaf read as std::string
    std::vector<std::string> ceExprs = {"fEvent", "TrackID", "CEPolY", "CEPhiNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ)", "fX", "fY", "CEThetaNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "CEVertexZ"};
    const auto ceCol = Columns(&ce, ceExprs);
    const auto& ceEvent = ceCol[0], &ceTrack = ceCol[1], &cePolY = ceCol[2], &cePhiLab = ceCol[3], &ceX = ceCol[4], &ceYv = ceCol[5], &ceTheta = ceCol[6]; // ceTheta: CETHETA_NEUFRAME (deg), A_eff from 0.05 deg bins (AEffOfTheta)
    TTree* raw = OpenCut("cuts/cut_angles_all.root", "AnglesRaw");
    if (!raw){Error("SecondaryCE", "no cuts/cut_angles_all.root (run ReconAngleAll.cpp)"); return;}
    const std::map<int, std::array<double, 5>> reconEst = ReadReconEst(raw);
    const double apScaleCE = ReadSettings().at("APScale");
    const auto ceCreator = Columns<std::string>(&ce, {"std::string(CECreator.data())"})[0];
    const Long64_t nCE = ceEvent.size();
    const auto creatorGroup = [](const std::string& c){return c == "primary" ? 0 : c == "neutronInelastic" ? 1 : c == "protonInelastic" ? 2 : 3;};
    CeMap ces;
    double sA[2] = {0, 0}, sCos[2] = {0, 0}; // A and cos(phi) sums of beam (0) and secondary (1) CE, for the P estimate
    TH1D hYprim("hYprim", "", 42, -1.05, 1.05), hYsec("hYsec", "", 42, -1.05, 1.05); // CEPolY of the beam neutron and of the secondary neutrons
    std::map<std::string, long long> byCreator;
    long long nPrim = 0, nSec = 0;
    std::vector<double> xs[4]; // x of the neutron at the CE by creator group, for the x plots below
    double xLo = 1e30, xHi = -1e30;
    double vLo = 1e30, vHi = -1e30;
    for (Long64_t k = 0; k < nCE; k++){
        const int fEvent = (int)ceEvent[k], trackID = (int)ceTrack[k];
        const int g = trackID == 1 ? 0 : 1;
        (g == 0 ? hYprim : hYsec).Fill(cePolY[k]);
        sA[g] += AEffOfTheta(ceTheta[k], apScaleCE); sCos[g] += std::cos(cePhiLab[k]);
        if (g == 0) nPrim++; else nSec++;
        byCreator[ceCreator[k]]++;
        const int creator = creatorGroup(ceCreator[k]);
        const double vz = ceCol[7][k];
        ces[{fEvent, trackID}] = {creator, ceX[k], vz};
        xs[creator].push_back(ceX[k]); xLo = std::min(xLo, ceX[k]); xHi = std::max(xHi, ceX[k]);
        vLo = std::min(vLo, vz); vHi = std::max(vHi, vz);
    }
    const double fracSec = 100.0 * nSec / std::max<long long>(1, nPrim + nSec);

    gStyle->SetStatX(0.99); gStyle->SetStatW(0.19); gStyle->SetNdivisions(505, "X");
    TCanvas canvas("cSecCE", "Plots", 1500, 1200);
    canvas.SetRightMargin(0.30);
    SecPages pages{canvas, outDir, {}};

    PlotPolY(pages, hYprim, hYsec, nPrim, nSec);
    PlotCreatorCounts(pages, byCreator, nPrim, nSec, fracSec);
    const std::string pLine = PlotPFix(pages, byCreator, nPrim, nSec, sA, sCos);

    // ZDC KE is an event column (all particles; 0 no hit, -1 / NAN no sim column),
    // read once per event from Events; nRecoEv > 0 events have rows in AnglesRaw
    if (!EventsTree()){Error("SecondaryCE", "no cuts/cut_events.root (run ReconAngleAll.cpp)"); return;}
    const auto keCol = ColumnsUnordered(EventsTree(), {"fEvent", "zdcKEAllD"}, "nRecoEv > 0");
    std::map<int, double> evKE; // fEvent -> smeared ZDC KE, only the events that have a ZDC KE
    for (size_t k = 0; k < keCol[0].size(); k++) if (std::isfinite(keCol[1][k]) && keCol[1][k] > 0) evKE[(int)keCol[0][k]] = keCol[1][k];
    const double cutKE = 0.80 * kBeamKE; // MeV, 80% of the beam KE, the cut on the smeared ZDC KE zdcKEAllD of the event
    PlotKE(pages, ces, evKE, cutKE);
    PlotCeX(pages, xs, xLo, xHi, ces, evKE, cutKE);
    PlotPhiFit(pages, "5_phi_cosfit/18_phiRe_cosfit_beam_vs_all.pdf", ", no cuts", ceEvent, ceTrack, reconEst, apScaleCE, [](Long64_t){return true;});
    // plot 19: plot 18 for CE with vertex within 1 mm of the beam axis (not scattered before CE)
    PlotPhiFit(pages, "5_phi_cosfit/19_phiRe_cosfit_beam_vs_all_vertex1mm.pdf", ", CE vertex within |x|,|y| #leq 1 mm", ceEvent, ceTrack, reconEst, apScaleCE, [&](Long64_t k){return std::fabs(ceX[k]) <= 1 && std::fabs(ceYv[k]) <= 1;});
    PlotVertexZ(pages, ces, vLo, vHi, evKE, cutKE);
    TTree* pt = OpenCut("cuts/cut_ParentTracker.root", "ParticleInfo"); // first tracker protons of the CE children
    if (!pt){Error("SecondaryCE", "no cuts/cut_ParentTracker.root (run CutPlots.cpp (events))"); return;}
    gROOT->cd();
    PlotFirstTrackerX(pages, pt, ces, evKE, cutKE);
    PlotCePerEvent(pages, ces, evKE, cutKE);
    printf("%s\n", pLine.c_str());
    printf("SecondaryCE: %lld beam neutron CE, %lld secondary CE (%.1f%%)\n", nPrim, nSec, fracSec);
}
