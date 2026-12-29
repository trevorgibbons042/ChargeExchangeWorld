#include <TCanvas.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TLegend.h>
#include <TPaveText.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TMath.h>
#include <TTree.h>
#include <cmath>
#include <memory>
#include <set>
#include <string>
#include "BlockSquares.h"
#include "DrawPlan.h"
#include "FitCore.h"
#include "CutFiles.h"
#include <TKey.h>
#include <TGraphErrors.h>
#include <TString.h>
#include <TList.h>
#include <algorithm>
#include <vector>
#include <TROOT.h>
#include "TreeColumns.h"
#include <TH1D.h>

// sorted fEvent vectors, not std::set (slow and large here)
struct KeySet {
    std::vector<uint32_t> k;
    void Finish(){std::sort(k.begin(), k.end()); k.erase(std::unique(k.begin(), k.end()), k.end());}
    size_t count(long long ev) const {return std::binary_search(k.begin(), k.end(), uint32_t(ev));}
    size_t size() const {return k.size();}
};

// the rows of a column set whose fEvent is in a key set, found on all threads
static std::vector<Long64_t> MatchingRows(const DrawPlan::Cols& c, const KeySet& set){
    const auto parts = MapRows(c.N(), [&](Long64_t lo, Long64_t hi){
        std::vector<Long64_t> rows;
        for (Long64_t i = lo; i < hi; i++) if (set.count(llround(c.V(0)[i]))) rows.push_back(i);
        return rows;
    });
    std::vector<Long64_t> rows;
    for (const auto& p : parts) rows.insert(rows.end(), p.begin(), p.end());
    return rows;
}

// non-CE events use RECONPHIBL_ESTNEU - recon tracker phi (wrapped), as CalcAPandT.cpp
static void WindowKeys(const std::vector<const double*>& angCols, Long64_t nAng, const KeySet& keys, double absLo, double absHi, KeySet& reconKeys, KeySet& ceWinKeys){
    struct AngKeys {std::vector<uint32_t> ce, recon;};
    const auto angParts = MapRows(nAng, [&](Long64_t lo, Long64_t hi){ // row ranges on all threads (MapRows, FitCore.h), each collects its own keys
        AngKeys part;
        for (Long64_t i = lo; i < hi; i++){
            if (angCols[2][i] > 0.5){
                if (keys.count(llround(angCols[0][i]))) part.ce.push_back(uint32_t(llround(angCols[0][i])));
                continue;
            }
            const double dPhi = std::remainder((angCols[5][i] - angCols[4][i]) * 180 / TMath::Pi(), 360.0);
            if (fabs(dPhi) >= absLo && fabs(dPhi) <= absHi) part.recon.push_back(uint32_t(llround(angCols[0][i])));
        }
        return part;
    });
    for (const auto& part : angParts){
        ceWinKeys.k.insert(ceWinKeys.k.end(), part.ce.begin(), part.ce.end());
        reconKeys.k.insert(reconKeys.k.end(), part.recon.begin(), part.recon.end());
    }
    ceWinKeys.Finish(); reconKeys.Finish();
}

// log y: all recon events (green) and CE in the phi diff window (red)
struct DiffPhiOverlays {
    TCanvas* canvas;
    std::string folder;
    std::set<std::string>& numbersStarted;
    std::vector<unsigned char> rowFlag; // per row, once for all the overlays: 1 = a CE event in the window
    Long64_t nAng;

    void draw(TH1D& hRecon, TH1D& hCE, const std::string& label, const std::string& what, const std::string& file,
              const std::vector<std::string>& eqLines){
        hRecon.SetLineColor(CbAll()); hCE.SetLineColor(CbCE());
        for (TH1D* h : {&hRecon, &hCE}) h->SetLineWidth(2);
        hRecon.SetStats(0);
        hRecon.SetMinimum(0.5); // log y: the recon events outnumber the CE ones by far
        hRecon.SetMaximum(2.0 * std::max({hRecon.GetMaximum(), hCE.GetMaximum()}));
        hRecon.SetTitle(PlotTitle(file, label + ", " + what + ";" + label + ";Count").c_str());
        canvas->Clear();
        canvas->SetLogy(1);
        hRecon.Draw(); hCE.Draw("same");
        TLegend leg(0.745, 0.72, 0.99, 0.88); leg.SetTextSize(0.014);
        leg.AddEntry(&hRecon, Form("all recon events, no cuts (%.0f)", hRecon.GetEntries()), "l");
        leg.AddEntry(&hCE, Form("CE recon events in window (%.0f, %.2f%%)", hCE.GetEntries(), hRecon.GetEntries() > 0 ? 100.0 * hCE.GetEntries() / hRecon.GetEntries() : 0.0), "l");
        leg.Draw();
        TPaveText eq(0.745, 0.70 - 0.05 * (eqLines.size() + 1), 0.99, 0.70, "NDC");
        eq.SetBorderSize(1); eq.SetFillColor(0); eq.SetTextAlign(12); eq.SetTextSize(0.016);
        for (const auto& l : eqLines) eq.AddText(l.c_str());
        if (!eqLines.empty()) eq.Draw();
        WritePlotNumbers(&hRecon, folder + file, numbersStarted);
        canvas->Update();
        canvas->SaveAs((folder + file).c_str());
        canvas->SetLogy(0);
    }
    // per range histograms merged in order; bin contents exact, mean/RMS may differ in last digits
    void fill(const double* x, TH1D& hRecon, TH1D& hCE) const {
        struct Hist2 {std::shared_ptr<TH1D> recon, ce;};
        const bool addDir = TH1::AddDirectoryStatus(); TH1::AddDirectory(false); // the copies of the ranges are not registered in the current directory
        const auto parts = MapRows(nAng, [&](Long64_t lo, Long64_t hi){
            Hist2 p{std::make_shared<TH1D>(), std::make_shared<TH1D>()};
            hRecon.Copy(*p.recon); hCE.Copy(*p.ce); // same binning, still empty
            for (Long64_t i = lo; i < hi; i++){
                if (!std::isfinite(x[i])) continue;
                p.recon->Fill(x[i]);
                if (rowFlag[i]) p.ce->Fill(x[i]);
            }
            return p;
        });
        TH1::AddDirectory(addDir);
        for (const Hist2& p : parts){hRecon.Add(p.recon.get()); hCE.Add(p.ce.get());}
    }
};

// one overlay: column, binning, equation lines (right margin)
struct OverlayVar {std::string label, file; double lo, hi; int nBins; std::vector<std::string> eq;};

// PlotDiffPhiCuts: events with |RECONPHIBL_ESTNEU - CEPHI_NEUFRAME| in [absLo, absHi] deg
// no other cuts; xy is the last tracker hit (lastXD, lastYD), matched on fEvent
void PlotDiffPhiCuts(double absLo = 50, double absHi = 180, std::string energy = "fDEnergy"){
    FastJit();
    const std::string suffix = (energy == "fDEnergy") ? "_DE" : "";
    const std::string folder = "plots/4_CEblock/3_diffphiBlock/";
    gSystem->mkdir(folder.c_str(), true);
    gStyle->SetStatX(0.99); gStyle->SetStatW(0.19); gStyle->SetPalette(kViridis); gStyle->SetNumberContours(255); gStyle->SetNdivisions(505, "X");

    TFile* fAP = TFile::Open("cuts/cut_APandT.root", "READ");
    TTree* diff = (TTree*)fAP->Get(("CalcValsReDDIFF" + suffix).c_str());
    if (!diff){Error("PlotDiffPhiCuts", "missing tree in cut_APandT.root"); return;}

    // columns are booked here, read in one MT pass per tree (DrawPlan.h), in entry order
    ROOT::EnableImplicitMT(NThreads());
    DrawPlan plan;
    plan.unordered = true; // nothing below depends on the row order, so AnglesRaw (many clusters) is read on all threads
    // CE events in the phi diff window, either sign: the only cut
    auto cDiff = plan.C(diff, {"fEvent"}, Form("fabs(phiReD) >= %g && fabs(phiReD) <= %g", absLo, absHi));
    // every recon event (AnglesRaw of cut_angles_all.root)
    TTree* ang = OpenCut("cuts/cut_angles_all.root", kAngleTree); // zdcKEAll, zdcKEAllD, inCE, nChargedParticle are columns of its rows
    if (!ang){Error("PlotDiffPhiCuts", "no AnglesRaw in cuts/cut_angles_all.root (rerun ReconAngleAll.cpp)"); return;}
    const std::string angSel = AngleSelection("Angles"); // the same rows for both column sets, so they line up
    auto cAng = plan.C(ang, {"fEvent", KeVar(suffix), "isFromCE", "resDRms", "phiRelN", "phiRelND"}, angSel);
    auto cEx = plan.C(ang, {"resRms", "nChargedParticle", "resHalfRatioD", "thetaRelN*180/TMath::Pi()", "thetaRelND*180/TMath::Pi()", "nHits"}, angSel);
    // last tracker hit position (lastXD, lastYD) of every recon event
    auto cPos = plan.C(ang, {"fEvent", "lastXD", "lastYD"}, angSel);
    plan.Run();
    gROOT->cd();
    const Long64_t nSel = cDiff.N();
    const time_t tKeys = time(nullptr);
    KeySet keys;
    for (Long64_t i = 0; i < nSel; i++){
        keys.k.push_back(uint32_t(llround(cDiff.V(0)[i])));
    }
    keys.Finish();

    const Long64_t nAng = cAng.N();
    std::vector<const double*> angCols(6); // views of the DrawPlan columns, no copy
    for (int c = 0; c < 6; c++) angCols[c] = cAng.V(c);
    KeySet reconKeys, ceWinKeys;
    WindowKeys(angCols, nAng, keys, absLo, absHi, reconKeys, ceWinKeys);

    // block maps: one square per tracker cell, nCols_blocks x nRows_blocks over 400 mm
    const int nColsD = (int)ReadSettings().at("nCols_blocks"), nRowsD = (int)ReadSettings().at("nRows_blocks");
    TH2D hBlock("hBlock", "", nColsD, -200, 200, nRowsD, -200, 200);
    TH2D hBlockAll("hBlockAll", "", nColsD, -200, 200, nRowsD, -200, 200);
    // rows with fEvent in the key set; filled serially so stats sums match a serial fill
    for (Long64_t i : MatchingRows(cPos, keys)){
        hBlock.Fill(cPos.V(1)[i], cPos.V(2)[i]);
    }
    for (Long64_t i : MatchingRows(cPos, reconKeys)){
        hBlockAll.Fill(cPos.V(1)[i], cPos.V(2)[i]);
    }
    printf(">>> PlotDiffPhiCuts key sets and position fills took %.0f s\n", difftime(time(nullptr), tKeys)); fflush(stdout);
    hBlockAll.Add(&hBlock);

    TCanvas* canvas = new TCanvas("canvas", "Plots", 1500, 1200);
    gPad->SetRightMargin(0.30);
    gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13);

    const std::string cutLabel = Form("CE recon events, RECONPHIBL_ESTNEU - CEPHI_NEUFRAME -%g to -%g and %g to %g deg, no other cut, N = %lld", absHi, absLo, absLo, absHi, nSel);
    const std::string overlayWhat = Form("all recon events and CE recon events, RECONPHIBL_ESTNEU - CEPHI_NEUFRAME -%g to -%g and %g to %g deg", absHi, absLo, absLo, absHi); // the title of the log y overlays
    std::set<std::string> numbersStarted;
    auto save = [&](TH1* h, const std::string& title, const std::string& file, const char* opt, bool squares = false){
        h->SetTitle(PlotTitle(file, title).c_str());
        canvas->Clear();
        h->Draw(opt);
        if (squares) DrawBlockSquares(h, 0, false);
        WritePlotNumbers(h, folder + file, numbersStarted);
        canvas->Update();
        canvas->SaveAs((folder + file).c_str());
    };
    const std::string xy = ";X Position (mm);Y Position (mm)";
    save(&hBlock, "Position at last tracker BLOCK, " + cutLabel + ", 1 square per tracker cell" + xy, "1_xy_block.pdf", "colz", true);
    const std::string reconLabel = Form("all recon events, RECONPHIBL_ESTNEU - CEPHI_NEUFRAME -%g to -%g and %g to %g deg (CE: RECONPHIBL_ESTNEU - CEPHI_NEUFRAME, non-CE: RECONPHIBL_ESTNEU - RECONPHI_ESTNEU), no other cut, N = %lld", absHi, absLo, absLo, absHi,
                                            nSel + (Long64_t)reconKeys.size());
    save(&hBlockAll, "Position at last tracker BLOCK, " + reconLabel + ", 1 square per tracker cell" + xy, "2_xy_block_recon.pdf", "colz", true);


    DiffPhiOverlays overlays{canvas, folder, numbersStarted, std::vector<unsigned char>(nAng), nAng};
    MapRows(nAng, [&](Long64_t lo, Long64_t hi){ // row ranges on all threads, each writes its own part
        for (Long64_t i = lo; i < hi; i++)
            overlays.rowFlag[i] = ceWinKeys.count(llround(angCols[0][i])) ? 1 : 0;
        return 0;
    });
    const auto overlay = [&](const double* x, const std::string& hist, const OverlayVar& v){
        TH1D hRecon(("hRecon" + hist).c_str(), "", v.nBins, v.lo, v.hi), hCE(("hCE" + hist).c_str(), "", v.nBins, v.lo, v.hi);
        overlays.fill(x, hRecon, hCE);
        overlays.draw(hRecon, hCE, v.label, overlayWhat, v.file, v.eq);
    };

    // KE from zdcKEAll; events with no ZDC hit are not filled
    overlay(angCols[1], "KE", {"Kinetic Energy at ZDC (MeV)", "5_ke.pdf", 0, KeAxisMax(), 100, {}}); // 30000 MeV at 25 GeV/c, FitCore.h

    // block line fit residual, all and window CE: 6_resDRms.pdf
    const std::string line = "fit to block hits: #hat{x} = x_{0} + b_{x}z, #hat{y} = y_{0} + b_{y}z";
    const std::string ssRes = "SS_{res} = #Sigma_{i} (x_{i} - #hat{x}_{i})^{2} + (y_{i} - #hat{y}_{i})^{2}";
    overlay(angCols[3], "ResD", {"block residual (mm)", "6_resDRms.pdf", 0, 5, 100, {line, "residual = #sqrt{SS_{res} / n}", ssRes}});

    // cut candidates, shown only, never cut on: 9_ to 17_
    const Long64_t nEx = cEx.N();
    if (nEx != nAng){Error("PlotDiffPhiCuts", "extra columns have %lld rows, not %lld", nEx, nAng); return;}
    const std::string lineT = "fit to hits: #hat{x} = x_{0} + b_{x}z, #hat{y} = y_{0} + b_{y}z";
    const std::vector<OverlayVar> exVars = {
        {"residual, true position (mm)", "9_resRms.pdf", 0, 5, 100, {lineT, "residual = #sqrt{SS_{res} / n}"}},
        {"tracks of the event with a tracker hit", "12_nParticles.pdf", -0.5, 19.5, 20, {}},
        {"block residual, hits after first 2 / first 2 hits (>2 hits)", "14_resHalf.pdf", 0, 10, 100, {}},
        {"RECONTHETA_ESTNEU (degrees)", "15_theta.pdf", 0, ThetaAxisMax(), 100, {}}, // 2.3 deg at 25 GeV/c, scaled with 1 / p (FitCore.h)
        {"RECONTHETABL_ESTNEU (degrees)", "16_thetaBlock.pdf", 0, ThetaAxisMax(), 100, {}},
        {"tracker hits", "17_nHits.pdf", -0.5, MaxTrackerHits() + 2.5, MaxTrackerHits() + 3, {}}}; // one bin per count from 0 to 2 * nBlocks + 2
    for (size_t v = 0; v < exVars.size(); v++) overlay(cEx.V(v), "Ex" + std::to_string(v), exVars[v]);
    BoxAndCropPlots();
}

// all branches used below, read once per block tree (TreeColumns.h)
static std::vector<std::string> BlockColNames(){
    return {"fZ", "fX", "fY", "trackerX", "trackerY", "detectorX", "detectorY", "trackerDX", "trackerDY", "detectorDX", "detectorDY", "reachedDetector", "reachedNextTracker", "fEvent"};
}
enum BlockCol {kZ, kX, kY, kTrackerX, kTrackerY, kDetectorX, kDetectorY, kTrackerDX, kTrackerDY, kDetectorDX, kDetectorDY, kReachedDet, kReachedTrk, kEvent, kNoCol = -1};

struct BlockData {
    TTree* tree = nullptr;
    std::vector<std::vector<double>> cols; // [column][row], kept for the recon grids
    double zLo = 0, zHi = 0;
    double ZPad() const {return 0.05 * (zHi - zLo) + 1.0;}
};

struct BlockPages {
    std::vector<BlockData> blocks;
    TString outDir;
    TString ceLabel;
    int nCols = 0, nRows = 0, gridW = 0, gridH = 0; // the grid of pads, one pad per block
    TCanvas* canvas = nullptr;
    std::set<std::string> numberFiles; // stats csv files already truncated in this run
    std::set<std::string> gridStats; // one row per block: the CE count in each panel's title
    std::set<int> reconKeys; // the recon events (fEvent) with a carbon CE
};

static double RadiusMax(const std::vector<double>& rs){return rs.empty() ? 1.0 : 1.05 * *std::max_element(rs.begin(), rs.end()) + 1e-6;}

// match TTree::Draw line and fill style (black line)
static void CopyTreeStyle(TH1* h, TTree* t){
    h->SetLineColor(t->GetLineColor()); h->SetLineStyle(t->GetLineStyle()); h->SetLineWidth(t->GetLineWidth());
    h->SetFillColor(t->GetFillColor()); h->SetFillStyle(t->GetFillStyle());
    h->SetMarkerColor(t->GetMarkerColor()); h->SetMarkerStyle(t->GetMarkerStyle()); h->SetMarkerSize(t->GetMarkerSize());
}

static void PlotBlockZ(BlockPages& pages, size_t b, const TString& dir){
    const BlockData& block = pages.blocks[b];
    const int nBins = 100;
    const TString name = block.tree->GetName();
    const Long64_t nCE = block.cols[kZ].size();
    const double zLo = block.zLo, zHi = block.zHi, pad = block.ZPad();
    pages.canvas->cd();
    pages.canvas->Clear();
    TH1* hz = MakeHist(SplitDraw(Form("fZ>>h(%d,%f,%f)", nBins, zLo - pad, zHi + pad)).target); // no cut: every row fills
    CopyTreeStyle(hz, block.tree);
    hz->SetLineColor(CbProton()); // blue, the colorblind-safe blue of CbProton()
    for (double z : block.cols[kZ]) hz->Fill(z);
    hz->Draw("");
    TString zTitle = Form("Z Position of Charge Exchange, %s, %s: %lld", pages.ceLabel.Data(), name.Data(), nCE);
    hz->SetTitle(PlotTitle("1_CE_z", (zTitle + ";Z Position (mm);Counts").Data()).c_str());
    pages.canvas->Update();
    WritePlotNumbers(hz, Form("%s/1_CE_z.pdf", dir.Data()), pages.numberFiles);
    pages.canvas->SaveAs(Form("%s/1_CE_z.pdf", dir.Data()));
}

struct XYPlot {const char* file; TString expr; BlockCol x, y, mask; const char* label;}; // mask: the rows with mask == 1, kNoCol: every row

// xy map of one block and the radius r from the beam axis
static void PlotBlockXY(BlockPages& pages, size_t b, const TString& dir, const XYPlot& p, const TString& rate, const TString& trackerRate){
    const BlockData& block = pages.blocks[b];
    const int nBins = 100;
    const TString name = block.tree->GetName();
    const TString ceBase = "all CE protons (sim, reconstructed or not)";
    pages.canvas->cd();
    pages.canvas->Clear();
    TH1* hxy = MakeHist(SplitDraw(p.expr.Data()).target);
    CopyTreeStyle(hxy, block.tree);
    const std::vector<double>& xs = block.cols[p.x]; const std::vector<double>& ys = block.cols[p.y];
    const auto keep = [&](size_t k){return p.mask == kNoCol || block.cols[p.mask][k] == 1;};
    for (size_t k = 0; k < xs.size(); k++) if (keep(k)) ((TH2*)hxy)->Fill(xs[k], ys[k]);
    hxy->Draw("colz");
    const bool squares = TString(p.file).EndsWith("_detector"); // block positions: one square per cell
    if (squares) DrawBlockSquares(hxy, 0, false);
    const bool atTracker = p.mask == kReachedTrk, atZdc = p.mask == kReachedDet;
    const TString xyCuts = atTracker ? ceBase + ", no cuts besides reaching the tracker" : atZdc ? ceBase + ", no cuts besides reaching the ZDC" : pages.ceLabel;
    TString xyTitle = Form("%s, %s, %s", p.label, xyCuts.Data(), name.Data());
    if (atZdc) xyTitle += ", " + rate;
    if (atTracker) xyTitle += ", " + trackerRate;
    if (squares) xyTitle += ", 1 square per cell";
    hxy->SetTitle(PlotTitle(p.file, (xyTitle + ";X Position (mm);Y Position (mm)").Data()).c_str());
    pages.canvas->Update();
    WritePlotNumbers(hxy, Form("%s/%s.pdf", dir.Data(), p.file), pages.numberFiles);
    pages.canvas->SaveAs(Form("%s/%s.pdf", dir.Data(), p.file));

    std::string rFile = p.file; rFile.replace(rFile.find("_xy"), 3, "_r");
    std::vector<double> rs;
    for (size_t k = 0; k < xs.size(); k++) if (keep(k)) rs.push_back(std::hypot(xs[k], ys[k]));
    pages.canvas->Clear();
    TH1D* hr = new TH1D(Form("hR_%s_%zu", rFile.c_str(), b), "", nBins, 0, RadiusMax(rs));
    CopyTreeStyle(hr, block.tree);
    for (double r : rs) hr->Fill(r);
    hr->Draw("");
    hr->SetTitle(PlotTitle(rFile, (std::string(p.label) + ", radius, " + std::string(xyCuts.Data()) + ", " + name.Data() + ";r = #sqrt{X^{2} + Y^{2}} (mm);Counts").c_str()).c_str());
    pages.canvas->Update();
    WritePlotNumbers(hr, Form("%s/%s.pdf", dir.Data(), rFile.c_str()), pages.numberFiles);
    pages.canvas->SaveAs(Form("%s/%s.pdf", dir.Data(), rFile.c_str()));
}

// one block: its folder of z, xy and r plots, and its z plot into the grid
static void PlotBlock(BlockPages& pages, size_t b, TCanvas* gridCanvas){
    BlockData& block = pages.blocks[b];
    const int nBins = 100;
    TTree *t = block.tree;
    TString name = t->GetName();
    TString dir = Form("%s/%s", pages.outDir.Data(), name.Data());
    gSystem->mkdir(dir, true);

    block.cols = Columns(t, BlockColNames());
    const std::vector<std::vector<double>>& cols = block.cols;
    if (!cols[kZ].empty()){block.zLo = *std::min_element(cols[kZ].begin(), cols[kZ].end()); block.zHi = *std::max_element(cols[kZ].begin(), cols[kZ].end());}
    const double zLo = block.zLo, zHi = block.zHi, pad = block.ZPad();
    Long64_t nCE = cols[kZ].size();
    Long64_t nZDC = std::count(cols[kReachedDet].begin(), cols[kReachedDet].end(), 1.0);
    TString rate = Form("ZDC/CE = %lld/%lld = %.4f", nZDC, nCE, nCE ? (double)nZDC / nCE : 0.0);
    Long64_t nTracker = std::count(cols[kReachedTrk].begin(), cols[kReachedTrk].end(), 1.0);
    TString trackerRate = Form("Tracker/CE = %lld/%lld = %.4f", nTracker, nCE, nCE ? (double)nTracker / nCE : 0.0);

    PlotBlockZ(pages, b, dir);

    // same CE z plot into the grid
    gridCanvas->cd(b + 1);
    gPad->SetRightMargin(0.05);
    TH1* hGrid = MakeHist(Form("hGrid%zu(%d,%f,%f)", b + 1, nBins, zLo - pad, zHi + pad));
    CopyTreeStyle(hGrid, t);
    for (double z : cols[kZ]) hGrid->Fill(z);
    hGrid->Draw("");
    hGrid->SetTitle(Form("Z Position of Charge Exchange, %s, %s: %lld;Z Position (mm);Counts", pages.ceLabel.Data(), name.Data(), nCE));
    hGrid->SetStats(0); // small grid pads have no margin for a stats box, it would sit on the graph

    const double pitchT = 400.0 / ReadSettings().at("nCols_blocks"), pitchD = 400.0 / ReadSettings().at("nCols_detector"); // cell pitch, mm
    const std::vector<XYPlot> xyPlots = {
        {"2_CE_xy",       "fY:fX>>h2(100,-50,50,100,-50,50)",                 kX, kY, kNoCol, "Position of Charge Exchange"},
        {"3_Tracker_xy",  "trackerY:trackerX>>h2(100,-50,50,100,-50,50)",    kTrackerX, kTrackerY, kReachedTrk, "Position at Next Tracker"},
        {"4_ZDC_xy", "detectorY:detectorX>>h2(100,-50,50,100,-50,50)",   kDetectorX, kDetectorY, kReachedDet, "Position at ZDC"},
        // 25x25 block cells centered on the beam axis (BlockSquares.h)
        {"5_Tracker_xy_detector", Form("trackerDY:trackerDX>>h2(25,%g,%g,25,%g,%g)", -12.5 * pitchT, 12.5 * pitchT, -12.5 * pitchT, 12.5 * pitchT), kTrackerDX, kTrackerDY, kReachedTrk, "Position at Next Tracker, detector block position"},
        {"6_ZDC_xy_detector", Form("detectorDY:detectorDX>>h2(25,%g,%g,25,%g,%g)", -12.5 * pitchD, 12.5 * pitchD, -12.5 * pitchD, 12.5 * pitchD), kDetectorDX, kDetectorDY, kReachedDet, "Position at ZDC, detector block position"},
    };
    for (const XYPlot& p : xyPlots) PlotBlockXY(pages, b, dir, p, rate, trackerRate);
    for (int k = 0; k < (int)block.cols.size(); k++) // the recon grids need only these columns
        if (k != kX && k != kY && k != kZ && k != kReachedDet && k != kEvent) std::vector<double>().swap(block.cols[k]);
}

// CE tracks of events with a recon fit (AnglesCE, no cuts)
static bool ReadReconKeys(std::set<int>& reconKeys){
        TTree *a = OpenCut("cuts/cut_angles_all.root", kAngleTree);
        if (!a || !a->GetBranch("inCE") || !EventsTree() || !EventsTree()->GetBranch("inCE")){Error("GraphBlocks", "AnglesRaw or the Events tree with inCE missing in cuts/ (rerun ReconAngleAll.cpp)"); return false;}
        // AnglesCE view = events with inCE and nRecoEv > 0, one row per event
        const auto keys = ColumnsUnordered(EventsTree(), {"fEvent"}, "inCE != 0 && nRecoEv > 0"); // multithreaded read in any order (TreeColumns.h), the keys go into a set
        for (size_t i = 0; i < keys[0].size(); i++) reconKeys.insert((int)keys[0][i]);
    return true;
}

// same z grid: reconstructed CE, then those also reaching the ZDC
static void PlotReconZGrids(BlockPages& pages){
    const int nBins = 100;
    struct ReconGrid {const char *file, *label; bool zdcOnly;};
    for (const ReconGrid &g : {ReconGrid{"CE_per_block_recon.pdf", "reconstructed CE (inCE, no other cuts)", false}, ReconGrid{"CE_per_block_recon_zdc.pdf", "reconstructed CE (inCE) that hit ZDC, no other cuts", true}}){
        TCanvas* reconCanvas = new TCanvas(Form("canvas_%s", g.file), g.label, pages.gridW, pages.gridH);
        reconCanvas->Divide(pages.nCols, pages.nRows);
        const TString path = Form("%s/%s", pages.outDir.Data(), g.file);
        for (size_t b = 0; b < pages.blocks.size(); b++){
            const BlockData& block = pages.blocks[b];
            TTree *t = block.tree;
            const std::vector<std::vector<double>>& cols = block.cols;
            std::vector<double> zs; // the z of the CE tracks of the events with a recon fit (and, zdcOnly, that reached the ZDC)
            for (size_t i = 0; i < cols[kZ].size(); i++)
                if (pages.reconKeys.count((int)cols[kEvent][i]) && (!g.zdcOnly || cols[kReachedDet][i] == 1)) zs.push_back(cols[kZ][i]);

            const double zLo = block.zLo, zHi = block.zHi, pad = block.ZPad();
            reconCanvas->cd(b + 1);
            gPad->SetRightMargin(0.05);
            TH1* hRecon = MakeHist(Form("hRecon%d_%zu(%d,%f,%f)", (int)g.zdcOnly, b + 1, nBins, zLo - pad, zHi + pad));
            CopyTreeStyle(hRecon, t);
            for (double z : zs) hRecon->Fill(z);
            hRecon->Draw("");
            hRecon->SetTitle(Form("Z Position of Charge Exchange, %s, %s: %zu;Z Position (mm);Counts", g.label, t->GetName(), zs.size()));
            hRecon->SetStats(0);
            WriteStatsRow(path.Data(), "plot,block,ce_events", Form("%s,%s,%zu", g.file, t->GetName(), zs.size()), pages.gridStats);
        }
        reconCanvas->Update();
        reconCanvas->SaveAs(path);
    }
}

// 2D: CE z vs radius r from the beam axis, one pad per block
static void PlotZRGrids(BlockPages& pages){
    const int nBins = 100;
    struct ZRGrid {const char *file, *label; int mode;}; // 0: every CE, 1: with recon proton (inCE), 2: also reached ZDC
    for (const ZRGrid &g : {ZRGrid{"CE_per_block_zr.pdf", pages.ceLabel.Data(), 0}, ZRGrid{"CE_per_block_recon_zr.pdf", "reconstructed CE (inCE, no other cuts)", 1}, ZRGrid{"CE_per_block_recon_zdc_zr.pdf", "reconstructed CE (inCE) that hit ZDC, no other cuts", 2}}){
        TCanvas* zrCanvas = new TCanvas(Form("canvas_%s", g.file), g.label, pages.gridW, pages.gridH);
        zrCanvas->Divide(pages.nCols, pages.nRows);
        const TString path = Form("%s/%s", pages.outDir.Data(), g.file);
        for (size_t b = 0; b < pages.blocks.size(); b++){
            const BlockData& block = pages.blocks[b];
            const std::vector<std::vector<double>>& cols = block.cols;
            std::vector<double> zs, rs; // the kept rows
            for (size_t i = 0; i < cols[kZ].size(); i++){
                if (g.mode >= 1 && !pages.reconKeys.count((int)cols[kEvent][i])) continue;
                if (g.mode == 2 && cols[kReachedDet][i] != 1) continue;
                zs.push_back(cols[kZ][i]); rs.push_back(std::hypot(cols[kX][i], cols[kY][i]));
            }
            const double zLo = block.zLo, zHi = block.zHi, pad = block.ZPad();
            zrCanvas->cd(b + 1);
            gPad->SetRightMargin(0.15);
            TH2D* hZR = new TH2D(Form("hZR%d_%zu", g.mode, b + 1), "", nBins, zLo - pad, zHi + pad, 50, 0, RadiusMax(rs));
            for (size_t i = 0; i < zs.size(); i++) hZR->Fill(zs[i], rs[i]);
            hZR->SetStats(0);
            hZR->SetTitle(Form("Z and radius of Charge Exchange, %s, %s: %zu;Z Position (mm);r = #sqrt{X^{2} + Y^{2}} (mm)", g.label, block.tree->GetName(), zs.size()));
            hZR->Draw("colz");
            WriteStatsRow(path.Data(), "plot,block,ce_events", Form("%s,%s,%zu", g.file, block.tree->GetName(), zs.size()), pages.gridStats);
        }
        zrCanvas->Update();
        zrCanvas->SaveAs(path);
    }
}

// ratio point n / neutrons, binomial error; returns top of error bar
static double SetRatioPoint(TGraphErrors& gr, int i, double x, double n, double nNeutrons){
    const double p = n / nNeutrons, e = std::sqrt(std::max(0.0, p * (1 - p) / nNeutrons));
    gr.SetPoint(i, x, p); gr.SetPointError(i, 0, e);
    return p + e;
}

// one labelled bin per block, then the total of all of them at the far right
static void SetupRatioFrame(TH1D& frame, const std::vector<BlockData>& blocks, double ymax){
    const int nb = (int)blocks.size();
    for (int b = 0; b < nb; b++) frame.GetXaxis()->SetBinLabel(b + 1, blocks[b].tree->GetName());
    frame.GetXaxis()->SetBinLabel(nb + 1, "Total");
    frame.SetStats(0); frame.SetMinimum(0); frame.SetMaximum(1.2 * ymax);
}

// CE per block over TotalNeutrons: all, and with recon proton (inCE)
static void PlotRatioPages(BlockPages& pages){
    const std::vector<BlockData>& blocks = pages.blocks;
    const int nb = (int)blocks.size();
    const double nNeutrons = ReadSettings().at("TotalNeutrons");
    std::vector<double> nCEb(nb, 0.0), nReconB(nb, 0.0);
    for (int b = 0; b < nb; b++){
        nCEb[b] = (double)blocks[b].tree->GetEntries();
        for (double ev : blocks[b].cols[kEvent]) if (pages.reconKeys.count((int)ev)) nReconB[b] += 1;
    }
    struct RatioPage {const char *file, *label; const std::vector<double>* n;};
    for (const RatioPage& g : {RatioPage{"CE_total_over_neutrons.pdf", "N_{CE,total}", &nCEb}, RatioPage{"CE_recon_over_neutrons.pdf", "N_{CE,recon}", &nReconB}}){
        TCanvas c("cRatio", "Plots", 1500, 1200);
        c.SetRightMargin(0.05); c.SetLeftMargin(0.14); c.SetBottomMargin(0.13);
        TGraphErrors gr(nb + 1); // the blocks, then the total of all of them at the far right
        double ymax = 0, sumN = 0;
        for (int b = 0; b < nb; b++){
            ymax = std::max(ymax, SetRatioPoint(gr, b, b + 1, (*g.n)[b], nNeutrons)); sumN += (*g.n)[b];
        }
        ymax = std::max(ymax, SetRatioPoint(gr, nb, nb + 1, sumN, nNeutrons));
        TH1D frame("hRatioFrame", "", nb + 1, 0.5, nb + 1.5);
        SetupRatioFrame(frame, blocks, ymax);
        const std::string path = std::string(pages.outDir.Data()) + "/" + g.file;
        frame.SetTitle(PlotTitle(g.file, Form("%s / N_{neutrons} per block, N_{neutrons} = %.0f (TotalNeutrons)%s;Block;%s / N_{neutrons}", g.label, nNeutrons, g.n == &nReconB ? ", reconstructed CE (inCE, no other cuts)" : ", every CE of the block", g.label)).c_str());
        frame.Draw();
        gr.SetMarkerStyle(20); gr.SetMarkerSize(1.5); gr.SetMarkerColor(CbCE()); gr.SetLineColor(CbCE());
        gr.Draw("P same");
        c.SaveAs(path.c_str());
        for (int b = 0; b < nb; b++) WriteStatsRow(path, "plot,block,count,over_neutrons", Form("%s,%s,%.0f,%.6g", g.file, blocks[b].tree->GetName(), (*g.n)[b], (*g.n)[b] / nNeutrons), pages.gridStats);
        WriteStatsRow(path, "plot,block,count,over_neutrons", Form("%s,Total,%.0f,%.6g", g.file, sumN, sumN / nNeutrons), pages.gridStats);
    }
    // both on one page: all CE (blue), with recon proton (red)
    TCanvas c("cRatioOv", "Plots", 1500, 1200);
    c.SetRightMargin(0.05); c.SetLeftMargin(0.14); c.SetBottomMargin(0.13);
    TGraphErrors grAll(nb + 1), grRecon(nb + 1); // the blocks, then the total of all of them at the far right
    double ymax = 0, sumA = 0, sumR = 0;
    for (int b = 0; b <= nb; b++){
        if (b < nb){sumA += nCEb[b]; sumR += nReconB[b];}
        ymax = std::max(ymax, SetRatioPoint(grAll, b, b + 0.95, b < nb ? nCEb[b] : sumA, nNeutrons));
        SetRatioPoint(grRecon, b, b + 1.05, b < nb ? nReconB[b] : sumR, nNeutrons);
    }
    TH1D frame("hRatioOvFrame", "", nb + 1, 0.5, nb + 1.5);
    SetupRatioFrame(frame, blocks, ymax);
    const std::string path = std::string(pages.outDir.Data()) + "/CE_over_neutrons_overlay.pdf";
    frame.SetTitle(PlotTitle("CE_over_neutrons_overlay.pdf", Form("N_{CE} / N_{neutrons} per block, N_{neutrons} = %.0f (TotalNeutrons), every CE of the block and reconstructed CE (inCE, no other cuts);Block;N_{CE} / N_{neutrons}", nNeutrons)).c_str());
    frame.Draw();
    grAll.SetMarkerStyle(20); grAll.SetMarkerSize(1.5); grAll.SetMarkerColor(CbProton()); grAll.SetLineColor(CbProton()); grAll.Draw("P same");
    grRecon.SetMarkerStyle(21); grRecon.SetMarkerSize(1.5); grRecon.SetMarkerColor(CbCE()); grRecon.SetLineColor(CbCE()); grRecon.Draw("P same");
    TLegend leg(0.60, 0.78, 0.94, 0.88); leg.SetTextSize(0.025);
    leg.AddEntry(&grAll, "all CE, N_{CE,total} / N_{neutrons}", "lp"); leg.AddEntry(&grRecon, "reconstructed CE, N_{CE,recon} / N_{neutrons}", "lp"); leg.Draw();
    c.SaveAs(path.c_str());
}

// ===== GraphBlocks =====
void GraphBlocks(){
    FastJit();
    ROOT::EnableImplicitMT(NThreads()); // implicit MT for the file reads (NThreads: ANA_NTHREADS, FitCore.h)
    const TString filename = "cuts/cut_blocks.root";
    const TString outDir = "plots/4_CEblock";
    TFile *file = TFile::Open(filename, "READ");

    std::vector<TTree*> blocks;
    for (auto key : *file->GetListOfKeys()) {
        TTree *t = dynamic_cast<TTree*>(((TKey*)key)->ReadObj());
        if (t && TString(t->GetName()).BeginsWith("Block")) blocks.push_back(t);
    }
    if (blocks.empty()) return;

    gSystem->mkdir(outDir, true);
    BlockPages pages;
    for (TTree* t : blocks){pages.blocks.emplace_back(); pages.blocks.back().tree = t;}
    pages.outDir = outDir;
    pages.ceLabel = "all CE protons (sim, reconstructed or not), no cuts";
    pages.canvas = new TCanvas("canvas", "Plots", 1500, 1200);
    gPad->SetRightMargin(0.30);
    gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13); // room for the rotated Y title and bottom tick labels
    gStyle->SetStatX(0.99); gStyle->SetStatW(0.19); gStyle->SetPalette(kViridis); gStyle->SetNumberContours(255); gStyle->SetNdivisions(505, "X"); // stats/fit box to the right, fewer x labels

    // 2x2 style grid (more blocks make it grow)
    int nCols = std::ceil(std::sqrt((double)blocks.size()));
    int nRows = std::ceil(blocks.size() / (double)nCols);
    const int gridW = std::max(1500, nCols * 750), gridH = std::max(1200, nRows * 600); // 750 x 600 px per pad
    TCanvas* gridCanvas = new TCanvas("gridCanvas", "CE per block", gridW, gridH);
    gridCanvas->Divide(nCols, nRows);
    pages.nCols = nCols; pages.nRows = nRows; pages.gridW = gridW; pages.gridH = gridH;
    for (size_t b = 0; b < blocks.size(); b++) PlotBlock(pages, b, gridCanvas);

    gridCanvas->Update();
    gridCanvas->SaveAs(Form("%s/CE_per_block.pdf", outDir.Data()));
    for (TTree* t : blocks) WriteStatsRow(Form("%s/CE_per_block.pdf", outDir.Data()), "plot,block,ce_events", Form("CE_per_block.pdf,%s,%lld", t->GetName(), (Long64_t)t->GetEntries()), pages.gridStats);

    if (!ReadReconKeys(pages.reconKeys)) return;
    PlotReconZGrids(pages);
    PlotZRGrids(pages);
    PlotRatioPages(pages);
}

// z of all CE: blocks, trackers, both; also fills t (hC, hT)
static void PlotCEZ(TCanvas& c, TTree* tAll, TTree* tCarbon, TH1D& hC, TH1D& hT){
    const std::string noCarbon = "!(" + CarbonCeCut() + ")";
    DrawPlan plan; // one MT pass per tree, then filled in entry order
    // stack from StackZ (FitCore.h); older runs differ, dz is the block to tracker edge gap
    const auto st = ReadSettings();
    const StackLayout stack = StackZ(st);
    const double zFirst = std::min(stack.blockZ.front(), stack.planeZ.empty() ? 1e9 : stack.planeZ.front()), zLast = std::max(stack.blockZ.back(), stack.planeZ.empty() ? -1e9 : stack.planeZ.back());
    // range covers every CE row so none overflows
    ROOT::RDataFrame dfZ(*tAll); // one MT pass; GetMinimum/GetMaximum are single-threaded
    auto zMin = dfZ.Min<double>("fZ"), zMax = dfZ.Max<double>("fZ");
    const double z0 = std::min(zFirst - 200, *zMin - 50), z1 = std::max(zLast + 200, *zMax + 50); const int nz = 100;
    TH1D hAll("hZAll", "", nz, z0, z1), hZC("hZCarbon", "", nz, z0, z1), hZT("hZTracker", "", nz, z0, z1);
    plan.H(tAll, "fZ>>hZAll", "", &hAll); plan.H(tCarbon, "fZ>>hZCarbon", "", &hZC); plan.H(tAll, "fZ>>hZTracker", noCarbon, &hZT);
    plan.H(tCarbon, "LastT>>hTCarbon", "", &hC); plan.H(tAll, "LastT>>hTTracker", noCarbon, &hT);
    plan.Run();
    const long long nC = tCarbon->GetEntries(), nT = (long long)hZT.GetEntries(), nA = tAll->GetEntries();
    hAll.SetLineColor(kGray + 1); hZC.SetLineColor(CbCE()); hZT.SetLineColor(kBlack); // carbon CE red, tracker CE black, total gray
    for (TH1D* h : {&hAll, &hZC, &hZT}) h->SetLineWidth(2);
    hAll.SetTitle("Z position where Charge Exchange happens, all CE protons (sim);Z Position (mm);Count");
    hAll.SetMaximum(1.15 * hAll.GetMaximum());
    hAll.Draw("hist"); hZC.Draw("hist same"); hZT.Draw("hist same");
    TLegend lz(0.62, 0.74, 0.95, 0.90); lz.SetTextSize(0.024);
    lz.AddEntry(&hAll, Form("all CE, %lld", nA), "l");
    lz.AddEntry(&hZC, Form("CE in carbon blocks, %lld", nC), "l");
    lz.AddEntry(&hZT, Form("CE in silicon trackers, %lld", nT), "l");
    lz.Draw();
    c.SaveAs("plots/4_CEblock/1_CarbonVsSi/z_CE_blocks_vs_trackers.pdf");
}

// CETCompare: t (LastT) of CE in carbon blocks vs silicon trackers, also normalized
// output in plots/4_CEblock/1_CarbonVsSi/
void CETCompare(){
    FastJit();
    // all CE and carbon CE are cut files (CutFiles.h); tracker CE = all minus carbon
    TTree *tAll = OpenCut("cuts/cut_CEall.root", "ChargeExchange_values");              // all CE
    TTree *tCarbon = OpenCut("cuts/cut_CE.root", "ChargeExchange_values");              // CE in the carbon blocks
    if (!tAll || !tCarbon){Error("CETCompare", "cut files missing (run CutPlots.cpp (events) first)"); return;}
    gROOT->cd();
    ROOT::EnableImplicitMT(NThreads());
    TH1D hC("hTCarbon", "", 100, 0, 0.05), hT("hTTracker", "", 100, 0, 0.05);
    gSystem->mkdir("plots/4_CEblock/1_CarbonVsSi", true);
    gStyle->SetOptStat(0);
    TCanvas c("cT", "", 1500, 1200); c.SetLeftMargin(0.14); c.SetBottomMargin(0.13); c.SetRightMargin(0.05);
    PlotCEZ(c, tAll, tCarbon, hC, hT);
    printf("carbon CE: N=%.0f mean t=%.5g | tracker CE: N=%.0f mean t=%.5g\n", hC.GetEntries(), hC.GetMean(), hT.GetEntries(), hT.GetMean());
    for (const bool norm : {false, true}){
        TH1D* a = (TH1D*)hC.Clone(), *b = (TH1D*)hT.Clone();
        if (norm){a->Scale(1.0 / a->Integral()); b->Scale(1.0 / b->Integral());}
        a->SetLineColor(CbCE()); b->SetLineColor(kBlack); a->SetLineWidth(2); b->SetLineWidth(2);
        a->SetTitle(Form("t of the charge exchange, all CE protons (sim), carbon blocks vs silicon trackers%s;t;%s", norm ? ", unit area" : "", norm ? "Fraction" : "Count"));
        a->SetMaximum(1.15 * std::max(a->GetMaximum(), b->GetMaximum()));
        a->Draw("hist"); b->Draw("hist same");
        TLegend leg(0.40, 0.78, 0.94, 0.90); leg.SetTextSize(0.025);
        leg.AddEntry(a, Form("CE in carbon blocks (%.0f), mean t = %.4g", hC.GetEntries(), hC.GetMean()), "l");
        leg.AddEntry(b, Form("CE in silicon trackers (%.0f), mean t = %.4g", hT.GetEntries(), hT.GetMean()), "l");
        leg.Draw();
        c.SaveAs(norm ? "plots/4_CEblock/1_CarbonVsSi/t_carbon_vs_tracker_norm.pdf" : "plots/4_CEblock/1_CarbonVsSi/t_carbon_vs_tracker.pdf");
    }
}

// the three steps of 4_CEblock; absLo, absHi, energy go to PlotDiffPhiCuts
void F4_CEBlock(double absLo = 50, double absHi = 180, std::string energy = "fDEnergy"){
    PlotDiffPhiCuts(absLo, absHi, energy);
    GraphBlocks();
    CETCompare();
}
