#include <TH1D.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TError.h>
#include <TFile.h>
#include <TLegend.h>
#include <TTree.h>
#include <TROOT.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <functional>
#include <set>
#include <TSystem.h>
#include <TStyle.h>

#include "BlockSquares.h"
#include "CutFiles.h"
#include "FitCore.h"
#include "Plot3DCols.h"
#include "TreeColumns.h"

// P3 (Plot3DCols.h) rewrites isReco/rawVal/rawOk in cuts into formulas of AnglesRaw and Events columns

// P3_SUB=0/1/2 runs one group (true position, block position, energy); unset runs all
static bool RunSub(int i){const char* e = std::getenv("P3_SUB"); return !e || !*e || std::atoi(e) == i;}

struct XWin {int w; std::string nCE;};

struct Plot3DPages {
    TTree* events2; // CE recon protons
    TTree* eventsAllEv; // CE + CE mix recon
    TTree* eventsAllPart; // all recon
    TCanvas* canvas;
    std::string folder;
    std::set<std::string> fitFilesStarted; // stats and fit files already truncated in this run
    std::string zdcNote = " with ZDC KE"; // the legend phrase of the plots that need a ZDC KE (empty for the position plots)
    std::string titleSuffix; // added to the title text (before the axis titles), the KE cut of the position plots
    double nCERecoAll = -1, nCEZdcAll = -1; // CE protons at the ZDC before any cut (with a reco track, and all), counted on the first plot that shows them
    // 2 passes over plotAll: pass 1 books, one event loop per tree fills the memos, pass 2 draws
    bool collect = false;
    std::map<TTree*, std::vector<std::pair<std::string, std::string>>> bookedHists; // tree -> (drawExpr, cut) as HistMT gets them
    std::vector<std::string> bookedCounts; // cuts counted on events2 (the percent boxes and countZdcAll)
    std::map<TTree*, std::vector<std::pair<std::string, std::string>>> bookedFits; // tree -> (expr, cut) of the plots with an unbinned fit
    std::map<std::string, std::vector<double>> fitValues; // key expr + cut -> fit values, filled after pass 1
    TH1D dummyH{"dummyH", "", 100, -1000, 1000}; // dummy for the tweaks in pass 1
    std::string zdcProtons, zdcReco, zdcRecoPartAll; // the cut strings, set by plotPositions and plotEnergy

    Plot3DPages(TTree* ce, TTree* allEv, TTree* allPart, TCanvas* c, const std::string& dir)
        : events2(ce), eventsAllEv(allEv), eventsAllPart(allPart), canvas(c), folder(dir){dummyH.SetDirectory(nullptr);}

    void countZdcAll(){
        if (nCERecoAll >= 0) return;
        const auto c = CountsMT(events2, {P3(zdcReco), P3(zdcProtons)}); nCERecoAll = c[0]; nCEZdcAll = c[1]; // one event loop for both
    }

    void bookZdcCounts(){bookedCounts.push_back(P3(zdcReco)); bookedCounts.push_back(P3(zdcProtons));}

    // Draw expr with cut, set title (title;xaxis;yaxis), run tweak, save to path; opt e.g. "colz"
    void drawPlot(TTree* t, const std::string& expr, const std::string& cut, const std::string& title,
                        const std::string& path, const char* opt = "", const std::function<void(TH1*)>& tweak = nullptr, int fitMode = kFitNone){ // fitMode: unbinned gaussian fit (FitCore.h), before the tweak
        gSystem->mkdir(gSystem->GetDirName(path.c_str()), true);
        if (collect){ // pass 1: book only; tweak runs on dummyH so its overlays book too
            bookedHists[t].emplace_back(P3(expr), P3(cut));
            bookedCounts.push_back(P3(cut)); bookZdcCounts();
            if (fitMode != kFitNone) bookedFits[t].emplace_back(P3(expr), P3(cut));
            if (tweak) tweak(&dummyH);
            return;
        }
        canvas->Clear();
        TH1* h = HistMT(t, P3(expr), P3(cut)); // multithreaded, answered from the memo after pass 1
        if (!h) return;
        h->Draw(opt);
        const size_t axes = title.find(';');
        h->SetTitle(PlotTitle(path, title.substr(0, axes) + titleSuffix + (axes == std::string::npos ? "" : title.substr(axes))).c_str());
        const bool ceOnly1D = t == events2 && h->GetDimension() == 1;
        const bool allPart1D = t == eventsAllPart && h->GetDimension() == 1;
        if (ceOnly1D) h->SetLineColor(CbCE());
        if (fitMode != kFitNone){ // the same values and cut as the histogram, read once more for the likelihood (no bins)
            const auto booked = fitValues.find(P3(expr) + "\x1f" + P3(cut)); // read in pass 1's flush; a fit that was not booked reads its own
            const std::vector<double> xs = booked != fitValues.end() ? booked->second : Columns(t, SplitDraw(P3(expr)).exprs, P3(cut))[0];
            if (fitMode == kFitCore) FitCore(h, xs); else FitBlocks(h, xs);
        }
        if (allPart1D) h->SetLineColor(CbAll()); // all recon charged particles are green, as in the x overlays
        if (tweak) tweak(h);
        if (ceOnly1D || allPart1D) for (TObject* o : *h->GetListOfFunctions()) if (TF1* fit = dynamic_cast<TF1*>(o)) fit->SetLineColor(kBlack); // a red histogram would hide a red fit
        const std::string hName = h->GetName(); // the stats box shows the name: a readable one until the pdf is saved
        h->SetName(StatsTitle(h, title.substr(0, std::min(title.find(','), axes)) + (t == events2 ? ", CE recon protons" : t == eventsAllEv ? ", CE + CE mix recon" : t == eventsAllPart ? ", all recon" : "")).c_str()); // quantity: the title up to its first comma
        if (t == eventsAllEv || t == eventsAllPart || t == events2) countZdcAll(); // the ZDC totals the percent boxes use, counted once
        if (t == eventsAllEv || t == eventsAllPart){ // all recon protons (or particles): the CE ones (events2) under the same cut
            canvas->cd();
            DrawCEPercent(CountMT(events2, P3(cut)), h->GetEntries(), nCERecoAll); // lost: vs every reco CE proton at the ZDC
        } else if (t == events2 && nCERecoAll > 0){ // CE protons only: share the cuts lose, vs every CE proton at the ZDC
            const double nCE = CountMT(events2, P3(cut));
            const double nBase = cut.find("isReco") != std::string::npos ? nCERecoAll : nCEZdcAll;
            canvas->cd();
            if (nCE < nBase) DrawCEPercent(nCE, -1, nBase);
        }
        WritePlotNumbers(h, path, fitFilesStarted); // stats.csv, plus fit_values.csv if h has a fit, next to the plot
        canvas->Update();
        canvas->SaveAs(path.c_str());
        if (gSystem->AccessPathName(path.c_str())){ // TPDF::Open failed once on LCRC (46 processes), so remake the folder and save again
            gSystem->mkdir(gSystem->GetDirName(path.c_str()), true);
            canvas->SaveAs(path.c_str());
        }
        h->SetName(hName.c_str());
    }
    // x:y maps: linear color scale from 0, empty bins blank
    void drawXY(TTree* t, const std::string& expr, const std::string& cut, const std::string& title, const std::string& path){
        drawPlot(t, expr, cut, title, path, "colz", [](TH1* h){h->SetMinimum(0);});
    }
    // block position map: one square per occupied tracker cell at its exact position, colored by count
    void drawXYDots(TTree* t, const std::string& expr, const std::string& cut, const std::string& title, const std::string& path, double halfRange = 0){ // halfRange > 0: hard frame of +-halfRange mm, the cells at the edge are clipped by it
        drawPlot(t, expr, cut, title, path, "colz", [&](TH1* h){if (!collect) DrawBlockSquares(h, halfRange, false);}); // BlockSquares.h, linear color scale
    }

    // 1D plot on a frame of +-half mm, bars past it clipped; call in the tweak, after the fit
    void clipX(TH1* h, double half){
        if (collect) return;
        canvas->Clear();
        TH1* fr = gPad->DrawFrame(-half, 0, half, 1.1 * h->GetMaximum());
        fr->SetTitle(h->GetTitle()); fr->GetXaxis()->SetTitle(h->GetXaxis()->GetTitle()); fr->GetYaxis()->SetTitle(h->GetYaxis()->GetTitle());
        h->Draw("sames");
    }

    // tweak helper: overlays CE protons (red) and all charged (green) on h (all recon protons, blue)
    // logY: log y from 0.5, else linear to 20% above the highest bin
    void overlayCEPart(TH1* h, const std::string& exprCE, const std::string& cutCE, const std::string& exprPart, const std::string& cutPart, const char* ceLabel, bool logY){
        if (collect){bookedHists[events2].emplace_back(P3(exprCE), P3(cutCE)); bookedHists[eventsAllPart].emplace_back(P3(exprPart), P3(cutPart)); return;}
        TH1* hCE = HistMT(events2, P3(exprCE), P3(cutCE)); hCE->Draw("same");
        TH1* hPart = HistMT(eventsAllPart, P3(exprPart), P3(cutPart)); hPart->Draw("same");
        h->SetLineColor(CbProton()); hCE->SetLineColor(CbCE()); hPart->SetLineColor(CbAll()); hCE->SetStats(0); hPart->SetStats(0);
        const double top = std::max({h->GetMaximum(), hCE->GetMaximum(), hPart->GetMaximum()});
        if (logY){h->SetMinimum(0.5); h->SetMaximum(2.0 * top); canvas->SetLogy(1);} else h->SetMaximum(1.2 * top);
        TLegend* leg = new TLegend(0.745, 0.30, 0.99, 0.42); leg->SetTextSize(0.012); // below the stats box
        leg->AddEntry(hPart, ("all recon" + zdcNote).c_str(), "l");
        leg->AddEntry(h, ("CE + CE mix recon" + zdcNote).c_str(), "l");
        leg->AddEntry(hCE, ceLabel, "l");
        leg->Draw();
    }

    void radiusOverlays(const std::string& hist, const std::string& where, const std::string& path200, const std::string& path50){
        for (const auto& o : std::vector<std::array<std::string, 3>>{{"200", path200, "(100,0,200)"}, {"50", path50, "(100,0,50)"}}){
            drawPlot(eventsAllEv, hist + o[0] + o[2], zdcReco, "Radius at last tracker" + where + ", all recon, CE + CE mix recon and CE recon protons;r = #sqrt{X^{2} + Y^{2}} (mm);Count", o[1], "", [&](TH1* h){
                overlayCEPart(h, hist + "CE" + o[0] + o[2], zdcReco, hist + "Part" + o[0] + o[2], zdcRecoPartAll, "CE recon protons", false);
            });
        }
    }

    void logOverlay(const std::string& expr, const std::string& prefix, const std::string& tag, const std::string& bins, const std::string& what, const std::string& axis, const std::string& path){
        drawPlot(eventsAllEv, expr + ">>" + prefix + tag + bins, zdcReco, what + ", all recon, CE + CE mix recon and CE recon protons with ZDC KE;" + axis + ";Count", path, "", [&](TH1* h){
            overlayCEPart(h, expr + ">>" + prefix + "CE" + tag + bins, zdcProtons, expr + ">>" + prefix + "Part" + tag + bins, zdcRecoPartAll, "CE recon protons with ZDC KE", true); // every charged particle: contains the protons
        });
        canvas->SetLogy(0);
    }

    void plotPositions(){
        // the CE particles at the last tracker, whether or not they reach the ZDC
        zdcProtons = "true"; zdcReco = zdcRecoPartAll = "isReco(fEvent) == 1"; zdcNote = "";
        nCERecoAll = nCEZdcAll = -1; // the percent boxes count against these cuts
        titleSuffix = ", has recon track, no ZDC or KE cut"; // the cut of the position plots: a recon track
        if (RunSub(0)) plotTruePositions(folder + "/1_position/1_true/"); // P3_SUB 0: 1_true
        if (RunSub(1)) plotBlockPositions(folder + "/1_position/2_block/"); // P3_SUB 1: 2_block
        titleSuffix.clear();
    }

    void plotTruePositions(const std::string& dir){
        const std::string xySlice = zdcReco + " && fabs(lastY) < 2"; // the block position plots (D) have the same cut as the true position ones
        const std::string xySliceP = zdcRecoPartAll + " && fabs(lastY) < 2";
        drawXY(eventsAllEv, "lastY:lastX>>h2xyRecon200(100,-200,200,100,-200,200)", zdcReco, "Position at last tracker, CE + CE mix recon;X Position (mm);Y Position (mm)", dir + "2_xy_recon.pdf");
        drawXY(eventsAllEv, "lastY:lastX>>h2xyRecon50(100,-50,50,100,-50,50)", zdcReco, "Position at last tracker, CE + CE mix recon;X Position (mm);Y Position (mm)", dir + "4_xy_zoom_recon.pdf");
        drawXY(events2, "lastY:lastX>>h2xyCE200(100,-200,200,100,-200,200)", zdcReco, "Position at last tracker, CE recon protons;X Position (mm);Y Position (mm)", dir + "1_xy_CE.pdf");
        drawXY(events2, "lastY:lastX>>h2xyCE50(100,-50,50,100,-50,50)", zdcReco, "Position at last tracker, CE recon protons;X Position (mm);Y Position (mm)", dir + "3_xy_zoom_CE.pdf");

        gStyle->SetOptFit(11); // fit parameters with errors (the fits are unbinned: no chi2 or probability)
        drawPlot(events2, "lastX>>hSliceX200(100,-200,200)", xySlice, "X Position at last tracker, CE recon protons, |Y| < 2 mm;X Position (mm);Count", dir + "5_x_fit_200_CE.pdf", "", nullptr, kFitCore);
        drawPlot(events2, "lastX>>hSliceX(100,-50,50)", xySlice, "X Position at last tracker, CE recon protons, |Y| < 2 mm;X Position (mm);Count", dir + "7_x_fit_50_CE.pdf", "", nullptr, kFitCore);

        // x slices, no fit: CE protons (red), all protons (blue), all charged (green)
        struct XOv {std::string bins, file, tag;};
        for (const auto& o : std::vector<XOv>{{"(100,-200,200)", "9_x_overlay_200.pdf", "200"}, {"(100,-50,50)", "10_x_overlay_50.pdf", "50"}}){
            drawPlot(eventsAllEv, "lastX>>hXOv" + o.tag + o.bins, xySlice, "X Position at last tracker, all recon, CE + CE mix recon and CE recon protons, |Y| < 2 mm;X Position (mm);Count", dir + o.file, "", [&](TH1* h){
                overlayCEPart(h, "lastX>>hXOvCE" + o.tag + o.bins, xySlice, "lastX>>hXOvPart" + o.tag + o.bins, xySliceP, "CE recon protons", false);
            });
        }
        // r of the ZDC hit, same overlay
        radiusOverlays("sqrt(lastX*lastX+lastY*lastY)>>hROv", "", dir + "11_r_overlay_200.pdf", dir + "12_r_overlay_50.pdf");
    }

    void plotBlockPositions(const std::string& dir){
        // block position: every bin holds a whole number of blocks (BlockBins, FitCore.h), else spikes
        const int nColsD = (int)ReadSettings().at("nCols_blocks"), nRowsD = (int)ReadSettings().at("nRows_blocks");
        const std::string binsSlice200 = BlockBins(nColsD, 400.0 / nColsD, 200), binsSlice50 = BlockBins(nColsD, 400.0 / nColsD, 53.5); // x slices: one bin per tracker cell, +-50 mm ones clipped at the frame
        // xy plots: one marker per occupied tracker cell (drawXYDots)
        const std::string binsCell = BlockBins(nColsD, 400.0 / nColsD, 200), binsCellY = BlockBins(nRowsD, 400.0 / nRowsD, 200), binsCellZoom = BlockBins(nColsD, 400.0 / nColsD, 53.5), binsCellZoomY = BlockBins(nRowsD, 400.0 / nRowsD, 53.5); // whole cells past +-50: the frame is +-50, the edge cells are clipped
        const std::string cellNote = Form(", 1 square per tracker cell (%d x %d over 400 mm)", nColsD, nRowsD), zoomNote = cellNote + ", edge cells clipped at 50 mm";
        drawXYDots(eventsAllEv, "lastYD:lastXD>>h2xyDRecon(" + binsCell + "," + binsCellY + ")", zdcReco, "Position at last tracker BLOCK, CE + CE mix recon" + cellNote + ";X Position (mm);Y Position (mm)", dir + "2_xy_recon.pdf");
        drawXYDots(eventsAllEv, "lastYD:lastXD>>h2xyDReconZoom(" + binsCellZoom + "," + binsCellZoomY + ")", zdcReco, "Position at last tracker BLOCK, CE + CE mix recon" + zoomNote + ";X Position (mm);Y Position (mm)", dir + "4_xy_zoom_recon.pdf", 50);
        drawXYDots(events2, "lastYD:lastXD>>h2xyDCE(" + binsCell + "," + binsCellY + ")", zdcReco, "Position at last tracker BLOCK, CE recon protons" + cellNote + ";X Position (mm);Y Position (mm)", dir + "1_xy_CE.pdf");
        drawXYDots(events2, "lastYD:lastXD>>h2xyDCEZoom(" + binsCellZoom + "," + binsCellZoomY + ")", zdcReco, "Position at last tracker BLOCK, CE recon protons" + zoomNote + ";X Position (mm);Y Position (mm)", dir + "3_xy_zoom_CE.pdf", 50);

        // the six x fits: ZDC hit and a recon track only
        const std::string xySliceB = zdcReco + " && fabs(lastYD) < 2", xySliceBP = zdcRecoPartAll + " && fabs(lastYD) < 2";
        drawPlot(events2, "lastXD>>hSliceDX200(" + binsSlice200 + ")", xySliceB, "X Position at last tracker BLOCK, CE recon protons, |Y| < 2 mm;X Position (mm);Count", dir + "5_x_fit_200_CE.pdf", "", nullptr, kFitBlocks); //whole blocks per bin
        drawPlot(events2, "lastXD>>hSliceDX(" + binsSlice50 + ")", xySliceB, "X Position at last tracker BLOCK, CE recon protons, |Y| < 2 mm, edge cells clipped at 50 mm;X Position (mm);Count", dir + "7_x_fit_50_CE.pdf", "", [&](TH1* h){clipX(h, 50);}, kFitBlocks);
        for (const auto& o : std::vector<std::array<std::string, 4>>{{"200", binsSlice200, "6_x_overlay_200.pdf", ""}, {"50", binsSlice50, "8_x_overlay_50.pdf", ", edge cells clipped at 50 mm"}}){
            const std::string tag = o[0], bins = "(" + o[1] + ")";
            drawPlot(eventsAllEv, "lastXD>>hXOvD" + tag + bins, xySliceB, "X Position at last tracker BLOCK, all recon, CE + CE mix recon and CE recon protons, |Y| < 2 mm" + o[3] + ";X Position (mm);Count", dir + o[2], "", [&](TH1* h){
                overlayCEPart(h, "lastXD>>hXOvDCE" + tag + bins, xySliceB, "lastXD>>hXOvDPart" + tag + bins, xySliceBP, "CE recon protons", false);
                if (tag == "50") h->GetXaxis()->SetRangeUser(-50, 50);
            });
        }

        // r of the last tracker block, same overlay
        radiusOverlays("sqrt(lastXD*lastXD+lastYD*lastYD)>>hROvD", " BLOCK", dir + "13_r_overlay_200.pdf", dir + "14_r_overlay_50.pdf");

        // RECONPHIBL_ESTNEU (rawVal 15, deg), |Y| < 2 mm events, no fit
        const std::string phiOk = " && rawOk(fEvent, 15)";
        // |X| < 200 mm (file 9) and < 50 mm (file 10)
        for (const auto& pw : std::vector<XWin>{{200, "9"}, {50, "10"}}){
            const std::string tag = std::to_string(pw.w), xWin = Form(" && fabs(lastXD) < %d", pw.w), winNote = Form(", |X| < %d mm", pw.w);
            drawPlot(events2, "rawVal(fEvent, 15)>>hPhiDY2CE" + tag + "(100,0,360)", xySliceB + phiOk + xWin, "RECONPHIBL_ESTNEU, CE recon protons, |Y| < 2 mm" + winNote + ";RECONPHIBL_ESTNEU (degrees);Count", dir + pw.nCE + "_phiBlock_" + tag + "_CE.pdf");
        }
        // RECONTHETABL_ESTNEU (rawVal 11, deg), files 11, 12
        const std::string thOk = " && rawOk(fEvent, 11)", thBins = Form("(100,0,%g)", ThetaAxisMax()), thE = "rawVal(fEvent, 11)>>";
        for (const auto& tw : std::vector<XWin>{{200, "11"}, {50, "12"}}){
            const std::string tag = std::to_string(tw.w), xWin = Form(" && fabs(lastXD) < %d", tw.w), winNote = Form(", |X| < %d mm", tw.w);
            drawPlot(events2, thE + "hThDY2CE" + tag + thBins, xySliceB + thOk + xWin, "RECONTHETABL_ESTNEU, CE recon protons, |Y| < 2 mm" + winNote + ";RECONTHETABL_ESTNEU (degrees);Count", dir + tw.nCE + "_thetaBlock_" + tag + "_CE.pdf");
        }
    }

    // 2_energy/ holds the energy plots
    void plotEnergy(){
        zdcProtons = "zdcKEAll > 0"; zdcReco = zdcProtons + " && isReco(fEvent)"; zdcRecoPartAll = "zdcKEAll > 0 && isReco(fEvent)"; zdcNote = " with ZDC KE";
        nCERecoAll = nCEZdcAll = -1;
        const std::string dir = folder + "/2_energy/";
        gSystem->mkdir(dir.c_str(), true);
        titleSuffix = ", no KE cut";
        // 2_energy/<n>_<quantity><range>_<CE or recon>.pdf
        // KE axis 0 to KeAxisMax (FitCore.h)
        const double keAxisMax = KeAxisMax();
        const std::string keTag = Form("_%gto%gk", 0.0, keAxisMax / 1000), keBins = Form("(100,%g,%g)", 0.0, keAxisMax);
        // true and smeared KE at the ZDC, summed over all particles of the event
        logOverlay("zdcKEAll", "hKE", keTag.substr(1), keBins, "True ZDC KE (sum of all particles of the event, charged and neutral)", "ZDC KE sum of the event (MeV)", dir + "1_true_ke" + keTag + ".pdf");
        logOverlay("zdcKEAllD", "hKE", keTag.substr(1), keBins, "Smeared ZDC KE (sum of all particles of the event, charged and neutral)", "Smeared ZDC KE sum of the event (MeV)", dir + "2_smeared_ke" + keTag + ".pdf");

        // zdcKEAll = true KE, zdcKEAllD = smeared, dE = zdcKEAllD - zdcKEAll (MeV)
        // dE axis +-10000 MeV at 25 GeV/c, scales with sqrt(KE)
        const double smearLim = 10000.0 * std::sqrt(kBeamKE / 24078.0);

        drawPlot(events2, Form("zdcKEAllD-zdcKEAll>>hSmearDiffCE(100,-%g,%g)", smearLim, smearLim), zdcProtons, "Energy Difference at ZDC, CE recon protons with ZDC KE;zdcKEAllD - zdcKEAll (MeV);Count", dir + "5_diff_CE.pdf", "", nullptr, kFitCore);

        const std::string pct = "100*((zdcKEAllD-zdcKEAll)/zdcKEAll)"; // bracketed: TTree::Draw would read 100*(a-b/c)
        drawPlot(events2, pct + ">>hSmearPctCE(100,-100,100)", zdcProtons, "Percent Error at ZDC, CE recon protons with ZDC KE;Percent Error (%);Count", dir + "7_pct_CE.pdf", "", nullptr, kFitCore);

        logOverlay("zdcKEAllD-zdcKEAll", "hOv", "Diff", Form("(100,-%g,%g)", smearLim, smearLim), "Energy Difference at ZDC", "zdcKEAllD - zdcKEAll (MeV)", dir + "9_diff_overlay.pdf");
        logOverlay(pct, "hOv", "Pct", "(100,-100,100)", "Percent Error at ZDC", "Percent Error (%)", dir + "10_pct_overlay.pdf");
        titleSuffix.clear();
    }

    void fillHistMemo(){
        for (auto& [tree, reqs] : bookedHists){ // a repeated histogram name in one HistsMT call replaces the first, so it waits for a later round
            std::sort(reqs.begin(), reqs.end()); reqs.erase(std::unique(reqs.begin(), reqs.end()), reqs.end());
            std::vector<std::vector<std::pair<std::string, std::string>>> rounds;
            std::vector<std::set<std::string>> roundNames;
            for (const auto& rq : reqs){
                const std::string target = SplitDraw(rq.first).target, name = target.substr(0, target.find('('));
                size_t k = 0;
                while (k < rounds.size() && roundNames[k].count(name)) k++;
                if (k == rounds.size()){rounds.emplace_back(); roundNames.emplace_back();}
                rounds[k].push_back(rq); roundNames[k].insert(name);
            }
            for (const auto& round : rounds) for (TH1* h : HistsMT(tree, round)) delete h; // the memo keeps its own clone
        }
    }

    void fillCountMemo(){
        std::sort(bookedCounts.begin(), bookedCounts.end()); bookedCounts.erase(std::unique(bookedCounts.begin(), bookedCounts.end()), bookedCounts.end());
        CountsMT(events2, bookedCounts);
    }

    void fillFitMemo(){
        for (auto& [tree, reqs] : bookedFits){ // all fits of a tree in one read; rows with flag 1 match Columns(tree, expr, cut)
            std::sort(reqs.begin(), reqs.end()); reqs.erase(std::unique(reqs.begin(), reqs.end()), reqs.end());
            std::vector<std::string> exprs;
            for (const auto& rq : reqs){exprs.push_back(SplitDraw(rq.first).exprs[0]); exprs.push_back("((" + (rq.second.empty() ? std::string("1") : rq.second) + ") ? 1.0 : 0.0)");}
            const auto cols = Columns(tree, exprs);
            for (size_t j = 0; j < reqs.size(); j++){
                std::vector<double>& xs = fitValues[reqs[j].first + "\x1f" + reqs[j].second];
                for (size_t i = 0; i < cols[2 * j].size(); i++) if (cols[2 * j + 1][i] > 0.5) xs.push_back(cols[2 * j][i]);
            }
        }
    }

    void plotAll(){
        // position plots: no KE cut, no ZDC requirement
        plotPositions();
        if (RunSub(2)) plotEnergy();
    }

    void run(){
        collect = true; plotAll(); collect = false; // pass 1: book
        fillHistMemo();
        fillCountMemo();
        fillFitMemo();
        plotAll(); // pass 2: draw, every HistMT and CountMT answered from the memo
    }
};

void F1_2_Plot3D(){
    ROOT::EnableImplicitMT(NThreads()); // implicit MT for the file reads (NThreads: ANA_NTHREADS, FitCore.h)
    FastJit();
    const std::string folder = "plots";

    // CE and recon plots share a folder, names end in _CE or _recon
    gSystem->mkdir(folder.c_str(), true);

    // rows of AnglesRaw split by evClass, with Plot3D columns (Plot3DCols.h):
    // events2 = CE (0), eventsAllEv = CE + CE mix (0, 1), eventsAllPart = all recon
    // each is cut_angles_all.root opened again with its own row filter (SetRowFilter, TreeColumns.h)
    const auto openRows = [](const char* rows) -> TTree* {
        TFile* f = TFile::Open("cuts/cut_angles_all.root", "READ");
        TTree* t = f && !f->IsZombie() ? (TTree*)f->Get(kAngleTree) : nullptr;
        if (!t || !t->GetBranch("nRecoEv")) return nullptr; // ReconAngleAll.cpp of this version: the event columns are on the rows
        SetRowFilter(t, rows);
        return t;
    };
    TTree *events2 = openRows("evClass == 0");
    // energy plots need a ZDC KE: zdcKEAll > 0 in their cut strings
    TTree* eventsAllEv = openRows("evClass == 0 || evClass == 1");
    TTree* eventsAllPart = openRows("");
    if (!events2 || !eventsAllEv || !eventsAllPart){Error("Plot3D", "missing cuts/cut_angles_all.root or cuts/cut_events.root (run ReconAngleAll.cpp first)"); return;}

    TCanvas* canvas = new TCanvas("canvas", "Plots", 1500, 1200);
    gPad->SetRightMargin(0.30);
    gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13); // room for the rotated Y title and bottom tick labels
    gStyle->SetStatX(0.99); gStyle->SetStatW(0.19); gStyle->SetPalette(kViridis); gStyle->SetNumberContours(255); gStyle->SetNdivisions(505, "X"); // stats/fit box to the right, fewer x labels

    Plot3DPages(events2, eventsAllEv, eventsAllPart, canvas, folder).run();
    BoxAndCropPlots();
}
