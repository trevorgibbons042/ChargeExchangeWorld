#include <TFile.h>
#include <TKey.h>
#include <TTree.h>
#include <TH1D.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLine.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "FitCore.h"

// 10_BDTcuts: P fits, efficiencies and FOM per BDT cut (scan_stats.csv) plus TMVA training plots
// Signal = evClass 0, background = evClass 2; CE mix is in neither
// Usage, in the run folder after F9: root -l -b -q 'F10_BDTCuts.cpp'
namespace {
int SignalColor(){return CbCE();}
int BackgroundColor(){return CbAll();}

double Ratio(double a, double b){return b > 0 ? a / b : 0.0;}
double SigEff(const CutRow& r){return Ratio(r.nS, r.sAll);}
double BkgEff(const CutRow& r){return Ratio(r.nB, r.bAll);}
double BkgRejection(const CutRow& r){return r.bAll > 0 ? 1.0 - r.nB / r.bAll : 0.0;}
double Purity(const CutRow& r){return Ratio(r.nS, r.nS + r.nB);}
double Contamination(const CutRow& r){return Ratio(r.nB, r.nS + r.nB);}
double Significance(const CutRow& r){return Ratio(r.nS, std::sqrt(r.nS + r.nB));}
// FOM as F5: N_S / N_neutrons * A_eff^2 (signal tracks passing the cut)
double Fom(const CutRow& r){return r.totN > 0 ? r.nS / r.totN * r.meanA * r.meanA : 0.0;}
bool HasBoth(const CutRow& r){return r.sAll > 0 && r.bAll > 0;}
bool LabelledCut(double cut){return std::lround(cut * 100) % 10 == 0;} // a label every 0.1 only, the 0.02 steps would overlap

void StyleGraph(TGraph& g, int color, int marker, double size = 1.3){g.SetLineColor(color); g.SetMarkerColor(color); g.SetMarkerStyle(marker); g.SetMarkerSize(size); g.SetLineWidth(2);}
void StyleLine(TH1* h, int color, int width){h->SetStats(0); h->SetLineColor(color); h->SetLineWidth(width);}
void StyleLegend(TLegend& leg){leg.SetBorderSize(0); leg.SetFillStyle(0);}

void SetupFrame(TH1& frame, double ymin, double ymax, const std::string& path, const std::string& title){
    frame.SetStats(0); frame.SetMinimum(ymin); frame.SetMaximum(ymax);
    frame.SetTitle(PlotTitle(path, title).c_str());
}

void WriteCutTable(const std::vector<CutRow>& rows, const std::string& dir){
    std::ofstream t(dir + "/bdt_cut_table.csv");
    t.precision(10);
    t << "cut,sAll,bAll,nS,nB,sigEff,bkgEff,bkgRejection,purity,contamination,significance,FOM,nFitCEMix,pCEMix,errCEMix,nFitAll,pAll,errAll,nFitCE,pCE,errCE,PPValue\n";
    for (const CutRow& r : rows)
        t << r.cut << "," << r.sAll << "," << r.bAll << "," << r.nS << "," << r.nB << "," << SigEff(r) << "," << BkgEff(r) << "," << BkgRejection(r) << "," << Purity(r) << "," << Contamination(r) << "," << Significance(r) << "," << Fom(r) << ","
          << r.nFitMix << "," << r.pMix << "," << r.eMix << "," << r.nFitAll << "," << r.pAll << "," << r.eAll << "," << r.nFitCE << "," << r.pCE << "," << r.eCE << "," << r.ppv << "\n";
}

// P of CE, CE + CE mix and total recon fits vs BDT cut; dotted line = true P
void DrawPVsCut(TCanvas& c, const std::vector<CutRow>& rows, const std::string& dir){
    struct Series {const char* name; int color, marker; double shift, CutRow::*n, CutRow::*p, CutRow::*e;};
    const Series series[3] = {
        {"CE recon protons (fitted at the true CE angle)", CbCE(), 33, -0.005, &CutRow::nFitCE, &CutRow::pCE, &CutRow::eCE},
        {"CE + CE mix recon protons", CbProton(), 20, 0.0, &CutRow::nFitMix, &CutRow::pMix, &CutRow::eMix},
        {"total recon particles", CbAll(), 21, 0.005, &CutRow::nFitAll, &CutRow::pAll, &CutRow::eAll}};
    const std::string path = dir + "/1_P_vs_BDTcut.pdf";
    TGraphErrors* g[3];
    double lo = rows[0].ppv, hi = rows[0].ppv;
    for (int s = 0; s < 3; s++){
        const Series& q = series[s];
        g[s] = new TGraphErrors();
        for (const CutRow& r : rows){
            if (r.*q.n < 10) continue; // no fit
            const double p = r.*q.p, e = r.*q.e;
            const int i = g[s]->GetN();
            g[s]->SetPoint(i, r.cut + q.shift, p); g[s]->SetPointError(i, 0, e);
            lo = std::min(lo, p - e); hi = std::max(hi, p + e);
        }
        StyleGraph(*g[s], q.color, q.marker);
    }
    const double xLo = rows.front().cut - 0.05, xHi = rows.back().cut + 0.05;
    TH1F frame("hFrameP", "", 1, xLo, xHi);
    // P is between -1 and 1; points with a larger error bar run off the frame
    SetupFrame(frame, -1.0, 1.0, path, "polarization fit P vs BDT score cut, BDT score >= cut is the only cut (no other cut);BDT score cut;polarization fit P");
    c.Clear(); c.SetLogx(false); c.SetLogy(false);
    frame.Draw("axis");
    TLine lt(xLo, rows[0].ppv, xHi, rows[0].ppv); lt.SetLineStyle(3); lt.SetLineWidth(3); lt.Draw();
    TLegend leg(0.12, 0.13, 0.70, 0.27); // the low part of the frame is empty
    StyleLegend(leg);
    for (int s = 0; s < 3; s++){g[s]->Draw("PZ same"); leg.AddEntry(g[s], series[s].name, "pl");}
    TLine* dummy = new TLine(); dummy->SetLineStyle(3); dummy->SetLineWidth(3);
    leg.AddEntry(dummy, Form("true P (PPValue) = %.3g", rows[0].ppv), "l");
    leg.Draw();
    c.SaveAs(path.c_str());
    for (int s = 0; s < 3; s++) delete g[s];
}

// fraction of signal and background tracks passing each BDT cut
void DrawSignalVsBkgEff(TCanvas& c, const std::vector<CutRow>& rows, const std::string& dir){
    const std::string path = dir + "/2_signalEff_vs_bkgEff.pdf";
    TGraph g;
    std::vector<double> cutOfPoint;
    double xMin = 1.0;
    for (const CutRow& r : rows){
        if (!HasBoth(r)) continue;
        const double bkg = BkgEff(r);
        if (bkg > 0) xMin = std::min(xMin, bkg);
        g.SetPoint(g.GetN(), bkg > 0 ? bkg : 1e-9, SigEff(r));
        cutOfPoint.push_back(r.cut);
    }
    TH1F frame("hFrameE", "", 1, 0.5 * xMin, 1.5);
    SetupFrame(frame, 0.0, 1.08, path, "signal efficiency vs background efficiency of the BDT score cuts -0.50 to 0.20, no other cut;background efficiency (background tracks passing / all background tracks);signal efficiency (signal tracks passing / all signal tracks)");
    c.Clear(); c.SetLogx(true); c.SetLogy(false);
    frame.Draw("axis");
    StyleGraph(g, SignalColor(), 20);
    g.Draw("PL same");
    TLatex tl; tl.SetTextSize(0.028); tl.SetTextAlign(13);
    for (int j = 0; j < g.GetN(); j++){
        if (!LabelledCut(cutOfPoint[j])) continue;
        double x, y; g.GetPoint(j, x, y);
        tl.DrawLatex(x * 1.12, y - 0.015, Form("%.2f", cutOfPoint[j]));
    }
    c.SaveAs(path.c_str());
    c.SetLogx(false);
}

// ROC curve: background rejection vs signal efficiency
void DrawCutRoc(TCanvas& c, const std::vector<CutRow>& rows, const std::string& dir){
    const std::string path = dir + "/2a_signalEff_vs_bkgRejection.pdf";
    TGraph g;
    std::vector<double> cutOfPoint;
    for (const CutRow& r : rows){
        if (!HasBoth(r)) continue;
        g.SetPoint(g.GetN(), SigEff(r), BkgRejection(r));
        cutOfPoint.push_back(r.cut);
    }
    TH1F frame("hFrameRoc", "", 1, 0.0, 1.05);
    SetupFrame(frame, 0.0, 1.08, path, "background rejection vs signal efficiency of the BDT score cuts -0.50 to 0.20, signal = CE only tracks (evClass 0), background = non-CE tracks (evClass 2), no other cut;signal efficiency;background rejection (1 - background efficiency)");
    c.Clear(); c.SetLogx(false); c.SetLogy(false); c.SetGrid();
    frame.Draw("axis");
    StyleGraph(g, SignalColor(), 20, 1.0);
    g.Draw("PL same");
    TLatex tl; tl.SetTextSize(0.028); tl.SetTextAlign(13);
    for (int j = 0; j < g.GetN(); j++){
        if (!LabelledCut(cutOfPoint[j])) continue;
        double x, y; g.GetPoint(j, x, y);
        tl.DrawLatex(x + 0.01, y - 0.015, Form("%.2f", cutOfPoint[j]));
    }
    c.SaveAs(path.c_str());
    c.SetGrid(0, 0);
}

// per quantity vs BDT cut; S = evClass 0 passing, B = evClass 2 passing
void DrawCutMetrics(TCanvas& c, const std::vector<CutRow>& rows, const std::string& dir){
    gSystem->mkdir((dir + "/3_cut_metrics").c_str(), true);
    struct Metric {const char* file; const char* title; const char* yTitle; bool logY; int marker, color; double (*value)(const CutRow&);};
    const Metric metrics[6] = {
        {"1_signalEfficiency", "signal efficiency, CE only tracks passing / all CE only tracks", "signal efficiency", false, 20, CbCE(), SigEff},
        {"2_backgroundEfficiency", "background efficiency, non-CE tracks passing / all non-CE tracks", "background efficiency", true, 21, CbAll(), BkgEff},
        {"3_backgroundRejection", "background rejection, 1 - background efficiency", "background rejection", false, 33, CbProton(), BkgRejection},
        {"4_purity", "purity S / (S + B)", "purity", false, 22, kBlack, Purity},
        {"5_contamination", "contamination B / (S + B)", "contamination", false, 23, kMagenta + 1, Contamination},
        {"6_significance", "significance S / #sqrt{S + B}", "significance", false, 34, kOrange + 7, Significance}};
    for (int q = 0; q < 6; q++){
        const Metric& m = metrics[q];
        const std::string path = dir + "/3_cut_metrics/" + m.file + "_vs_BDTcut.pdf";
        TGraph g;
        double top = 0;
        for (const CutRow& r : rows){
            const double y = m.value(r);
            if (m.logY && y <= 0) continue; // log axis
            g.SetPoint(g.GetN(), r.cut, y); top = std::max(top, y);
        }
        if (g.GetN() == 0) continue;
        double ymin = 0.0, ymax = q < 5 ? 1.08 : 1.15 * top;
        if (m.logY){ymin = 1e-8; ymax = 3.0;}
        TH1F frame(Form("hFrameM%d", q), "", 1, rows.front().cut - 0.05, rows.back().cut + 0.05);
        SetupFrame(frame, ymin, ymax, path, std::string(m.title) + " vs BDT score cut, BDT score >= cut is the only cut (no other cut), signal = CE only tracks (evClass 0), background = non-CE tracks (evClass 2);BDT score cut;" + m.yTitle);
        c.Clear(); c.SetLogx(false); c.SetLogy(m.logY);
        frame.Draw("axis");
        StyleGraph(g, m.color, m.marker);
        g.Draw("PL same");
        c.SaveAs(path.c_str());
        c.SetLogy(false);
    }
}

// FOM (as F5_FomCalc.cpp) of signal passing each cut
void DrawFomVsCut(TCanvas& c, const std::vector<CutRow>& rows, const std::string& dir){
    const std::string path = dir + "/4_FOM_vs_BDTcut.pdf";
    TGraph g;
    double top = 0;
    for (const CutRow& r : rows){g.SetPoint(g.GetN(), r.cut, Fom(r)); top = std::max(top, Fom(r));}
    TH1F frame("hFrameFom", "", 1, rows.front().cut - 0.05, rows.back().cut + 0.05);
    SetupFrame(frame, 0.0, 1.15 * (top > 0 ? top : 1.0), path, "FOM vs BDT score cut, FOM = N_{S} / N_{neutrons} #times A_{eff}^{2}, N_{S} = signal tracks passing, BDT score >= cut is the only cut (no other cut);BDT score cut;FOM");
    c.Clear(); c.SetLogx(false); c.SetLogy(false);
    frame.Draw("axis");
    StyleGraph(g, CbCE(), 20);
    g.Draw("PL same");
    c.SaveAs(path.c_str());
}

void DrawBdtCuts(TCanvas& c, const std::string& dir){
    std::vector<CutRow> rows;
    for (int hund = -50; hund <= 20; hund += 2){ // the cuts in hundredths, as F9_PlotReconNew.cpp
        CutRow r;
        r.cut = hund / 100.0;
        if (ReadCutRow(Form("%s/scan_csv/BDT%.2f/scan_stats.csv", dir.c_str(), r.cut), r)) rows.push_back(r);
    }
    if (rows.empty()){Warning("F10_BDTCuts", "no %s/scan_csv/BDT<cut>/scan_stats.csv (run F9_PlotReconNew.cpp with cuts/tmva_scores.root)", dir.c_str()); return;}
    WriteCutTable(rows, dir);
    DrawPVsCut(c, rows, dir);
    DrawSignalVsBkgEff(c, rows, dir);
    DrawCutRoc(c, rows, dir);
    DrawCutMetrics(c, rows, dir);
    DrawFomVsCut(c, rows, dir);
}

// a pdf of one histogram pair, signal and background, normalised to unit area
void DrawPair(TCanvas& c, TH1* s, TH1* b, const std::string& path, const std::string& title){
    TH1* hs = (TH1*)s->Clone(Form("%s_cs", s->GetName())); TH1* hb = (TH1*)b->Clone(Form("%s_cb", b->GetName()));
    hs->SetDirectory(nullptr); hb->SetDirectory(nullptr);
    if (hs->Integral() > 0) hs->Scale(1.0 / hs->Integral());
    if (hb->Integral() > 0) hb->Scale(1.0 / hb->Integral());
    StyleLine(hs, SignalColor(), 2); StyleLine(hb, BackgroundColor(), 2);
    hs->SetTitle(PlotTitle(path, title).c_str());
    hs->SetMaximum(1.35 * std::max(hs->GetMaximum(), hb->GetMaximum())); hs->SetMinimum(0.0);
    c.Clear(); c.SetLogy(false);
    hs->Draw("hist"); hb->Draw("hist same");
    TLegend leg(0.62, 0.78, 0.96, 0.90);
    StyleLegend(leg);
    leg.AddEntry(hs, "signal (fit used a CE child hit)", "l"); leg.AddEntry(hb, "background (no CE child hit)", "l");
    leg.Draw();
    c.SaveAs(path.c_str());
    delete hs; delete hb;
}

// BDT score, test (histograms) vs training (markers); KS probabilities check overtraining
void DrawResponse(TCanvas& c, TH1D* s, TH1D* b, TH1D* ts, TH1D* tb, const std::string& tdir){
    const std::string path = tdir + "/1_BDT_response.pdf";
    s->SetStats(0);
    s->SetLineColor(SignalColor()); s->SetFillColorAlpha(SignalColor(), 0.3); s->SetLineWidth(2);
    b->SetLineColor(BackgroundColor()); b->SetFillColorAlpha(BackgroundColor(), 0.3); b->SetLineWidth(2);
    ts->SetMarkerStyle(20); ts->SetMarkerColor(SignalColor()); ts->SetLineColor(SignalColor()); tb->SetMarkerStyle(21); tb->SetMarkerColor(BackgroundColor()); tb->SetLineColor(BackgroundColor());
    s->SetTitle(PlotTitle(path, "BDT response, test sample (histograms) and training sample (markers), no cuts;BDT score;(1/N) dN/dx").c_str());
    s->SetMaximum(1.5 * std::max(std::max(s->GetMaximum(), b->GetMaximum()), std::max(ts->GetMaximum(), tb->GetMaximum()))); s->SetMinimum(0.0);
    c.Clear(); c.SetLogy(false);
    s->Draw("hist"); b->Draw("hist same"); ts->Draw("E same"); tb->Draw("E same");
    TLegend leg(0.12, 0.74, 0.55, 0.90);
    StyleLegend(leg);
    leg.AddEntry(s, "signal, test", "f"); leg.AddEntry(b, "background, test", "f"); leg.AddEntry(ts, "signal, training", "p"); leg.AddEntry(tb, "background, training", "p");
    leg.Draw();
    TLatex tx; tx.SetNDC(); tx.SetTextSize(0.026);
    tx.DrawLatex(0.58, 0.86, Form("KS test vs training  signal %.3f, background %.3f", s->KolmogorovTest(ts), b->KolmogorovTest(tb)));
    c.SaveAs(path.c_str());
}

// ROC, training dashed
void DrawTmvaRoc(TCanvas& c, TH1D* rej, TH1D* trej, const std::string& tdir){
    const std::string path = tdir + "/2_ROC.pdf";
    StyleLine(rej, SignalColor(), 3);
    rej->SetTitle(PlotTitle(path, "ROC curve of the BDT, test sample (solid) and training sample (dashed), no cuts;signal efficiency;background rejection").c_str());
    rej->SetMinimum(0.0); rej->SetMaximum(1.1);
    c.Clear(); c.SetLogy(false); c.SetGrid();
    rej->Draw("hist");
    if (trej){trej->SetLineColor(kBlack); trej->SetLineStyle(2); trej->SetLineWidth(2); trej->Draw("hist same");}
    TLatex tx; tx.SetNDC(); tx.SetTextSize(0.03);
    std::string roc = Form("ROC integral, test %.3f", rej->Integral("width")); // not nested in one Form: it reuses one buffer
    if (trej) roc += Form(", training %.3f", trej->Integral("width"));
    tx.DrawLatex(0.15, 0.30, roc.c_str());
    c.SaveAs(path.c_str());
    c.SetGrid(0, 0);
}

// 3_cut_efficiencies: the share of the test signal and background above each BDT cut
void DrawCutEfficiencies(TCanvas& c, TH1D* es, TH1D* eb, const std::string& sample, const std::string& tdir){
    const std::string path = tdir + "/3_cut_efficiencies.pdf";
    StyleLine(es, SignalColor(), 3); eb->SetLineColor(BackgroundColor()); eb->SetLineWidth(3);
    es->SetTitle(PlotTitle(path, "BDT cut efficiencies, " + sample + ";BDT score cut;efficiency (events with a score above the cut / all events)").c_str());
    es->SetMinimum(0.0); es->SetMaximum(1.15);
    c.Clear(); c.SetLogy(false);
    es->Draw("hist"); eb->Draw("hist same");
    TLegend leg(0.62, 0.78, 0.96, 0.90);
    StyleLegend(leg);
    leg.AddEntry(es, "signal efficiency", "l"); leg.AddEntry(eb, "background efficiency", "l");
    leg.Draw();
    c.SaveAs(path.c_str());
}

TH1D* Detached(TH1D* h, const char* name){
    TH1D* copy = (TH1D*)h->Clone(name);
    copy->SetDirectory(nullptr);
    return copy;
}

// TMVAGui mvaeffs: S, B from the test sample; significance scaled to max 1
void DrawClassifierEfficiencies(TCanvas& c, TH1D* es, TH1D* eb, double nSig, double nBkg, const std::string& sample, const std::string& tdir){
    const std::string path = tdir + "/5a_classifier_cut_efficiencies.pdf";
    TH1D *pu = Detached(es, "hMvaPurity"), *ep = Detached(es, "hMvaEffPur"), *sg = Detached(es, "hMvaSignif");
    double sgMax = 0, cutAtMax = 0;
    for (int i = 1; i <= es->GetNbinsX(); i++){
        const double S = es->GetBinContent(i) * nSig, B = eb->GetBinContent(i) * nBkg;
        const double pur = Ratio(S, S + B), sig = Ratio(S, std::sqrt(S + B));
        pu->SetBinContent(i, pur); ep->SetBinContent(i, es->GetBinContent(i) * pur); sg->SetBinContent(i, sig);
        if (sig > sgMax){sgMax = sig; cutAtMax = es->GetBinCenter(i);}
    }
    if (sgMax > 0) sg->Scale(1.0 / sgMax);
    TH1D *se = Detached(es, "hMvaEffS"), *be = Detached(eb, "hMvaEffB");
    const int col[5] = {SignalColor(), BackgroundColor(), kBlack, kMagenta + 1, CbProton()};
    TH1D* h[5] = {se, be, pu, ep, sg};
    const char* nm[5] = {"signal efficiency", "background efficiency", "signal purity S/(S+B)", "signal efficiency #times purity", "significance S/#sqrt{S+B} (scaled to its maximum)"};
    for (int q = 0; q < 5; q++) StyleLine(h[q], col[q], 3);
    se->SetTitle(PlotTitle(path, "classifier cut efficiencies vs BDT cut, " + sample + ";BDT score cut;efficiency, purity, scaled significance").c_str());
    se->SetMinimum(0.0); se->SetMaximum(1.35);
    c.Clear(); c.SetLogy(false);
    se->Draw("hist");
    for (int q = 1; q < 5; q++) h[q]->Draw("hist same");
    TLegend leg(0.12, 0.76, 0.70, 0.90);
    StyleLegend(leg); leg.SetNColumns(1);
    for (int q = 0; q < 5; q++) leg.AddEntry(h[q], nm[q], "l");
    leg.Draw();
    TLatex tx; tx.SetNDC(); tx.SetTextSize(0.026);
    tx.DrawLatex(0.14, 0.70, Form("maximum significance %.1f at BDT cut %.3f (S = %.0f test signal, B = %.0f test background events)", sgMax, cutAtMax, nSig, nBkg));
    c.SaveAs(path.c_str());
    for (int q = 0; q < 5; q++) delete h[q];
}

// 4_ and 5_correlation: the linear correlations of the input variables
void DrawCorrelations(TCanvas& c, TFile& f, const std::string& tdir){
    const char* corr[2] = {"CorrelationMatrixS", "CorrelationMatrixB"};
    const char* corrName[2] = {"signal", "background"};
    for (int k = 0; k < 2; k++){
        TH2F* h = (TH2F*)f.Get(Form("dataset/%s", corr[k]));
        if (!h) continue;
        const std::string path = Form("%s/%d_correlation_%s.pdf", tdir.c_str(), k + 4, corrName[k]);
        h->SetStats(0); h->SetMarkerSize(1.0);
        h->SetTitle(PlotTitle(path, std::string("linear correlation of the BDT input variables, ") + corrName[k] + ", TMVA training sample, no cuts").c_str());
        gStyle->SetPaintTextFormat("4.0f");
        c.Clear(); c.SetLogy(false); c.SetLeftMargin(0.22); c.SetBottomMargin(0.22); c.SetRightMargin(0.16);
        h->Draw("COLZ TEXT");
        c.SaveAs(path.c_str());
        c.SetLeftMargin(0.13); c.SetBottomMargin(0.13); c.SetRightMargin(0.04);
    }
}

// input_variables: every input of the BDT, signal and background normalised to unit area
void DrawInputVariables(TCanvas& c, TFile& f, const std::string& tdir){
    TDirectory* iv = (TDirectory*)f.Get("dataset/InputVariables_Id");
    if (!iv) return;
    int n = 0;
    TIter next(iv->GetListOfKeys());
    while (TKey* key = (TKey*)next()){
        const std::string nm = key->GetName(), tag = "__Signal_Id"; // TMVA names them <variable>__Signal_Id and <variable>__Background_Id (Transformations=I)
        if (nm.size() <= tag.size() || nm.compare(nm.size() - tag.size(), tag.size(), tag) != 0) continue;
        const std::string var = nm.substr(0, nm.size() - tag.size());
        TH1* hs = (TH1*)iv->Get(nm.c_str());
        TH1* hb = (TH1*)iv->Get((var + "__Background_Id").c_str());
        if (!hs || !hb) continue;
        DrawPair(c, hs, hb, Form("%s/input_variables/%d_%s.pdf", tdir.c_str(), ++n, var.c_str()), var + ", signal vs background, TMVA training sample (unit area), no cuts;" + var + ";fraction of events");
    }
}

void DrawTmva(TCanvas& c, const char* file, const std::string& dir){
    TFile f(file);
    if (f.IsZombie()){Warning("F10_BDTCuts", "no %s (run TmvaTrain.cpp), no TMVA plots", file); return;}
    TDirectory* bd = (TDirectory*)f.Get("dataset/Method_BDT/BDT");
    if (!bd){Warning("F10_BDTCuts", "no dataset/Method_BDT/BDT in %s, no TMVA plots", file); return;}
    const std::string tdir = dir + "/TMVA";
    gSystem->mkdir((tdir + "/input_variables").c_str(), true);
    const std::string sample = "TMVA test sample (half of the TMVA input events), no cuts";
    gStyle->SetOptStat(0);
    const auto hist = [bd](const char* name){return (TH1D*)bd->Get(name);};

    TH1D *s = hist("MVA_BDT_S"), *b = hist("MVA_BDT_B"), *ts = hist("MVA_BDT_Train_S"), *tb = hist("MVA_BDT_Train_B");
    if (s && b && ts && tb) DrawResponse(c, s, b, ts, tb, tdir);
    TH1D *rej = hist("MVA_BDT_rejBvsS"), *trej = hist("MVA_BDT_trainingRejBvsS");
    if (rej) DrawTmvaRoc(c, rej, trej, tdir);
    TH1D *es = hist("MVA_BDT_effS"), *eb = hist("MVA_BDT_effB");
    if (es && eb) DrawCutEfficiencies(c, es, eb, sample, tdir);
    if (es && eb && s && b) DrawClassifierEfficiencies(c, es, eb, s->GetEntries(), b->GetEntries(), sample, tdir);
    DrawCorrelations(c, f, tdir);
    DrawInputVariables(c, f, tdir);
}
}

void F10_BDTCuts(const char* tmvaFile = "resultTMVAtraining_SigBkg.root"){
    const std::string dir = "plots/10_BDTcuts";
    gSystem->mkdir(dir.c_str(), true);
    gStyle->SetOptStat(0);
    TCanvas c("cBdtCuts", "", 900, 650);
    c.SetRightMargin(0.04);
    DrawBdtCuts(c, dir);
    DrawTmva(c, tmvaFile, dir);
    printf(">>> F10_BDTCuts: plots/10_BDTcuts (1_P_vs_BDTcut, 2_signalEff_vs_bkgEff, 3_cut_metrics, 4_FOM_vs_BDTcut, bdt_cut_table.csv) and plots/10_BDTcuts/TMVA\n");
}
