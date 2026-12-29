#include <TCanvas.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TH1F.h>
#include "FitCore.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <sstream>
#include <string>
#include <vector>

// Block scan comparison: one pdf per quantity vs number of blocks, from <n>block/.../scan_stats.csv
// Usage (outside a run folder): root -l -b -q 'PlotBlockScan.cpp("build/root/<name>_<total>m/25GeV", "8_megaCutTube")'
// Output: <scan folder>/block_scan_plots/<folder>/, old pdfs there are removed
namespace {
struct ScanRow {
    int nBlocks = 0;
    double neutrons = 0, pTrue = 0, nCETrue = 0, sAll = 0, bAll = 0, s = 0, b = 0, meanA = 0, pMix = 0, eMix = 0, pAll = 0, eAll = 0, pCE = NAN, eCE = NAN;
};
std::string CutText(const std::string& folder){
    if (folder == "1_noCuts") return "no cuts";
    if (folder == "2_KECUT80") return "KE above 80% of the beam KE";
    if (folder == "3_nPlanesUsedEven") return "planes in the fit even";
    if (folder == "4_Theta0_1") return "theta 0 to 1 degree";
    if (folder == "5_avgTrackerHitsPerPlane1") return "average 1 hit per plane";
    return "KE above 80% of the beam KE, planes in the fit even, theta 0 to 1 degree, average 1 hit per plane";
}

std::vector<std::string> SplitCsv(const std::string& line){
    std::vector<std::string> f; std::stringstream ss(line); std::string w;
    while (std::getline(ss, w, ',')) f.push_back(w);
    return f;
}

// the y span of the points with their errors, widened to the finite ones
void Span(const std::vector<double>& y, const std::vector<double>& ey, double& lo, double& hi){
    for (size_t i = 0; i < y.size(); i++) for (const double v : {y[i] - ey[i], y[i] + ey[i]}) if (std::isfinite(v)){lo = std::min(lo, v); hi = std::max(hi, v);}
}

bool ReadRow(const std::string& path, ScanRow& r){
    std::ifstream in(path);
    std::string head, line;
    if (!in || !std::getline(in, head) || !std::getline(in, line)) return false;
    std::vector<double> v;
    for (const std::string& f : SplitCsv(line)) v.push_back(std::stod(f));
    if (v.size() < 15) return false;
    r.nBlocks = (int)std::lround(v[0]); r.neutrons = v[1]; r.pTrue = v[2]; r.nCETrue = v[3]; r.sAll = v[4]; r.bAll = v[5]; r.s = v[6]; r.b = v[7]; r.meanA = v[8];
    r.pMix = v[10]; r.eMix = v[11]; r.pAll = v[13]; r.eAll = v[14]; // v[9] and v[12] are the fit sizes nFitCEMix and nFitAll, not plotted
    if (v.size() >= 18){r.pCE = v[16]; r.eCE = v[17];} // nFitCE, pCE, errCE: scan_stats.csv of F9_PlotReconNew.cpp from the CE columns on
    return true;
}
double Binom(double k, double n){return n > 0 ? std::sqrt(std::max(0.0, (k / n) * (1.0 - k / n) / n)) : 0.0;}
struct Curve {
    const char* label; int color; int marker;
    std::vector<double> x, y, ey;
};

void Draw(const std::string& dir, int number, const char* name, const char* title, const char* yTitle, const std::string& cuts, const std::vector<Curve>& curves, double refLine, int nMax, double yLo = NAN, double yHi = NAN){ // yLo, yHi: a fixed y axis range, so two plots can share one
    TCanvas c("cBlockScan", "", 900, 650);
    c.SetLeftMargin(0.13); c.SetRightMargin(0.04); c.SetTopMargin(0.14);
    double lo = 1e300, hi = -1e300;
    for (const Curve& k : curves) for (size_t i = 0; i < k.y.size(); i++){
        if (!std::isfinite(k.y[i])) continue;
        lo = std::min(lo, k.y[i] - k.ey[i]); hi = std::max(hi, k.y[i] + k.ey[i]);
    }
    if (refLine == refLine){lo = std::min(lo, refLine); hi = std::max(hi, refLine);}
    if (!(hi > lo)){lo -= 0.5; hi += 0.5;}
    const double pad = 0.12 * (hi - lo);
    TH1F frame("frameBlockScan", "", 1, 0.5, nMax + 0.5);
    frame.SetMinimum(yLo == yLo ? yLo : lo - pad); frame.SetMaximum(yHi == yHi ? yHi : hi + 2.0 * pad);
    frame.SetStats(0);
    frame.SetTitle(Form(";Number of blocks;%s", yTitle));
    frame.GetXaxis()->SetNdivisions(nMax, "N");
    frame.Draw("axis");
    // "axis" draw option paints no title, so it is written by hand
    TLatex text; text.SetNDC(); text.SetTextFont(42);
    text.SetTextSize(0.036); text.DrawLatex(0.13, 0.955, title);
    text.SetTextSize(0.026); text.DrawLatex(0.13, 0.915, Form("Selection: %s", cuts.c_str()));
    if (refLine == refLine){TLine l(0.5, refLine, nMax + 0.5, refLine); l.SetLineStyle(2); l.SetLineColor(kGray + 2); l.DrawClone();}
    TLegend leg(0.50, 0.74, 0.95, 0.84);
    leg.SetBorderSize(0); leg.SetFillStyle(0);
    std::vector<TGraph*> gs;
    for (const Curve& k : curves){
        // error bars only where the curve has an error, points only, no connecting line
        const bool hasErr = std::any_of(k.ey.begin(), k.ey.end(), [](double e){return e > 0;});
        TGraph* g = hasErr ? new TGraphErrors((int)k.x.size()) : new TGraph((int)k.x.size());
        for (size_t i = 0; i < k.x.size(); i++){
            g->SetPoint((int)i, k.x[i], k.y[i]);
            if (hasErr) ((TGraphErrors*)g)->SetPointError((int)i, 0, k.ey[i]);
        }
        g->SetMarkerStyle(k.marker); g->SetMarkerColor(k.color); g->SetLineColor(k.color); g->SetMarkerSize(1.0);
        g->Draw("P same");
        leg.AddEntry(g, k.label, hasErr ? "ep" : "p");
        gs.push_back(g);
    }
    if (refLine == refLine) leg.AddEntry((TObject*)nullptr, Form("dashed line, true P = %.2f", refLine), "");
    if (curves.size() > 1 || refLine == refLine) leg.Draw();
    c.SaveAs(Form("%s/%d_%s.pdf", dir.c_str(), number, name));
    for (TGraph* g : gs) delete g;
}

typedef std::function<double(const ScanRow&)> RowValue;

// one curve of the per-run values, y and its error come from the two functions
Curve MakeCurve(const std::vector<ScanRow>& rows, const char* label, int color, int marker, const RowValue& y, const RowValue& ey){
    Curve k; k.label = label; k.color = color; k.marker = marker;
    for (const ScanRow& r : rows){k.x.push_back(r.nBlocks); k.y.push_back(y(r)); k.ey.push_back(ey(r));}
    return k;
}

std::vector<ScanRow> ReadScan(const std::string& base, const std::string& fold){
    std::vector<ScanRow> rows;
    for (int n = 1; n <= 40; n++){
        ScanRow r;
        // either <n>block/<folder>/ or <n>block/6_ReconNew_1/<folder>/
        if (ReadRow(Form("%s/%dblock/%s/scan_stats.csv", base.c_str(), n, fold.c_str()), r) ||
            ReadRow(Form("%s/%dblock/6_ReconNew_1/%s/scan_stats.csv", base.c_str(), n, fold.c_str()), r)) rows.push_back(r);
    }
    return rows;
}

// the numbers of the pdfs can shift between versions, so the old pdfs go first
void RemovePdfs(const std::string& dir){
    void* d = gSystem->OpenDirectory(dir.c_str());
    if (!d) return;
    while (const char* e = gSystem->GetDirEntry(d)){
        const std::string f = e;
        if (f.size() > 4 && f.compare(f.size() - 4, 4, ".pdf") == 0) gSystem->Unlink((dir + "/" + f).c_str());
    }
    gSystem->FreeDirectory(d);
}

// CE only fit: pCE columns, else block_scan_plots/ce_only_from_pdf.csv
Curve CeCurve(const std::vector<ScanRow>& rows, const std::string& base, const std::string& fold){
    Curve ceCurve; ceCurve.label = "CE recon protons"; ceCurve.color = CbCE(); ceCurve.marker = 22;
    std::ifstream in(base + "/block_scan_plots/ce_only_from_pdf.csv");
    std::string line;
    std::getline(in, line);
    while (std::getline(in, line)){
        const std::vector<std::string> f = SplitCsv(line);
        if (f.size() < 5 || f[0] != fold) continue;
        ceCurve.x.push_back(std::stod(f[1])); ceCurve.y.push_back(std::stod(f[3])); ceCurve.ey.push_back(std::stod(f[4]));
    }
    if (ceCurve.x.empty()) for (const ScanRow& r : rows) if (std::isfinite(r.pCE)){ceCurve.x.push_back(r.nBlocks); ceCurve.y.push_back(r.pCE); ceCurve.ey.push_back(r.eCE);}
    return ceCurve;
}

// the polarization pages, one per recon sample
void DrawPolarization(const std::string& out, int& number, const std::vector<ScanRow>& rows, const Curve& ceCurve, const std::string& cuts, int nMax){
    const Curve mix = MakeCurve(rows, "CE + CE mix recon", CbProton(), 21, [](const ScanRow& r){return r.pMix;}, [](const ScanRow& r){return r.eMix;});
    const Curve all = MakeCurve(rows, "all recon particles", CbAll(), 20, [](const ScanRow& r){return r.pAll;}, [](const ScanRow& r){return r.eAll;});
    // P plots share one y range covering samples, errors and true P
    const double pTrue = rows.front().pTrue;
    double pLo = pTrue, pHi = pTrue;
    for (const Curve* k : {&mix, &all, &ceCurve}) Span(k->y, k->ey, pLo, pHi);
    const double pPad = 0.12 * (pHi - pLo);
    const auto drawP = [&](const char* name, const char* title, const Curve& curve){Draw(out, ++number, name, title, "Fitted polarization P", cuts, {curve}, pTrue, nMax, pLo - pPad, pHi + 2.0 * pPad);};
    drawP("polarization_CE_mix", "Fitted polarization vs. number of blocks, CE + CE mix recon", mix);
    drawP("polarization_all_recon", "Fitted polarization vs. number of blocks, all recon particles", all);
    if (!ceCurve.x.empty()) drawP("polarization_CE", "Fitted polarization vs. number of blocks, CE recon protons at the actual CE angle", ceCurve);
}

// the counting pages, one curve each, no fit
void DrawCounts(const std::string& out, int& number, const std::vector<ScanRow>& rows, const std::string& cuts, int nMax){
    const auto zero = [](const ScanRow&){return 0.0;};
    const auto page = [&](const char* name, const char* title, const char* yTitle, const std::string& cutText, const char* label, int color, const RowValue& y, const RowValue& ey){
        Draw(out, ++number, name, title, yTitle, cutText, {MakeCurve(rows, label, color, 20, y, ey)}, NAN, nMax);
    };
    // FOM = signal in cuts / neutrons x mean(A_eff)^2
    page("FOM", "Figure of merit vs. number of blocks", "FOM = (S / N_{neutrons}) #times <A_{eff}>^{2}", cuts,
        "signal in the cuts", CbCE(), [](const ScanRow& r){return r.s / r.neutrons * r.meanA * r.meanA;}, [](const ScanRow& r){return std::sqrt(r.s) / r.neutrons * r.meanA * r.meanA;});
    page("CE_over_neutrons", "CE yield per incident neutron vs. number of blocks", "N_{CE} / N_{neutrons}", "none (every CE in the carbon blocks)",
        "every CE in the carbon blocks", CbCE(), [](const ScanRow& r){return r.nCETrue / r.neutrons;}, zero);
    page("CErecon_in_cuts_over_neutrons", "Reconstructed CE yield per incident neutron vs. number of blocks", "N_{CE recon, in the cuts} / N_{neutrons}", cuts,
        "CE + CE mix recon events in the cuts", CbProton(), [](const ScanRow& r){return r.s / r.neutrons;}, [](const ScanRow& r){return std::sqrt(r.s) / r.neutrons;});
    page("purity", "Signal purity vs. number of blocks", "Purity = S / (S + B)", cuts,
        "signal in the cuts", CbCE(), [](const ScanRow& r){return r.s / (r.s + r.b);}, [](const ScanRow& r){return Binom(r.s, r.s + r.b);});
    page("contamination", "Background contamination vs. number of blocks", "Contamination = B / (S + B)", cuts,
        "non-CE events in the cuts", CbAll(), [](const ScanRow& r){return r.b / (r.s + r.b);}, [](const ScanRow& r){return Binom(r.b, r.s + r.b);});
    page("signal_efficiency", "Signal efficiency vs. number of blocks", "Signal efficiency = S / S_{all}", cuts,
        "CE + CE mix recon events", CbCE(), [](const ScanRow& r){return r.s / r.sAll;}, [](const ScanRow& r){return Binom(r.s, r.sAll);});
    page("signal_significance", "Signal significance vs. number of blocks", "Signal significance = S / #sqrt{S + B}", cuts,
        "signal in the cuts", CbCE(), [](const ScanRow& r){return r.s / std::sqrt(r.s + r.b);}, zero);
    page("background_efficiency", "Background efficiency vs. number of blocks", "Background efficiency = B / B_{all}", cuts,
        "non-CE events", CbAll(), [](const ScanRow& r){return r.b / r.bAll;}, [](const ScanRow& r){return Binom(r.b, r.bAll);});
    page("background_rejection", "Background rejection vs. number of blocks", "Background rejection = 1 - B / B_{all}", cuts,
        "non-CE events", CbAll(), [](const ScanRow& r){return 1.0 - r.b / r.bAll;}, [](const ScanRow& r){return Binom(r.b, r.bAll);});
}
}

void PlotBlockScan(const char* scanDir = "25GeV", const char* folder = "8_megaCutTube"){
    const std::string base = scanDir, fold = folder;
    const std::vector<ScanRow> rows = ReadScan(base, fold);
    if (rows.empty()){Error("PlotBlockScan", "no %s/<n>block/%s/scan_stats.csv", base.c_str(), fold.c_str()); return;}
    const std::string out = base + "/block_scan_plots/" + fold, cuts = CutText(fold);
    gSystem->mkdir(out.c_str(), true);
    RemovePdfs(out);
    gStyle->SetOptStat(0);
    int nMax = 0;
    for (const ScanRow& r : rows) nMax = std::max(nMax, r.nBlocks);
    int number = 0;
    DrawPolarization(out, number, rows, CeCurve(rows, base, fold), cuts, nMax);
    DrawCounts(out, number, rows, cuts, nMax);
    printf(">>> PlotBlockScan: %d plots in %s (%zu runs)\n", number, out.c_str(), rows.size());
}
