#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TPaveText.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "FitCore.h"
#include "CutFiles.h"
#include "TreeColumns.h"

// plots/5_fomCalc: FOM and CE purity per 0.05 deg theta bin, from AnglesRaw (cut_angles_all.root)
// FOM = N_CE / TotalNeutrons * A_y^2; N_CE = evClass 0, 1; N_part = evClass 0 to 2

static constexpr double kBinW = 0.05, kThetaMax = 15.0; // deg

struct ThetaCounts {std::vector<double> ce, part;};
struct FomSet {const char* dir; const char* axis; const char* name;};

// one MT pass, per slot bins; counts[0] true position, [1] block; returns tree rows
static Long64_t CountThetaBins(TTree* t, int nBins, std::array<ThetaCounts, 2>& counts){
    ROOT::RDataFrame df0(*t);
    ROOT::RDF::RNode df = df0.Define("thTrue", "thetaRelN*180/TMath::Pi()").Define("thBlock", "thetaRelND*180/TMath::Pi()").Define("cls", "(int)evClass");
    std::vector<std::array<ThetaCounts, 2>> slotCounts(df0.GetNSlots()); // [slot][set]
    for (auto& sc : slotCounts) for (auto& cn : sc){cn.ce.assign(nBins, 0.0); cn.part.assign(nBins, 0.0);}
    auto nRowsRes = df0.Count(); // booked with the ForeachSlot below: the same pass counts the rows
    df.ForeachSlot([&](unsigned slot, double thTrue, double thBlock, int cls){
        if (cls < 0 || cls > 2) return;
        const double th2[2] = {thTrue, thBlock};
        for (int k = 0; k < 2; k++){
            if (!std::isfinite(th2[k]) || th2[k] < 0) continue;
            const int b = (int)(th2[k] / kBinW);
            if (b >= nBins) continue;
            slotCounts[slot][k].part[b]++;
            if (cls <= 1) slotCounts[slot][k].ce[b]++;
        }
    }, {"thTrue", "thBlock", "cls"});
    const Long64_t nRows = (Long64_t)*nRowsRes;
    // the slots added (exact: whole numbers)
    for (int k = 0; k < 2; k++){
        counts[k].ce.assign(nBins, 0.0); counts[k].part.assign(nBins, 0.0);
        for (const auto& sc : slotCounts) for (int b = 0; b < nBins; b++){counts[k].ce[b] += sc[k].ce[b]; counts[k].part[b] += sc[k].part[b];}
    }
    return nRows;
}

static void WriteBinsTable(const std::string& path, const ThetaCounts& n, double nNeutrons, double apScale){
    FILE* out = fopen(path.c_str(), "w");
    if (!out) return;
    fprintf(out, "theta_lo,theta_hi,N_CE,N_nonCE,N_particles,A_y,N_CE_over_neutrons,FOM\n");
    for (size_t b = 0; b < n.ce.size(); b++){
        const double ay = AEffOfTheta((b + 0.5) * kBinW, apScale);
        fprintf(out, "%g,%g,%.0f,%.0f,%.0f,%.8g,%.8g,%.8g\n", b * kBinW, (b + 1) * kBinW, n.ce[b], n.part[b] - n.ce[b], n.part[b], ay, n.ce[b] / nNeutrons, n.ce[b] / nNeutrons * ay * ay);
    }
    fclose(out);
}

// the plots of one position set, returns how many were saved
static int PlotFomSet(TCanvas& c, const FomSet& set, const ThetaCounts& counts, double nNeutrons, double apScale){
    const std::vector<double>& nCE = counts.ce, &nPart = counts.part;
    const int nBins = (int)nCE.size();
    double totCE = 0, totPart = 0;
    for (int b = 0; b < nBins; b++){totCE += nCE[b]; totPart += nPart[b];}
    const double nonCEAll = totPart - totCE;
    int made = 0;

    const std::string dir = std::string("plots/5_fomCalc/") + set.dir + "/1_noCuts";
    gSystem->mkdir(dir.c_str(), true);
    const std::string xTitle = set.axis;
    const std::string note = std::string("no cuts, N_{CE} = CE recon protons, ") + set.name;
    auto ay = [&](int b){return AEffOfTheta((b + 0.5) * kBinW, apScale);};

    WriteBinsTable(dir + "/bins.csv", counts, nNeutrons, apScale); // the table behind the plots

    // round markers (size 0.6) joined by a width 1 line in one color, x from 0 to kThetaMax
    auto save = [&](TGraph& g, const std::string& file, const std::string& title, const std::string& yTitle, int color, double finalValue = NAN){
        if (g.GetN() < 2) return;
        const std::string path = dir + "/" + file;
        c.Clear();
        g.SetTitle(PlotTitle(path, title + ";" + xTitle + " (deg);" + yTitle).c_str());
        g.SetMarkerStyle(20); g.SetMarkerSize(0.6); g.SetLineWidth(1); g.SetLineColor(color); g.SetMarkerColor(color);
        g.Draw("APL");
        g.GetXaxis()->SetLimits(0, kThetaMax);
        TPaveText pave(0.81, 0.78, 0.99, 0.88, "NDC"); // right margin: the integral up to the last bin
        if (std::isfinite(finalValue)){
            pave.SetFillColor(0); pave.SetBorderSize(0); pave.SetTextAlign(12); pave.SetTextSize(0.028);
            pave.AddText("final value");
            pave.AddText(Form("%.4g", finalValue));
            pave.Draw();
        }
        c.SaveAs(path.c_str());
        made++;
    };

    TGraph gPct, gFom, gInt;
    double integral = 0;
    for (int b = 0; b < nBins; b++){
        const double th = (b + 0.5) * kBinW, share = 100.0 * nCE[b] / nNeutrons;
        gPct.SetPoint(gPct.GetN(), th, share);
        gFom.SetPoint(gFom.GetN(), th, ay(b) * ay(b) * share);
        integral += nCE[b] / nNeutrons * ay(b) * ay(b) * kBinW;
        gInt.SetPoint(gInt.GetN(), (b + 1) * kBinW, integral);
    }
    save(gPct, "3_ce_percent_of_neutrons_per_bin.pdf", "100 #times N_{CE} / N_{neutrons} per #theta bin (0.05 deg), " + note, "100 #times N_{CE} / N_{neutrons} (%)", CbAll());
    save(gFom, "4_FOM_per_bin.pdf", "100 #times N_{CE} / N_{neutrons} #times A_{y}^{2}(#theta) per #theta bin (0.05 deg), " + note, "A_{y}^{2} #times 100 #times N_{CE} / N_{neutrons} (%)", CbAll());
    // running integral up to each bin: sum of N_CE / N_neutrons * A_y^2 * delta theta
    save(gInt, "5_FOM_cumulative.pdf", "#Sigma N_{CE} / N_{neutrons} #times A_{y}^{2}(#theta) #times #Delta#theta up to #theta (#Delta#theta = 0.05 deg), " + note, "#Sigma N_{CE} / N_{neutrons} #times A_{y}^{2} #times #Delta#theta", CbAll(), integral);

    // purity and contamination of the recon particles, in percent
    for (const bool contamination : {false, true}){
        TGraph g;
        for (int b = 0; b < nBins; b++){
            if (nPart[b] <= 0) continue;
            g.SetPoint(g.GetN(), (b + 0.5) * kBinW, 100.0 * (contamination ? nPart[b] - nCE[b] : nCE[b]) / nPart[b]);
        }
        const std::string num = contamination ? "N_{non-CE,recon}" : "N_{CE,recon}";
        save(g, contamination ? "7_contamination_particle_percent_per_bin.pdf" : "6_purity_particle_percent_per_bin.pdf",
             std::string(contamination ? "Contamination, " : "Purity, ") + "all recon particles: 100 #times " + num + " / N_{recon,particle} per #theta bin (0.05 deg), " + note,
             "100 #times " + num + " / N_{recon,particle} (%)", CbCE());
    }

    // 11, 13 and 15: ratios per theta bin (the bin is the cut), against the whole theta range
    struct Ratio {const char* file; int number; const char* label; double (*f)(double ce, double part, double nonCEAll);};
    const Ratio ratios[3] = {
        {"background_in_over_out_particle", 11, "N_{nonCE,recon,particle,in bin} / N_{nonCE,recon,particle,out of bin}", [](double ce, double pa, double all){const double out = all - (pa - ce); return out > 0 ? (pa - ce) / out : NAN;}},
        {"background_efficiency_particle", 13, "N_{nonCE,recon,particle,in bin} / N_{nonCE,recon,particle,all bins}", [](double ce, double pa, double all){return all > 0 ? (pa - ce) / all : NAN;}},
        {"signal_significance_particle", 15, "N_{CE,recon,in bin} / sqrt(N_{nonCE,recon,particle,in bin})", [](double ce, double pa, double){return pa - ce > 0 ? ce / std::sqrt(pa - ce) : NAN;}}};
    for (const Ratio& r : ratios){
        TGraph g;
        for (int b = 0; b < nBins; b++){const double v = r.f(nCE[b], nPart[b], nonCEAll); if (std::isfinite(v)) g.SetPoint(g.GetN(), (b + 0.5) * kBinW, v);}
        std::string quantity = r.file;
        for (char& ch : quantity) if (ch == '_') ch = ' ';
        save(g, std::to_string(r.number) + "_" + r.file + "_per_bin.pdf", quantity + ": " + r.label + " per #theta bin (0.05 deg), " + note, r.label, CbAll());
    }
    return made;
}

void F5_FomCalc(){
    FastJit();
    ROOT::EnableImplicitMT(NThreads());
    gStyle->SetOptStat(0);

    TTree* t = OpenCut("cuts/cut_angles_all.root", kAngleTree); // the event columns are on its rows
    if (!t){Error("F5_FomCalc", "no AnglesRaw in cuts/cut_angles_all.root (run ReconAngleAll.cpp)"); return;}

    const auto settings = ReadSettings();
    const double nNeutrons = settings.at("TotalNeutrons"), apScale = settings.at("APScale");
    const int nBins = (int)std::lround(kThetaMax / kBinW);

    std::array<ThetaCounts, 2> counts;
    const Long64_t nRows = CountThetaBins(t, nBins, counts);
    const FomSet sets[2] = {{"1_reconTheta_estneu", "RECONTHETA_ESTNEU", "true position"}, {"2_reconBlockTheta_estneu", "RECONTHETABL_ESTNEU", "block position"}};

    TCanvas c("c", "", 1200, 900);
    c.SetLeftMargin(0.14); c.SetRightMargin(0.2);
    int made = 0;
    for (int k = 0; k < 2; k++) made += PlotFomSet(c, sets[k], counts[k], nNeutrons, apScale);
    printf(">>> F5_FomCalc: %d plots in plots/5_fomCalc (%lld recon rows)\n", made, nRows);
}
