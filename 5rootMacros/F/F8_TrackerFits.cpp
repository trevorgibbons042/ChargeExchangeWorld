#include <TCanvas.h>
#include <TChain.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <vector>

#include "FitCore.h"
#include "TreeColumns.h"
#include "CutFiles.h"

// 8_trackerfits: how well seed and extend (SeedExtend.h) rebuilds the tracks of each event
// Reads the Events tree of cuts/cut_events.root (ReconAngleAll.cpp), not the sim output
// pure = one track ID, mixed = 2+; missing = true track (2+ hits) in no recon track

// the tally of every event as the plots use it, one entry per event unless noted
struct Tally {
    long long nTrueTracks = 0; // the true tracks with 2 or more tracker hits, over all events
    std::vector<int> nPure, nPureCE, nMixedCE, nMixedNoCE, nMissing, nMissingCE, nTrue, nTrueCE; // per event, as the Events columns nPureEv ... nTrueCEEv
    std::vector<int> lastPlane, lastPlaneCE, lastPlaneMix; // per true track with 2+ hits: last (highest z) tracker, 1 = first; all, CE and CE mix events
    long long nEvLast = 0, nEvLastCE = 0, nEvLastMix = 0; // events with at least 1 track in lastPlane, lastPlaneCE, lastPlaneMix
    std::vector<int> chainLen, maxHitLast, maxHit, evClass; // per event: clean chain, last tracker and hits of the longest track; trkClassEv 0 none, 1 CE, 2 CE mix
    std::vector<std::vector<int>> nHit; // per plane some event hits, the front face tracker hits of each event
    std::vector<long> planes; // z (um) of those planes, in z order
};

// per thread tallies, summed (order does not matter); trueKind 0 not CE, 1 CE not pure, 2 CE pure
static void ReadLastTrackers(TTree* ev, Tally& tal){
    struct LastTally {std::vector<int> all, ce, mix; long long nEv = 0, nEvCE = 0, nEvMix = 0;};
    ROOT::RDataFrame dfEv(*ev);
    std::vector<LastTally> tally(dfEv.GetNSlots());
    dfEv.ForeachSlot([&](unsigned slot, const ROOT::RVec<int>& trueLast, const ROOT::RVec<int>& trueKind){
        LastTally& t = tally[slot];
        bool anyCE = false, anyMix = false;
        for (size_t k = 0; k < trueLast.size(); k++){
            t.all.push_back(trueLast[k]);
            if (trueKind[k] >= 1){t.mix.push_back(trueLast[k]); anyMix = true;}
            if (trueKind[k] == 2){t.ce.push_back(trueLast[k]); anyCE = true;}
        }
        if (!trueLast.empty()){t.nEv++; if (anyCE) t.nEvCE++; if (anyMix) t.nEvMix++;} // mix = CE + CE mix, so nEvLastMix >= nEvLastCE
    }, {"trueLastPlane", "trueKind"});
    for (const LastTally& t : tally){
        tal.lastPlane.insert(tal.lastPlane.end(), t.all.begin(), t.all.end()); tal.lastPlaneCE.insert(tal.lastPlaneCE.end(), t.ce.begin(), t.ce.end()); tal.lastPlaneMix.insert(tal.lastPlaneMix.end(), t.mix.begin(), t.mix.end());
        tal.nEvLast += t.nEv; tal.nEvLastCE += t.nEvCE; tal.nEvLastMix += t.nEvMix;
    }
}

// chainLen is recomputed from plane hits; planes (z in um) are renumbered to those some event hits
static Tally ReadTally(TTree* ev, const std::vector<long>& planeAll){
    Tally tal;
    const size_t nAll = planeAll.size();
    std::vector<std::vector<int>> nHitAll(nAll); // per plane of the run (nHitPlane<i>)
    std::vector<std::string> names = {"trkClassEv", "nPureEv", "nPureCEEv", "nMixedCEEv", "nMixedNoCEEv", "nMissingEv", "nMissingCEEv", "nTrueEv", "nTrueCEEv", "maxHitEv", "maxHitLastEv"};
    for (size_t p = 0; p < nAll; p++) names.push_back(Form("nHitPlane%zu", p));
    const auto cols = ColumnsUnordered(ev, names);
    const auto asInts = [](const std::vector<double>& v){std::vector<int> r(v.size()); for (size_t i = 0; i < v.size(); i++) r[i] = (int)std::lround(v[i]); return r;};
    tal.evClass = asInts(cols[0]); tal.nPure = asInts(cols[1]); tal.nPureCE = asInts(cols[2]); tal.nMixedCE = asInts(cols[3]); tal.nMixedNoCE = asInts(cols[4]); tal.nMissing = asInts(cols[5]); tal.nMissingCE = asInts(cols[6]);
    tal.nTrue = asInts(cols[7]); tal.nTrueCE = asInts(cols[8]); tal.maxHit = asInts(cols[9]); tal.maxHitLast = asInts(cols[10]); tal.chainLen.assign(cols[0].size(), 0);
    for (size_t p = 0; p < nAll; p++) nHitAll[p] = asInts(cols[11 + p]);
    for (int t : tal.nTrue) tal.nTrueTracks += t;
    ReadLastTrackers(ev, tal);

    // planes some event hits, in z order (1 = first)
    std::vector<int> planeNo(nAll + 1, 0); // planeNo[old number] = the new number, 0 for a plane no event hits
    for (size_t p = 0; p < nAll; p++) if (std::any_of(nHitAll[p].begin(), nHitAll[p].end(), [](int n){return n > 0;})){
        tal.planes.push_back(planeAll[p]); planeNo[p + 1] = (int)tal.planes.size(); tal.nHit.push_back(std::move(nHitAll[p]));
    }
    for (auto* v : {&tal.lastPlane, &tal.lastPlaneCE, &tal.lastPlaneMix, &tal.maxHitLast}) for (int& n : *v) if (n > 0) n = planeNo[n];
    for (size_t e = 0; e < tal.chainLen.size(); e++){ // the longest run of the planes some event hits in a row with exactly 1 charged hit
        int run = 0, best = 0;
        for (size_t p = 0; p < tal.planes.size(); p++){run = tal.nHit[p][e] == 1 ? run + 1 : 0; best = std::max(best, run);}
        tal.chainLen[e] = best;
    }
    return tal;
}

static int MaxOf(const std::vector<int>& v){return *std::max_element(v.begin(), v.end());}

// all green, CE vermillion, CE mix blue, the colours of F9_PlotReconNew.cpp (ClassColor)
static void SetClassStyle(TH1D* h, int color){h->SetLineColor(color); h->SetLineWidth(2);}

static void SavePlot(TCanvas& canvas, TH1* h, const std::string& path, std::set<std::string>& numberFiles){
    canvas.Update();
    WritePlotNumbers(h, path, numberFiles);
    canvas.SaveAs(path.c_str());
}

// 1_ to 4_: per kind of track, the events against the number of tracks of the kind in them
static void PlotTrackKinds(TCanvas& canvas, const Tally& tal, std::set<std::string>& numberFiles){
    // colors as F9 (ClassColor): all/no CE green, CE vermillion, CE mix blue
    struct Kind {const char* file; const char* what; const char* label1; const std::vector<int>* v1; int col1; const char* label2; const std::vector<int>* v2; int col2; const char* xlab;};
    const Kind kinds[4] = {
        {"1_pure_tracks",    "Pure reconstructed tracks (all hits one track ID)", "all", &tal.nPure, CbAll(), "CE particles", &tal.nPureCE, CbCE(), "Reconstructed tracks per event"},
        {"2_mixed_tracks",   "Mixed reconstructed tracks (hits of 2+ track IDs)", "no CE hit", &tal.nMixedNoCE, CbAll(), "CE particles, in mixed tracks only", &tal.nMixedCE, CbProton(), "Reconstructed tracks per event"},
        {"3_missing_tracks", "Missing tracks (2+ hits, no hit in any reconstructed track)", "all", &tal.nMissing, CbAll(), "CE", &tal.nMissingCE, CbCE(), "Missing tracks per event (true, not reconstructed)"},
        {"4_reconstructable_tracks", "Reconstructable tracks (true tracks with 2+ hits)", "all particles", &tal.nTrue, CbAll(), "CE particles", &tal.nTrueCE, CbCE(), "Reconstructable tracks per event"},
    };
    // the four plots share both axes
    int top = 1;
    for (const Kind& k : kinds) top = std::max({top, MaxOf(*k.v1), MaxOf(*k.v2)});
    auto fill = [&](const char* name, const std::vector<int>& v){
        TH1D* h = new TH1D(name, "", top, 0.5, top + 0.5); // events with no track of the kind are not drawn: their bin would be the whole sample
        for (int n : v) if (n >= 1) h->Fill(n);
        return h;
    };
    std::vector<TH1D*> h1, h2;
    double tallest = 1.0;
    for (const Kind& k : kinds){
        h1.push_back(fill(Form("h1_%s", k.file), *k.v1)); h2.push_back(fill(Form("h2_%s", k.file), *k.v2));
        tallest = std::max({tallest, h1.back()->GetMaximum(), h2.back()->GetMaximum()});
    }
    canvas.SetLogy(1);
    for (size_t i = 0; i < 4; i++){
        const Kind& k = kinds[i];
        TH1D *a = h1[i], *b = h2[i];
        const long long n1 = std::accumulate(k.v1->begin(), k.v1->end(), 0LL), n2 = std::accumulate(k.v2->begin(), k.v2->end(), 0LL); // tracks over all events
        SetClassStyle(a, k.col1); SetClassStyle(b, k.col2);
        const std::string path = std::string("plots/8_trackerfits/") + k.file + ".pdf";
        a->SetTitle(PlotTitle(path, Form("%s per event, %lld true tracks with 2+ hits in %lld events, no cuts;%s;Events", k.what, tal.nTrueTracks, tal.nEvLast, k.xlab)).c_str());
        a->SetMinimum(0.5); a->SetMaximum(3.0 * tallest);
        canvas.cd();
        a->Draw("hist"); b->Draw("hist same");
        TLegend lg(0.55, 0.74, 0.88, 0.88);
        lg.SetBorderSize(0); lg.SetFillStyle(0);
        lg.AddEntry(a, Form("%s: %lld tracks, %.0f events", k.label1, n1, a->GetEntries()), "l");
        lg.AddEntry(b, Form("%s: %lld tracks, %.0f events", k.label2, n2, b->GetEntries()), "l");
        lg.Draw();
        SavePlot(canvas, a, path, numberFiles);
    }
}

// 1_indivtrackers: CE child hits per plane, only events with n >= 1; same axes on all planes
static void PlotIndivTrackers(TCanvas& canvas, const Tally& tal, std::set<std::string>& numberFiles){
    const std::vector<std::vector<int>>& nHit = tal.nHit;
    const size_t nPl = tal.planes.size();
    gSystem->mkdir("plots/8_trackerfits/1_indivtrackers", true);
    int topHits = 1;
    for (size_t p = 0; p < nPl; p++) topHits = std::max(topHits, MaxOf(nHit[p]));
    std::vector<TH1D*> hAll, hCE, hMix; // hits on the plane per event: all, all CE, CE mixed with other hits
    double tallestHits = 1.0;
    for (size_t p = 0; p < nPl; p++){
        hAll.push_back(new TH1D(Form("hitAll_%zu", p), "", topHits, 0.5, topHits + 0.5));
        hCE.push_back(new TH1D(Form("hitCE_%zu", p), "", topHits, 0.5, topHits + 0.5));
        hMix.push_back(new TH1D(Form("hitMix_%zu", p), "", topHits, 0.5, topHits + 0.5));
        for (size_t e = 0; e < nHit[p].size(); e++){
            const int n = nHit[p][e];
            if (n >= 1) hAll.back()->Fill(n);
            if (n >= 1 && tal.evClass[e] == 1) hCE.back()->Fill(n);
            if (n >= 1 && tal.evClass[e] >= 1) hMix.back()->Fill(n); // CE + CE mix, every event with a CE particle
        }
        tallestHits = std::max(tallestHits, hAll.back()->GetMaximum());
    }
    for (size_t p = 0; p < nPl; p++){
        const double zMm = tal.planes[p] / 1000.0;
        TH1D *a = hAll[p], *b = hCE[p], *m = hMix[p];
        const long long n1 = std::accumulate(nHit[p].begin(), nHit[p].end(), 0LL); // hits over all events
        SetClassStyle(a, CbAll()); SetClassStyle(b, CbCE()); SetClassStyle(m, CbProton());
        const std::string path = Form("plots/8_trackerfits/1_indivtrackers/%zu_tracker_z%ldmm.pdf", p + 1, std::lround(zMm));
        const long long nOnPlane = std::count_if(nHit[p].begin(), nHit[p].end(), [](int n){return n >= 1;}); // events with a charged hit on this plane
        a->SetTitle(PlotTitle(path, Form("Charged hits on tracker %zu at z = %.1f m per event, %lld events with a hit on it, no cuts;Charged hits on the tracker per event;Events", p + 1, zMm / 1000.0, nOnPlane)).c_str());
        a->SetMinimum(0.5); a->SetMaximum(3.0 * tallestHits);
        canvas.cd();
        a->Draw("hist"); m->Draw("hist same"); b->Draw("hist same"); // CE (vermillion) drawn last, on top of CE + CE mix (blue)
        TLegend lg(0.5, 0.70, 0.88, 0.88);
        lg.SetBorderSize(0); lg.SetFillStyle(0);
        lg.AddEntry(a, Form("all charged: %lld hits, mean %.2f per event", n1, a->GetMean()), "l");
        lg.AddEntry(b, Form("CE: %.0f events", b->GetEntries()), "l");
        lg.AddEntry(m, Form("CE + CE mix: %.0f events", m->GetEntries()), "l");
        lg.Draw();
        SavePlot(canvas, a, path, numberFiles);
    }
}

// 5_, 11_: x[e] >= lo, all, CE, and CE + CE mix; titleFmt takes titleEvents as %lld
static void PlotByClass(TCanvas& canvas, const Tally& tal, const std::vector<int>& x, const std::string& name, int nBins, double lo, const std::string& path,
                        const char* titleFmt, long long titleEvents, std::set<std::string>& numberFiles){
    TH1D *a = new TH1D((name + "All").c_str(), "", nBins, lo, lo + nBins), *b = new TH1D((name + "CE").c_str(), "", nBins, lo, lo + nBins), *m = new TH1D((name + "CEMix").c_str(), "", nBins, lo, lo + nBins); // b: CE, m: CE + CE mix
    long long evAll = 0, evCE = 0, evMix = 0, trAll = 0, trCE = 0, trMix = 0; // events and true tracks with 2+ hits of each line
    for (size_t e = 0; e < x.size(); e++){
        if (tal.maxHit[e] < 2) continue; // only the events with a track of 2+ hits, the events of 6_last_tracker_of_track
        a->Fill(x[e]); evAll++; trAll += tal.nTrue[e];
        if (tal.evClass[e] == 1){b->Fill(x[e]); evCE++; trCE += tal.nTrueCE[e];}
        if (tal.evClass[e] >= 1){m->Fill(x[e]); evMix++; trMix += tal.nTrueCE[e];}
    }
    SetClassStyle(a, CbAll()); SetClassStyle(b, CbCE()); SetClassStyle(m, CbProton());
    a->SetTitle(PlotTitle(path, Form(titleFmt, titleEvents)).c_str());
    a->SetMinimum(0.5); a->SetMaximum(100.0 * std::max({a->GetMaximum(), b->GetMaximum(), m->GetMaximum()})); // 2 decades of headroom on the log y axis: the legend sits above every curve
    const double keepBottom = canvas.GetBottomMargin();
    canvas.cd();
    canvas.SetBottomMargin(0.14); a->GetXaxis()->SetTitleOffset(1.2); // the x title below the tick labels, not over them
    a->Draw("hist"); m->Draw("hist same"); b->Draw("hist same"); // CE (vermillion) drawn last, on top of CE + CE mix (blue)
    TLegend lg(0.12, 0.74, 0.55, 0.88); // inside the frame: the labels end before the right edge of the axes
    lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.026);
    lg.AddEntry(a, Form("all: %lld tracks, %lld events", trAll, evAll), "l");
    lg.AddEntry(b, Form("CE: %lld tracks, %lld events", trCE, evCE), "l");
    lg.AddEntry(m, Form("CE + CE mix: %lld tracks, %lld events", trMix, evMix), "l");
    lg.Draw();
    SavePlot(canvas, a, path, numberFiles);
    canvas.SetBottomMargin(keepBottom);
}

// 6_: last (highest z) tracker of every true track with 2+ hits, all and CE protons
static void PlotLastTracker(TCanvas& canvas, const Tally& tal, std::set<std::string>& numberFiles){
    const size_t nPl = tal.planes.size();
    TH1D *a = new TH1D("lastPlaneAll", "", (int)nPl, 0.5, nPl + 0.5), *b = new TH1D("lastPlaneCE", "", (int)nPl, 0.5, nPl + 0.5), *m = new TH1D("lastPlaneMix", "", (int)nPl, 0.5, nPl + 0.5);
    for (int n : tal.lastPlane) a->Fill(n);
    for (int n : tal.lastPlaneCE) b->Fill(n);
    for (int n : tal.lastPlaneMix) m->Fill(n);
    SetClassStyle(a, CbAll()); SetClassStyle(b, CbCE()); SetClassStyle(m, CbProton());
    const std::string path = "plots/8_trackerfits/6_last_tracker_of_track.pdf";
    a->SetTitle(PlotTitle(path, Form("Last tracker of a track per track, %lld true tracks with 2+ hits in %lld events, no cuts;Last tracker the track hit;Tracks", tal.nTrueTracks, tal.nEvLast)).c_str());
    a->SetMinimum(0.5); a->SetMaximum(40.0 * std::max({a->GetMaximum(), b->GetMaximum(), m->GetMaximum()})); // headroom for the legend over the bars
    canvas.cd();
    a->Draw("hist"); m->Draw("hist same"); b->Draw("hist same"); // CE (vermillion) drawn last, on top of CE mix (blue)
    TLegend lg(0.12, 0.74, 0.55, 0.90);
    lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.018);
    lg.AddEntry(a, Form("all recon particles: %zu tracks, %lld events", tal.lastPlane.size(), tal.nEvLast), "l");
    lg.AddEntry(b, Form("CE: %zu tracks, %lld events", tal.lastPlaneCE.size(), tal.nEvLastCE), "l");
    lg.AddEntry(m, Form("CE + CE mix: %zu tracks, %lld events", tal.lastPlaneMix.size(), tal.nEvLastMix), "l");
    lg.Draw();
    SavePlot(canvas, a, path, numberFiles);
}

// 2D x[e] (>= 2) vs last tracker of the longest track, CE and all; log z for "all"
static void PlotLastTrackerMaps(TCanvas& canvas, const Tally& tal, const char* hName, const std::vector<int>& x, int topX, const char* what, const char* xTitle, const char* yTitle, const char* pathCE, const char* pathAll, std::set<std::string>& numberFiles){
    const size_t nPl = tal.planes.size();
    const double keepRight = canvas.GetRightMargin();
    gStyle->SetPalette(kViridis);
    canvas.cd(); canvas.SetLogy(0); canvas.SetRightMargin(0.15);
    for (int kind = 0; kind < 2; kind++){ // 0 CE, 1 all
        TH2D* h = new TH2D(Form("%s%d", hName, kind), "", topX, 0.5, topX + 0.5, (int)nPl, 0.5, nPl + 0.5);
        for (size_t e = 0; e < x.size(); e++){
            if (x[e] < 2 || (kind == 0 && tal.evClass[e] != 1)) continue;
            h->Fill(x[e], tal.maxHitLast[e]);
        }
        const std::string path = kind == 0 ? pathCE : pathAll;
        h->SetTitle(PlotTitle(path, Form("%s, %s, %.0f events, no cuts;%s;%s", what, kind == 0 ? "CE" : "all recon", h->GetEntries(), xTitle, yTitle)).c_str());
        canvas.SetLogz(kind);
        h->SetMinimum(kind == 1 ? 0.5 : 0.0);
        h->Draw("colz text");
        SavePlot(canvas, h, path, numberFiles);
    }
    canvas.SetLogz(0); canvas.SetLogy(1); canvas.SetRightMargin(keepRight);
}

void F8_TrackerFits(){
    FastJit();
    ROOT::EnableImplicitMT(NThreads());
    gStyle->SetOptStat(0);

    // per event tally comes from the Events tree; this macro only draws
    TTree* ev = EventsTree();
    if (!ev){Error("F8_TrackerFits", "no Events tree in cuts/cut_events.root (run ReconAngleAll.cpp)"); return;}
        std::vector<long> planeAll; // the tracker planes of the run (z in um), the plane before the ZDC last
    for (double z : StackZ(ReadSettings()).planeZ) planeAll.push_back(std::lround(z * 1000.0));
    if (ev->GetEntries() == 0 || planeAll.empty()){Error("F8_TrackerFits", "no events or no tracker planes"); return;}

    const Tally tal = ReadTally(ev, planeAll);
    if (tal.planes.empty()){Error("F8_TrackerFits", "no tracker hits"); return;}

    gSystem->mkdir("plots/8_trackerfits/1_indivtrackers", true);
    std::set<std::string> numberFiles;
    TCanvas canvas("c", "", 1200, 900);
    PlotTrackKinds(canvas, tal, numberFiles);
    PlotIndivTrackers(canvas, tal, numberFiles);
    // 5_: most tracker hits of one charged particle per event
    const int topMax = std::max(1, MaxOf(tal.maxHit));
    PlotByClass(canvas, tal, tal.maxHit, "maxHit", topMax, 0.5, "plots/8_trackerfits/5_max_hits_per_track.pdf",
                "Most trackers entered by one charged particle per event, %lld events with a track of 2+ hits, no cuts;Trackers the longest charged track entered, 1 hit per tracker;Events", tal.nEvLast, numberFiles);
    PlotLastTracker(canvas, tal, numberFiles);
    // 9, 10: longest track hits vs its last tracker; CE = CE particle has a pure track
    PlotLastTrackerMaps(canvas, tal, "maxVsLast", tal.maxHit, topMax, "Longest track of the event", "Trackers the longest charged track entered, 1 hit per tracker", "Last tracker of that track",
                        "plots/8_trackerfits/9_maxhits_vs_last_tracker_CE.pdf", "plots/8_trackerfits/10_maxhits_vs_last_tracker_all.pdf", numberFiles);
    // 11_: longest run of trackers in a row with exactly 1 charged hit, any start
    const int topChain = std::max(1, MaxOf(tal.chainLen));
    const long long nLongEvents = std::count_if(tal.maxHit.begin(), tal.maxHit.end(), [](int n){return n >= 2;});
    PlotByClass(canvas, tal, tal.chainLen, "chain", topChain + 1, -0.5, "plots/8_trackerfits/11_max_hits_clean_chain.pdf",
                "Longest run of trackers in a row with exactly 1 charged hit, %lld events with a track of 2+ hits, no cuts;Longest run of trackers with 1 hit each;Events", nLongEvents, numberFiles);
    // 12, 13: clean chain length vs last tracker of the longest track
    PlotLastTrackerMaps(canvas, tal, "chainVsLast", tal.chainLen, std::max(2, MaxOf(tal.chainLen)), "Clean chains", "Trackers of the clean chain, 1 hit per tracker (the first tracker alone is 1 hit)", "Last tracker of the longest track",
                        "plots/8_trackerfits/12_chain_vs_last_tracker_CE.pdf", "plots/8_trackerfits/13_chain_vs_last_tracker_all.pdf", numberFiles);
    BoxAndCropPlots();
}
