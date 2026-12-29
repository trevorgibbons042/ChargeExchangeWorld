#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TLine.h>
#include <TRandom3.h>
#include <TF1.h>
#include <TLatex.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <map>
#include <mutex>
#include <numeric>
#include <set>
#include <string>
#include <vector>

#include "FitCore.h"
#include "PhiErrFits.h"
#include "CutFiles.h"

// 6_ReconNew: event recon fits from cuts/cut_angles_all.root, per cut folder under plots/6_ReconNew_1/
// Classes (evClass): CE only, CE mix, non-CE. USE_BDT=1 with cuts/tmva_scores.root adds BDT folders
namespace {
struct NewRow {
    // All rows sit in memory, so keep Row at 120 bytes (floats, int8/int16) or big runs exceed 250 GB
    float zdcKEAllD, tubeRadius = NAN; // mm, 2 sigma block line fit error at block center; NAN without a tube
    float tubeCx, tubeCy, tubeCz, thMin, thMax, phHalf, th2Min, th2Max, ph2Half, outTheta, outDTheta, outPhi, outDPhi, thetaRelND, phiRelND, phiRelN, impactD, r2D, resDRms, bdt; // tubeC: centre of the tube (mean of its two end points), NAN without a tube
    int eventID;
    int16_t trackNo, nRecoEv, nMaxPlane, nTrackerHits, nCEPart, nOtherPart, nOtherReco;
    int8_t nPlanesHit, nPlanesUsed, evClass, nCEUsed, nOtherUsed, nProtonUsed, nPionUsed, nKaonUsed, nNucleusUsed, nCEReco;
    int8_t nSharedPlanes = 0; // planes with > 1 event hit, 0 = clean; only if AnglesRaw has the column
};
static_assert(sizeof(NewRow) <= 120, "NewRow grew: 1.7e9 rows of it must fit in the memory of a node");

struct NewVar {
    const char* name; const char* title; int bins; double lo, hi; bool logY;
    std::function<double(const NewRow&)> value;
};

constexpr double kDeg = 180.0 / M_PI;
constexpr double kMegaKePercent = 90.0; // megacut KE cut, tighter than the 80% of 2_KECUT80
constexpr double kKeCutPercent = 80.0; // KE cut: smeared all-particle ZDC total (zdcKEAllD) above this % of beam KE
constexpr int kBdtCuts = 36, kFirstBdtMode = 6, kFirstBdtPlotMode = kFirstBdtMode + kBdtCuts;
constexpr int kNPhiBins = 33, kNTrials = 100, kNShow = 5;

// cumulative curves: CE only, + CE mix, all events
const char* ClassLabel(int c){return c == 0 ? "CE recon" : c == 1 ? "CE + CE mix recon" : "total recon particles";}
int ClassColor(int c){return c == 0 ? CbCE() : c == 1 ? CbProton() : CbAll();}
const char* SampleName(int k){return k == 0 ? "CE recon protons" : k == 1 ? "CE + CE mix recon protons" : "total recon particles";}
const char* SampleFile(int k){return k == 0 ? "CE" : k == 1 ? "CEandMix" : "all";}
double DegDiffPhi(double a, double b){return std::remainder(a - b, 2.0 * M_PI) * 180.0 / M_PI;}
double Ratio(double a, double b){return b > 0 ? a / b : 0.0;}
bool KnownClass(const NewRow& x){return x.evClass >= 0 && x.evClass <= 2;}
double BdtCutValue(int index){return (-50 + 2 * index) / 100.0;} // from hundredths, so a cut of 0 is exactly 0
std::string BdtStatDir(double cut){return Form("plots/10_BDTcuts/scan_csv/BDT%.2f", cut);}

bool EnvSet(const char* name){
    const char* v = gSystem->Getenv(name);
    return v && *v && std::string(v) != "0";
}

std::vector<NewVar> Variables(double keAxisMax){
    return {
        {"nPlanesUsed", "planes in the fit (exactly 1 charged hit each);planes", 9, 1.5, 10.5, true, [](const NewRow& x){return (double)x.nPlanesUsed;}},
        {"thetaBlock", "block fit theta in the est neutron frame;theta (degrees)", 55, 0.0, 2.2, true, [](const NewRow& x){return x.thetaRelND * kDeg;}},
        {"thetaLabBlock", "block fit theta, lab frame;theta (degrees)", 60, 0.0, 6.0, true, [](const NewRow& x){return x.outDTheta * kDeg;}},
        {"phiBlock", "block fit phi in the est neutron frame;phi (degrees)", 36, 0.0, 360.0, false, [](const NewRow& x){return x.phiRelND * kDeg;}},
        {"phiLabBlock", "block fit phi, lab frame;phi (degrees)", 36, 0.0, 360.0, false, [](const NewRow& x){return x.outDPhi * kDeg;}},
        {"blockDiff_theta", "block fit theta - true position fit theta;#Delta theta (degrees)", 80, -0.4, 0.4, true, [](const NewRow& x){return (x.outDTheta - x.outTheta) * kDeg;}},
        {"blockDiff_phi", "block fit phi - true position fit phi;#Delta phi (degrees)", 80, -40.0, 40.0, true, [](const NewRow& x){return DegDiffPhi(x.outDPhi, x.outPhi);}},
        {"impactD", "impact of the block fit on the beam axis;impact (mm)", 60, 0.0, 60.0, true, [](const NewRow& x){return x.impactD;}},
        {"r2D", "R^{2} of the block fit;R^{2}", 60, 0.0, 1.0, true, [](const NewRow& x){return x.r2D;}},
        {"resDRms", "RMS distance of the block hits to the fit;resDRms (mm)", 60, 0.0, 12.0, true, [](const NewRow& x){return x.resDRms;}},
        {"KEEnd", "smeared total ZDC KE of the event (all particles, charged and neutral);KE (MeV)", 60, 0.0, keAxisMax, false, [](const NewRow& x){return x.zdcKEAllD;}},
        {"nMaxChargedPerPlaneEv", "most charged tracks in any one tracker plane of the event (all planes, not only the fit planes);tracks", 10, 0.5, 10.5, true, [](const NewRow& x){return (double)x.nMaxPlane;}},
        {"avgTrackerHitsPerPlane", "average charged tracker plane hits per hit plane in the event (nTrackerHitsEv / planes hit, all planes, not only the fit planes);nTrackerHitsEv / planes hit", 100, 0.5, 5.5, true, [](const NewRow& x){return x.nPlanesHit > 0 ? (double)x.nTrackerHits / x.nPlanesHit : NAN;}},
        {"nReconstructedTracksInEvent", "reconstructed tracks in the event (every fit the finder makes, whether or not they are the same particle), one entry per event (its first fit, so the legend N counts every fit);reconstructed tracks in the event", 10, 0.5, 10.5, true, [](const NewRow& x){return x.trackNo == 0 ? (double)x.nRecoEv : NAN;}},
        {"nUnreconstructedCEParticles", "CE particles (children of the carbon CE) that entered a tracker and have no hit in any fit of the event, one entry per event (its first fit, so the legend N counts every fit); events with no fit are not in AnglesRaw;CE particles not reconstructed", 8, -0.5, 7.5, true, [](const NewRow& x){return x.trackNo == 0 ? (double)std::max(0, x.nCEPart - x.nCEReco) : NAN;}},
        {"nUnreconstructedOtherParticles", "non-CE particles (every other particle) that entered a tracker and have no hit in any fit of the event, one entry per event (its first fit, so the legend N counts every fit); events with no fit are not in AnglesRaw;non-CE particles not reconstructed", 11, -0.5, 10.5, true, [](const NewRow& x){return x.trackNo == 0 ? (double)std::max(0, x.nOtherPart - x.nOtherReco) : NAN;}}};
}

// BDT score per AnglesRaw row from tmva_scores.root; not a friend tree (that reads single-threaded)
// empty if the file is missing or row counts differ
std::vector<double> ReadBdtScores(Long64_t nEntries){
    std::vector<double> byEntry;
    TFile* file = (gSystem->AccessPathName("cuts/tmva_scores.root") || !gSystem->Getenv("USE_BDT")) ? nullptr : TFile::Open("cuts/tmva_scores.root");
    if (!file || file->IsZombie()) return byEntry;
    TTree* st = (TTree*)file->Get("TMVAScores");
    if (!st) return byEntry;
    if (st->GetEntries() != nEntries){
        Warning("F9_PlotReconNew", "cuts/tmva_scores.root has %lld rows, AnglesRaw %lld: no BDT folders (rerun TmvaApply.cpp)", (long long)st->GetEntries(), (long long)nEntries);
        return byEntry;
    }
    const auto sc = ColumnsUnordered(st, {"entryNo", "BDT"});
    byEntry.assign(st->GetEntries(), NAN);
    for (size_t i = 0; i < sc[0].size(); i++) byEntry[(size_t)sc[0][i]] = sc[1][i];
    return byEntry;
}

// events with fEvent % n == 0 trained the BDT; BDT folders leave them out
int BdtTrainPrescale(){
    int every = 1;
    std::ifstream pf("cuts/tmva_prescale.txt");
    if (!(pf >> every) || every < 1){every = 1; Warning("F9_PlotReconNew", "no cuts/tmva_prescale.txt (rerun TmvaSplit.cpp): the BDT cut folders keep the events the BDT trained on");}
    return every;
}

// colNames column in ReadRows; 41, 42 = nSharedPlanes (haveShared), entryNo (with BDT)
void SetColumn(NewRow& x, size_t c, double v, bool haveShared, const std::vector<double>& bdtByEntry){
    switch (c){
    case 0: x.outTheta = v; break;
    case 1: x.outDTheta = v; break;
    case 2: x.outPhi = v; break;
    case 3: x.outDPhi = v; break;
    case 4: x.thetaRelND = v; break;
    case 5: x.phiRelND = v; break;
    case 6: x.impactD = v; break;
    case 7: x.r2D = v; break;
    case 8: x.resDRms = v; break;
    case 9: x.zdcKEAllD = v; break;
    case 10: x.nPlanesUsed = (int)v; break;
    case 11: x.evClass = (int)v; break;
    case 12: x.nCEUsed = (int)v; break;
    case 13: x.nOtherUsed = (int)v; break;
    case 14: x.nProtonUsed = (int)v; break;
    case 15: x.nPionUsed = (int)v; break;
    case 16: x.nKaonUsed = (int)v; break;
    case 17: x.nNucleusUsed = (int)v; break;
    case 18: x.nMaxPlane = (int)v; break;
    case 19: x.nTrackerHits = (int)v; break;
    case 20: x.nPlanesHit = (int)v; break;
    case 21: x.thMin = v * kDeg; break;
    case 22: x.thMax = v * kDeg; break;
    case 23: x.phHalf = v; break;
    case 24: x.th2Min = v * kDeg; break;
    case 25: x.th2Max = v * kDeg; break;
    case 26: x.ph2Half = v; break;
    case 27: x.eventID = (int)v; break;
    case 28: x.tubeCx = 0.5 * v; break; // 28 to 33: the two end points of the tube, kept as their centre
    case 29: x.tubeCy = 0.5 * v; break;
    case 30: x.tubeCz = 0.5 * v; break;
    case 31: x.tubeCx += 0.5 * v; break;
    case 32: x.tubeCy += 0.5 * v; break;
    case 33: x.tubeCz += 0.5 * v; break;
    case 34: x.trackNo = (int)v; break;
    case 35: x.nCEPart = (int)v; break;
    case 36: x.nOtherPart = (int)v; break;
    case 37: x.nCEReco = (int)v; break;
    case 38: x.nOtherReco = (int)v; break;
    case 39: x.phiRelN = v; break; // true position fit phi in the est neutron frame
    case 40: x.tubeRadius = v; break;
    case 41: if (haveShared) x.nSharedPlanes = (int)v; else x.bdt = bdtByEntry[(size_t)v]; break;
    case 42: x.bdt = bdtByEntry[(size_t)v]; break;
    }
}

// One MT pass over AnglesRaw writing rows[entryNo] directly, to save memory
// pre: F9_MEGACUT_ONLY cut applied while reading; null keeps every row
std::vector<NewRow> ReadRows(TTree* t, bool haveShared, const std::vector<double>& bdtByEntry, const EventCut* pre){
    const bool haveBdt = !bdtByEntry.empty();
    std::vector<std::string> colNames = {"outTheta", "outDTheta", "outPhi", "outDPhi", "thetaRelND", "phiRelND", "impactD", "r2D", "resDRms", "zdcKEAllD", "nPlanesUsed", "evClass", "nCEUsed", "nOtherUsed", "nProtonUsed", "nPionUsed", "nKaonUsed", "nNucleusUsed", "nMaxChargedPerPlaneEv", "nTrackerHitsEv", "nPlanesHitEv", "thetaRelNDMin", "thetaRelNDMax", "phiRelNDHalf", "thetaRelNDBMin", "thetaRelNDBMax", "phiRelNDBHalf", "fEvent", "tubeX0", "tubeY0", "tubeZ0", "tubeX1", "tubeY1", "tubeZ1", "trackNo", "nCEPartEv", "nOtherPartEv", "nCERecoEv", "nOtherRecoEv", "phiRelN", "tubeRadius"};
    if (haveShared) colNames.push_back("nSharedPlanes");
    if (haveBdt) colNames.push_back("entryNo"); // the entry number of the row in AnglesRaw, the key of bdtByEntry
    const size_t nCol = colNames.size();
    std::vector<NewRow> rows;
    if (!pre) rows.resize((size_t)t->GetEntries());
    std::mutex keptMutex;
    std::vector<std::pair<ULong64_t, NewRow>> kept;
    ForEachRowMT(t, colNames, "", [&](ULong64_t entry, const ROOT::RVecD& cv){
        NewRow local{};
        NewRow& x = pre ? local : rows[(size_t)entry];
        if (!haveBdt) x.bdt = NAN;
        for (size_t c = 0; c < nCol; c++) SetColumn(x, c, cv[c], haveShared, bdtByEntry);
        if (pre && PassEventCut(*pre, x.zdcKEAllD, x.nPlanesUsed, 0, x.thetaRelND * kDeg, x.nPlanesHit, x.nTrackerHits, x.nSharedPlanes, x.tubeRadius)){
            std::lock_guard<std::mutex> lock(keptMutex);
            kept.emplace_back(entry, local);
        }
    });
    if (pre){
        std::sort(kept.begin(), kept.end(), [](const std::pair<ULong64_t, NewRow>& a, const std::pair<ULong64_t, NewRow>& b){return a.first < b.first;});
        rows.reserve(kept.size());
        for (const auto& k : kept) rows.push_back(k.second);
    }
    return rows;
}

// fits per event: rows with the same fEvent
void CountRecoPerEvent(std::vector<NewRow>& rows){
    int maxEv = 0;
    for (const auto& r : rows) if (r.eventID > maxEv) maxEv = r.eventID;
    std::vector<unsigned char> perEvent((size_t)maxEv + 1, 0);
    for (const auto& r : rows) if (r.eventID >= 0 && perEvent[r.eventID] < 255) perEvent[r.eventID]++;
    for (auto& r : rows) r.nRecoEv = r.eventID >= 0 ? perEvent[r.eventID] : 0;
}

// true CE angles from cut_CE.root (phi, theta in degrees)
struct CeTruth {
    TTree* tree = nullptr;
    std::vector<std::vector<double>> cols;
    std::map<long long, size_t> byEvent;
    long Find(int eventID) const {
        const auto it = byEvent.find((long long)eventID);
        return it == byEvent.end() ? -1 : (long)it->second;
    }
};

CeTruth ReadCeTruth(){
    CeTruth ce;
    ce.tree = OpenCut("cuts/cut_CE.root", "ChargeExchange_values");
    gROOT->cd();
    if (!ce.tree) return ce;
    ce.cols = Columns(ce.tree, {"fEvent", "CEPhiNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "CEThetaNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "LastAP", "CENDirX", "CENDirY", "CENDirZ"});
    for (size_t i = 0; i < ce.cols[0].size(); i++) ce.byEvent.emplace((long long)ce.cols[0][i], i);
    return ce;
}

// what every folder shares
struct Recon {
    const std::vector<NewRow>& rows;
    Long64_t n;
    const CeTruth& ce;
    const std::map<std::string, double>& settings;
    TCanvas& c;
    double apScale, keAxisMax;
    int maxPlanes, tmvaEvery;
    bool scanOnly;
};

// one output folder: its whole-event cuts and where its files go
struct Folder {
    int mode, tmvaEvery;
    bool mega, ownP, oneTrack, bdtMode, bdtFull, ke80;
    double bdtCut, keCut, apScale;
    std::string dir, statDir, infoDir, cutText;
    EventCut ec; // cuts shared with PErrorBudget.cpp (FitCore.h)

    bool Trained(const NewRow& x) const {return bdtMode && tmvaEvery > 1 && x.eventID % tmvaEvery == 0;} // an event the BDT trained on
    bool Passes(const NewRow& x) const {
        if (bdtMode && !(std::isfinite(x.bdt) && x.bdt >= bdtCut)) return false;
        if (Trained(x)) return false;
        if (!PassEventCut(ec, x.zdcKEAllD, x.nPlanesUsed, x.nRecoEv, x.thetaRelND * kDeg, x.nPlanesHit, x.nTrackerHits, x.nSharedPlanes, x.tubeRadius)) return false;
        return !oneTrack || x.nRecoEv == 1;
    }
    // folder cuts and fit sample (0 CE, 1 CE + CE mix, 2 total); NAN theta fails
    bool InFit(const NewRow& x, int sample) const {
        const double ph = x.phiRelND * kDeg;
        return (sample == 0 ? x.evClass == 0 : x.evClass <= sample) && Passes(x) && BlockPhiKept(ph) && x.thetaRelND == x.thetaRelND;
    }
    AEffIn RowAEff(const NewRow& x) const {return AEffInOf(x.thetaRelND * kDeg, x.thMin, x.thMax, x.th2Min, x.th2Max, apScale);} // A_eff of a row and of its two est neutron theta ranges
};

// mode 0-4: folders 1-5; 100: 6_; 101: 7_; 102: 8_megaCutTube; 6-41: BDT cuts; 42-77: BDT with plots
std::string FolderDir(int mode, double bdtCut){
    switch (mode){
    case 0: return "plots/6_ReconNew_1/1_noCuts";
    case 1: return std::string("plots/6_ReconNew_1/2_KECUT") + Form("%.0f", kKeCutPercent);
    case 2: return "plots/6_ReconNew_1/3_nPlanesUsedEven";
    case 3: return "plots/6_ReconNew_1/4_Theta0_1";
    case 4: return "plots/6_ReconNew_1/5_avgTrackerHitsPerPlane1";
    case 100: return "plots/6_ReconNew_1/6_nReconstructedTracksInEvent1";
    case 101: return "plots/6_ReconNew_1/7_megaCutClean";
    case 102: return "plots/6_ReconNew_1/8_megaCutTube";
    }
    if (mode >= kFirstBdtPlotMode) return Form("plots/10_BDTcuts/1_BDT%.2f", bdtCut);
    return BdtStatDir(bdtCut);
}

std::string CutText(const Folder& f){
    std::string s; // every cut of the folder, named in the title; "no cuts" when there is none
    if (f.ke80) s += std::string(", smeared total ZDC KE (all particles) above ") + Form("%.0f", f.mega ? kMegaKePercent : kKeCutPercent) + "% of the beam KE";
    if (f.ec.even) s += ", planes in the fit even and at most " + std::to_string(f.ec.maxPlanes);
    if (f.ec.theta) s += ", theta 0 to 1 degree";
    if (f.ec.avgOne) s += ", average tracker hits per hit plane = 1";
    if (f.ec.firstTrack) s += ", exactly 1 reconstructed track in the event, at least 3 planes in the fit";
    if (f.ec.cleanTrack) s += ", exactly 1 tracker hit on every plane of the track's own fit (other planes of the event not checked), at least 3 planes in the fit";
    if (f.ec.tubeMax >= 0) s += Form(", at least %d planes in the fit, tube radius of the track (2 sigma fit error of the block line at the block centre) at most %.4g mm", f.ec.minPlanes, f.ec.tubeMax);
    if (f.oneTrack) s += ", exactly 1 reconstructed track in the event";
    if (f.bdtMode) s += Form(", BDT score >= %.2f (TmvaApply.cpp), no other cut", f.bdtCut);
    if (f.bdtMode && f.tmvaEvery > 1) s += Form(", events the BDT trained on (fEvent %% %d == 0) left out", f.tmvaEvery);
    return s.empty() ? ", no cuts" : s;
}

Folder MakeFolder(int mode, const Recon& r){
    Folder f;
    f.mode = mode;
    f.tmvaEvery = r.tmvaEvery;
    f.apScale = r.apScale;
    f.mega = mode == 101 || mode == 102; // both megacut folders get the same fits, pages and sweeps
    f.ownP = mode == 101; // 7_ uses its own fit P; the PErrorBudget.cpp budget is for 8_megaCutTube
    f.oneTrack = mode == 100; // only events with exactly one reconstructed track (nRecoEv, the rows of the event)
    f.bdtMode = mode >= kFirstBdtMode && mode < 100; // 100 and 101 are not BDT cuts
    f.bdtFull = f.bdtMode && mode >= kFirstBdtPlotMode;
    f.bdtCut = f.bdtMode ? BdtCutValue(mode - (f.bdtFull ? kFirstBdtPlotMode : kFirstBdtMode)) : 0.0;
    f.ke80 = mode == 1 || f.mega;
    f.keCut = (f.mega ? kMegaKePercent : kKeCutPercent) / 100.0 * r.settings.at("BeamKE");
    f.dir = FolderDir(mode, f.bdtCut);
    f.statDir = f.bdtMode ? BdtStatDir(f.bdtCut) : f.dir; // where cuts.txt and scan_stats.csv go
    f.infoDir = f.dir + "/1_additionalinfo"; // KEEnd plot in the folder, others in 1_additionalinfo, P fits in 2_phi_cosfit
    if (f.ke80) f.ec.ke = f.keCut;
    if (mode == 2){f.ec.even = true; f.ec.maxPlanes = r.maxPlanes;} // not in the megaCut: it cost about 40% of the CE for almost no purity
    if (mode == 3 || f.mega){f.ec.theta = true; f.ec.thLo = 0.0; f.ec.thHi = 1.0;} // NAN (no tube) fails too
    f.ec.avgOne = mode == 4;
    f.ec.firstTrack = mode == 101; // 7_: firstTrack and cleanTrack; 8_: cleanTrack and tube radius only
    f.ec.cleanTrack = f.mega;
    if (mode == 102){f.ec.tubeMax = kMegaTubeMax; f.ec.minPlanes = MegaTubeMinPlanes(r.settings);} // radius cut plus nAdditionalTrackers + 3 planes (see FitCore.h)
    f.cutText = CutText(f);
    return f;
}

void StyleLegend(TLegend& leg){leg.SetBorderSize(0); leg.SetFillStyle(0);}

// one MT sweep over rows fills every variable; same binning as TH1::Fill
int DrawVariables(const Recon& r, const Folder& f, const std::vector<NewVar>& vars){
    struct VarPart {std::vector<double> bins[3]; double nClass[3];};
    TCanvas& c = r.c;
    const auto varLo = [&](const NewVar& v){return std::string(v.name) == "KEEnd" && f.ke80 ? f.keCut : v.lo;};
    const auto varAll = MapRows(r.n, [&](Long64_t a, Long64_t z){ // [range][variable]
        std::vector<VarPart> ps(vars.size());
        for (size_t j = 0; j < vars.size(); j++) for (int k = 0; k < 3; k++){ps[j].bins[k].assign(vars[j].bins, 0.0); ps[j].nClass[k] = 0;}
        for (Long64_t i = a; i < z; i++){
            const NewRow& row = r.rows[i];
            if (!KnownClass(row) || !f.Passes(row)) continue;
            for (size_t j = 0; j < vars.size(); j++){
                const double x = vars[j].value(row);
                const double lo = varLo(vars[j]), hi = vars[j].hi;
                const int nb = vars[j].bins;
                for (int k = row.evClass; k < 3; k++){ // cumulative: CE only in all three curves, CE mix in the last two
                    ps[j].nClass[k]++;
                    if (std::isfinite(x) && x >= lo && x < hi) ps[j].bins[k][std::min(nb - 1, (int)((x - lo) / (hi - lo) * nb))]++;
                }
            }
        }
        return ps;
    });
    for (size_t vi = 0; vi < vars.size(); vi++){
        const NewVar& v = vars[vi];
        const std::string name = v.name;
        const bool keVar = name == "KEEnd";
        TH1D* h[3];
        double nClass[3] = {0, 0, 0};
        for (int k = 0; k < 3; k++){
            h[k] = new TH1D(Form("hRN_%s_%d", v.name, k), "", v.bins, varLo(v), v.hi);
            h[k]->SetLineColor(ClassColor(k)); h[k]->SetLineWidth(2);
        }
        for (const auto& range : varAll) for (int k = 0; k < 3; k++){
            const VarPart& p = range[vi];
            nClass[k] += p.nClass[k];
            for (int j = 0; j < v.bins; j++){h[k]->AddBinContent(j + 1, p.bins[k][j]); h[k]->SetEntries(h[k]->GetEntries() + p.bins[k][j]);}
        }
        double top = 0;
        for (int k = 0; k < 3; k++) top = std::max(top, h[k]->GetMaximum());
        const bool logY = v.logY || keVar; // the KE plot is log in every folder
        const bool tallLog = name == "nMaxChargedPerPlaneEv" || name == "avgTrackerHitsPerPlane";
        c.Clear(); c.SetLogy(logY);
        const std::string path = keVar ? Form("%s/1_KEEnd.pdf", f.dir.c_str()) : Form("%s/%d_%s.pdf", f.infoDir.c_str(), (int)vi + 1, v.name);
        // PlotTitle numbers the title from the file name
        const std::string raw = v.title; const size_t semi = raw.find(';');
        h[0]->SetTitle(PlotTitle(path, raw.substr(0, semi) + f.cutText + raw.substr(semi)).c_str());
        h[0]->SetMaximum(logY ? top * (tallLog ? 60.0 : 3.0) : top * 1.25);
        h[0]->SetMinimum(logY ? 0.5 : 0.0);
        h[0]->Draw("hist");
        h[2]->Draw("hist same"); h[1]->Draw("hist same"); h[0]->Draw("hist same"); // draw order: total at back, CE on top; h[0] drawn first too as it owns the frame
        TLegend leg(keVar ? 0.42 : 0.62, 0.74, 0.96, 0.90);
        StyleLegend(leg);
        for (int k = 0; k < 3; k++) leg.AddEntry(h[k], Form("%s, N = %.0f", ClassLabel(k), nClass[k]), "l");
        leg.Draw();
        c.SaveAs(path.c_str());
        for (int k = 0; k < 3; k++) delete h[k];
    }
    return (int)vars.size();
}

// fitted hits by particle type per event class; non-CE protons count apart from CE protons
void DrawParticleTypes(const Recon& r, const Folder& f, int number){
    constexpr int nCat = 6;
    const char* cats[nCat] = {"CE proton", "proton (not CE)", "pi+ / pi-", "K+ / K-", "nuclei (d, t, He)", "other"};
    const char* kinds[3] = {"CE only events", "CE mix events", "non-CE events"};
    TCanvas& c = r.c;
    TH1D* b[3];
    for (int k = 0; k < 3; k++){
        b[k] = new TH1D(Form("hRN_types_%d", k), "", nCat, 0.0, nCat);
        b[k]->SetFillColor(ClassColor(k)); b[k]->SetLineColor(ClassColor(k)); b[k]->SetBarWidth(0.28); b[k]->SetBarOffset(0.06 + 0.3 * k);
        for (int j = 0; j < nCat; j++) b[k]->GetXaxis()->SetBinLabel(j + 1, cats[j]);
    }
    double nEv[3] = {0, 0, 0};
    struct TypePart {double nEv[3] = {0, 0, 0}, cnt[3][6] = {{0}};};
    const auto typeParts = MapRows(r.n, [&](Long64_t a, Long64_t z){
        TypePart p;
        for (Long64_t i = a; i < z; i++){
            const NewRow& row = r.rows[i];
            if (!KnownClass(row) || !f.Passes(row)) continue;
            p.nEv[row.evClass]++;
            double* q = p.cnt[row.evClass];
            q[0] += row.nCEUsed; q[1] += row.nProtonUsed; q[2] += row.nPionUsed; q[3] += row.nKaonUsed; q[4] += row.nNucleusUsed;
            q[5] += row.nOtherUsed - row.nProtonUsed - row.nPionUsed - row.nKaonUsed - row.nNucleusUsed;
        }
        return p;
    });
    for (const auto& p : typeParts) for (int k = 0; k < 3; k++){nEv[k] += p.nEv[k]; for (int j = 0; j < nCat; j++) b[k]->AddBinContent(j + 1, p.cnt[k][j]);}
    double top = 0;
    for (int k = 0; k < 3; k++) top = std::max(top, b[k]->GetMaximum());
    c.Clear(); c.SetLogy(true);
    const std::string path = Form("%s/%d_particleTypes.pdf", f.infoDir.c_str(), number);
    b[0]->SetTitle(PlotTitle(path, "fitted hits by particle type" + f.cutText + ";particle of the fitted hit;fitted hits").c_str());
    b[0]->SetMaximum(top * 60.0); b[0]->SetMinimum(0.5); // room above the bars for the legend
    b[0]->Draw("bar"); b[1]->Draw("bar same"); b[2]->Draw("bar same");
    TLegend leg(0.62, 0.74, 0.96, 0.90);
    StyleLegend(leg);
    for (int k = 0; k < 3; k++) leg.AddEntry(b[k], Form("%s, N = %.0f", kinds[k], nEv[k]), "f");
    leg.Draw();
    c.SaveAs(path.c_str());
    for (int k = 0; k < 3; k++) delete b[k];
}

// total recon fit P, stat, syst from PErrorBudget.cpp (plots/11_errorBudget); empty if absent
struct Budget {double p = 0, syst = NAN; std::string text;};

Budget ReadBudget(){
    std::ifstream in("plots/11_errorBudget/P_result.csv");
    std::string line; double bp = 0, bs = 0, bd = 0; int got = 0; // the rows item P, quantity P / sigma_stat / delta_syst (item,quantity,value,error,note)
    while (std::getline(in, line)){
        const size_t k1 = line.find(','), k2 = k1 == std::string::npos ? k1 : line.find(',', k1 + 1), k3 = k2 == std::string::npos ? k2 : line.find(',', k2 + 1);
        if (k3 == std::string::npos || line.substr(0, k1) != "P") continue;
        const std::string q = line.substr(k1 + 1, k2 - k1 - 1);
        const double v = atof(line.substr(k2 + 1, k3 - k2 - 1).c_str());
        if (q == "P"){bp = v; got |= 1;} else if (q == "sigma_stat"){bs = v; got |= 2;} else if (q == "delta_syst"){bd = v; got |= 4;}
    }
    Budget b;
    if (got == 7){b.p = bp; b.syst = bd; b.text = Form("P = %.3f #pm %.3f (stat) #pm %.3f (syst)", bp, bs, bd);}
    else Warning("F9_PlotReconNew", "no plots/11_errorBudget/P_result.csv (run PErrorBudget.cpp first): the total recon fit plot keeps its own P error");
    return b;
}

// signed A_eff bias: mean AP at recon theta minus at true theta (CE events)
double SmearBias(const Recon& r, const Folder& f){
    struct SmearPart {double n = 0, sRec = 0, sTrue = 0;};
    const auto parts = MapRows(r.n, [&](Long64_t a, Long64_t z){ // each row range sums its own rows, the sums are added in range order
        SmearPart p;
        for (Long64_t i = a; i < z; i++){
            const NewRow& x = r.rows[i];
            if (!f.InFit(x, 0)) continue;
            const long j = r.ce.Find(x.eventID);
            if (j < 0) continue;
            p.n++; p.sRec += AEffOfTheta(x.thetaRelND * kDeg, r.apScale); p.sTrue += AEffOfTheta(r.ce.cols[2][j], r.apScale);
        }
        return p;
    });
    double n = 0, sRec = 0, sTrue = 0;
    for (const auto& p : parts){n += p.n; sRec += p.sRec; sTrue += p.sTrue;}
    return n > 0 ? (sRec - sTrue) / n : 0.0;
}

// one matrix page; norm: P(est | truth), each column of x (the truth) sums to 1
void Save2D(TCanvas& c, TH2D* h, const std::string& path, const std::string& title, const char* zTitle, bool norm){
    TH2D* pr = (TH2D*)h->Clone(Form("%s_%s", h->GetName(), norm ? "p" : "n"));
    if (norm){
        for (int bx = 1; bx <= pr->GetNbinsX(); bx++){
            double col = 0; for (int by = 1; by <= pr->GetNbinsY(); by++) col += h->GetBinContent(bx, by);
            for (int by = 1; by <= pr->GetNbinsY(); by++) pr->SetBinContent(bx, by, col > 0 ? h->GetBinContent(bx, by) / col : 0.0);
        }
    }
    double lo = 1e300; for (int bx = 1; bx <= pr->GetNbinsX(); bx++) for (int by = 1; by <= pr->GetNbinsY(); by++){const double v = pr->GetBinContent(bx, by); if (v > 0) lo = std::min(lo, v);}
    c.Clear(); c.SetLogy(false); c.SetLogz(true); c.SetRightMargin(0.18);
    pr->SetStats(false);
    pr->SetMinimum(lo < 1e300 ? 0.5 * lo : 1e-3); if (norm) pr->SetMaximum(1.0);
    pr->SetTitle(PlotTitle(path, title).c_str());
    pr->GetZaxis()->SetTitle(zTitle);
    pr->Draw("COLZ");
    c.SaveAs(path.c_str());
    c.SetLogz(false); c.SetRightMargin(0.04);
    delete pr;
}

// matrix2: recon block angle est neutron (x) vs lab (y); matrix3: true vs est neutron direction
// probability pages normalized per x column
int DrawMatrices(const Recon& r, const Folder& f){
    gStyle->SetPalette(kViridis);
    const double tMaxM = 2.3, tMaxN = 2.0;
    constexpr int kSlice = 10, kFlat = 50;
    const auto wrap360 = [](double a){a = std::fmod(a, 360.0); return a < 0 ? a + 360.0 : a;};
    const auto flatBin = [&](double th, double ph, double tm){return std::min(kSlice - 1, (int)(th / (tm / kSlice))) * kFlat + std::min(kFlat - 1, (int)(ph / (360.0 / kFlat)));};
    const auto theta = [](double x, double y, double z){return std::acos(std::max(-1.0, std::min(1.0, z / std::sqrt(x * x + y * y + z * z)))) * kDeg;};
    TH2D* m2[3] = {new TH2D("hM2_theta", "", 23, 0, tMaxM, 23, 0, tMaxM), new TH2D("hM2_phi", "", 36, 0, 360, 36, 0, 360), new TH2D("hM2_flat", "", kSlice * kFlat, 0, kSlice * kFlat, kSlice * kFlat, 0, kSlice * kFlat)};
    TH2D* m3[3] = {new TH2D("hN_theta", "", 50, 0, tMaxN, 50, 0, tMaxN), new TH2D("hN_phi", "", 36, 0, 360, 36, 0, 360), new TH2D("hN_flat", "", kSlice * kFlat, 0, kSlice * kFlat, kSlice * kFlat, 0, kSlice * kFlat)};
    for (const NewRow& x : r.rows){
        if (x.evClass != 0 || !f.Passes(x) || !std::isfinite(x.thetaRelND) || !std::isfinite(x.outDTheta)) continue;
        const double thE = x.thetaRelND * kDeg, phE = wrap360(x.phiRelND * kDeg), thL = x.outDTheta * kDeg, phL = wrap360(x.outDPhi * kDeg);
        if (thE < tMaxM && thL < tMaxM){
            m2[0]->Fill(thE, thL); m2[1]->Fill(phE, phL); m2[2]->Fill(flatBin(thE, phE, tMaxM) + 0.5, flatBin(thL, phL, tMaxM) + 0.5);
        }
        const long j = r.ce.Find(x.eventID);
        if (j < 0 || !std::isfinite(x.tubeCz)) continue;
        const double tx = r.ce.cols[4][j], ty = r.ce.cols[5][j], tz = r.ce.cols[6][j];
        const double ex = x.tubeCx, ey = x.tubeCy, ez = x.tubeCz;
        const double thT = theta(tx, ty, tz), thN = theta(ex, ey, ez);
        const double phT = wrap360(std::atan2(ty, tx) * kDeg), phN = wrap360(std::atan2(ey, ex) * kDeg);
        if (thT < tMaxN && thN < tMaxN){
            m3[0]->Fill(thT, thN); m3[1]->Fill(phT, phN); m3[2]->Fill(flatBin(thT, phT, tMaxN) + 0.5, flatBin(thN, phN, tMaxN) + 0.5);
        }
    }
    const char* pg[3] = {"theta", "phi", "thetaphi"};
    const std::string ax2[3] = {";recon block theta, neutron estimate frame (deg);recon block theta, lab frame (deg)", ";recon block phi, neutron estimate frame (deg);recon block phi, lab frame (deg)", ";recon block (theta, phi) bin number, neutron estimate frame;recon block (theta, phi) bin number, lab frame"};
    const std::string ax3[3] = {";true neutron theta, lab (deg);estimated neutron theta, lab (deg)", ";true neutron phi, lab (deg);estimated neutron phi, lab (deg)", ";true neutron (theta, phi) bin number;estimated neutron (theta, phi) bin number"};
    const char* info = f.infoDir.c_str();
    gSystem->mkdir((f.infoDir + "/2_matrix2").c_str(), true); gSystem->mkdir((f.infoDir + "/3_matrix3").c_str(), true);
    int made = 0;
    for (int a = 0; a < 3; a++){
        Save2D(r.c, m2[a], Form("%s/2_matrix2/%d_M_recB_est_to_lab_%s.pdf", info, a + 1, pg[a]), "M_recB_est_to_lab, CE recon protons" + f.cutText + ax2[a], "P(recon | true)", true);
        Save2D(r.c, m2[a], Form("%s/2_matrix2/%d_M_recB_est_to_lab_%s_counts.pdf", info, a + 4, pg[a]), "M_recB_est_to_lab counts, CE recon protons" + f.cutText + ax2[a], "Protons per bin", false);
        Save2D(r.c, m3[a], Form("%s/3_matrix3/%d_N_true_to_est_%s.pdf", info, a + 1, pg[a]), "N_true_to_est, CE recon protons" + f.cutText + ax3[a], "P(recon | true)", true);
        Save2D(r.c, m3[a], Form("%s/3_matrix3/%d_N_true_to_est_%s_counts.pdf", info, a + 4, pg[a]), "N_true_to_est counts, CE recon protons" + f.cutText + ax3[a], "Neutrons per bin", false);
        made += 4;
    }
    for (int a = 0; a < 3; a++){delete m2[a]; delete m3[a];}
    return made;
}

// sD, sD2, nD: recon minus true CE phi (deg, wrapped); s0All, n0, sumA0, nA0: CE only tracks
struct Counts {
    double sAll = 0, bAll = 0, nS = 0, nB = 0, sumA = 0, nA = 0, s0All = 0, n0 = 0, sumA0 = 0, nA0 = 0, sD = 0, sD2 = 0, nD = 0;
    void Add(const Counts& p){sAll += p.sAll; bAll += p.bAll; nS += p.nS; nB += p.nB; sumA += p.sumA; nA += p.nA; s0All += p.s0All; n0 += p.n0; sumA0 += p.sumA0; nA0 += p.nA0; sD += p.sD; sD2 += p.sD2; nD += p.nD;}
};

Counts CountTracks(const Recon& r, const Folder& f){
    const auto parts = MapRows(r.n, [&](Long64_t a, Long64_t z){
        Counts p;
        for (Long64_t i = a; i < z; i++){
            const NewRow& x = r.rows[i];
            if (!KnownClass(x) || f.Trained(x)) continue; // the efficiencies of the BDT folders are of the events the BDT did not train on
            if (x.evClass <= 1) p.sAll++; else p.bAll++;
            if (x.evClass == 0) p.s0All++;
            if (!f.Passes(x)) continue;
            if (x.evClass <= 1){
                p.nS++;
                if (std::isfinite(x.thetaRelND)){p.sumA += AEffOfTheta(x.thetaRelND * kDeg, r.apScale); p.nA++;}
            } else p.nB++;
            if (x.evClass == 0){
                p.n0++;
                const long j = r.ce.Find(x.eventID);
                if (j >= 0 && std::isfinite(x.phiRelND)){
                    double dd = x.phiRelND * kDeg - r.ce.cols[1][j]; dd -= 360.0 * std::round(dd / 360.0);
                    p.sD += dd; p.sD2 += dd * dd; p.nD++;
                }
                if (std::isfinite(x.thetaRelND)){p.sumA0 += AEffOfTheta(x.thetaRelND * kDeg, r.apScale); p.nA0++;}
            }
        }
        return p;
    });
    Counts total;
    for (const auto& p : parts) total.Add(p);
    return total;
}

// p, err: bias corrected P; pRaw: before correction
struct SampleFits {double n[3] = {0, 0, 0}, p[3] = {0, 0, 0}, err[3] = {0, 0, 0}, pRaw[3] = {0, 0, 0}, stat[3] = {0, 0, 0}, syst[3] = {0, 0, 0}, biasSmear[3] = {0, 0, 0}, biasPhi[3] = {0, 0, 0};};

// 0: CE at true angle; 1: CE + CE mix, 2: total recon, both at block angle
SampleFits FitSamples(const Recon& r, const Folder& f, double smearBias){
    struct FitPart {std::vector<double> ph; AMean a; PhiRange q1, q2;};
    SampleFits out;
    for (int s = 0; s < 3; s++){
        auto parts = MapRows(r.n, [&](Long64_t lo, Long64_t hi){
            FitPart p;
            for (Long64_t i = lo; i < hi; i++){
                const NewRow& x = r.rows[i];
                if (!f.InFit(x, s)) continue;
                if (s == 0){
                    const long j = r.ce.Find(x.eventID);
                    if (j < 0) continue;
                    const double a0 = r.ce.cols[3][j];
                    p.ph.push_back(r.ce.cols[1][j]); p.a.Add(a0, a0, a0, a0, a0);
                    continue;
                }
                const AEffIn e = f.RowAEff(x);
                p.ph.push_back(x.phiRelND * kDeg);
                p.a.Add(e.a, e.a1lo, e.a1hi, e.a2lo, e.a2hi);
                if (e.r1) p.q1.Add(x.phHalf);
                if (e.r2) p.q2.Add(x.ph2Half);
            }
            return p;
        });
        std::vector<double> phF; AMean aF; PhiRange q1, q2;
        size_t nPh = 0;
        for (const auto& p : parts) nPh += p.ph.size();
        phF.reserve(nPh);
        for (auto& p : parts){phF.insert(phF.end(), p.ph.begin(), p.ph.end()); std::vector<double>().swap(p.ph); aF += p.a; q1 += p.q1; q2 += p.q2;}
        out.n[s] = phF.size();
        if (phF.size() < 10) continue;
        aF.smearBias = s == 0 ? 0.0 : smearBias; // the CE fit uses the true angle: no recon bias term
        const PFit uf = UnbinnedP(phF, aF, kBlockPhiLo, kBlockPhiHi, nullptr, true, &q1, &q2);
        const PSplit split = SplitPErr(uf); // same error split as the phi fit pages (SplitPErr)
        out.p[s] = uf.p; out.err[s] = uf.err; out.pRaw[s] = uf.pRaw;
        out.stat[s] = uf.errFit; // statistics: the likelihood (the spread of AP over the tracks is not a random error)
        out.biasSmear[s] = split.biasSmear; out.biasPhi[s] = split.biasPhi; // the known shifts of P, not in stat or syst
        out.syst[s] = split.syst;
    }
    return out;
}

// scan_stats.csv row for PlotBlockScan.cpp; signal = CE events (evClass 0, 1), background = non-CE
// PlotBlockScan.cpp reads 15 columns and 16-18 if present, so CE columns go after column 15
void WriteScanStats(const Recon& r, const Folder& f, const Counts& n, const SampleFits& s){
    const double quad = std::sqrt(s.stat[2] * s.stat[2] + s.syst[2] * s.syst[2]);
    if (s.n[2] >= 10 && std::fabs(s.err[2] - quad) > 0.01 * s.err[2]) printf("WARNING scan_stats errAll %.6f differs from sqrt(statAll^2 + systAll^2) %.6f by more than 1 percent (%s)\n", s.err[2], quad, f.statDir.c_str());
    std::ofstream scan(f.statDir + "/scan_stats.csv");
    scan.precision(10); // counts of millions and 250M neutrons stay whole numbers
    scan << "nBlocks,TotalNeutrons,PPValue,nCETrue,sAll,bAll,nS,nB,meanA,nFitCEMix,pCEMix,errCEMix,nFitAll,pAll,errAll,nFitCE,pCE,errCE,sCEOnly,nCEOnly,meanACEOnly,pRawAll,pRawCE,statAll,systAll,statCE,systCE,sigmaDPhi,nDPhi,biasSmearAll,biasPhiAll\n";
    const double sigmaDPhi = n.nD > 1 ? std::sqrt(std::max(0.0, n.sD2 / n.nD - (n.sD / n.nD) * (n.sD / n.nD))) : 0.0;
    scan << r.settings.at("nBlocks") << "," << r.settings.at("TotalNeutrons") << "," << r.settings.at("PPValue") << "," << r.ce.byEvent.size() << "," << n.sAll << "," << n.bAll << "," << n.nS << "," << n.nB << "," << Ratio(n.sumA, n.nA) << ","
         << s.n[1] << "," << s.p[1] << "," << s.err[1] << "," << s.n[2] << "," << s.p[2] << "," << s.err[2] << "," << s.n[0] << "," << s.p[0] << "," << s.err[0] << "," << n.s0All << "," << n.n0 << "," << Ratio(n.sumA0, n.nA0) << ","
         << s.pRaw[2] << "," << s.pRaw[0] << "," << s.stat[2] << "," << s.syst[2] << "," << s.stat[0] << "," << s.syst[0] << "," << sigmaDPhi << "," << n.nD << "," << s.biasSmear[2] << "," << s.biasPhi[2] << "\n";
}

// BDT cut with the smallest total recon P error (eAll), -1 without a fit
int BestBdtPlotMode(){
    int best = -1; double bestErr = 1e300;
    for (int j = 0; j < kBdtCuts; j++){
        CutRow row;
        if (!ReadCutRow(BdtStatDir(BdtCutValue(j)) + "/scan_stats.csv", row) || row.nFitAll < 10) continue; // no total recon fit
        if (row.eAll > 0 && row.eAll < bestErr){bestErr = row.eAll; best = j;}
    }
    return best < 0 ? -1 : kFirstBdtPlotMode + best;
}

// one total recon track for subsample and BG trials; ce: CE only
struct SubTrack {double ph, a, a1lo, a1hi, a2lo, a2hi, h1, h2; int ce;};

std::vector<SubTrack> TotalFitTracks(const Recon& r, const Folder& f){
    std::vector<SubTrack> all;
    for (const NewRow& x : r.rows){
        if (!f.InFit(x, 2)) continue;
        const AEffIn e = f.RowAEff(x);
        all.push_back({x.phiRelND * kDeg, e.a, e.a1lo, e.a1hi, e.a2lo, e.a2hi, e.r1 ? x.phHalf : NAN, e.r2 ? x.ph2Half : NAN, x.evClass == 0 ? 1 : 0});
    }
    return all;
}

// the tracks of one trial and what its fit needs
struct Trial {
    std::vector<double> ph; AMean a; PhiRange r1, r2; size_t ce = 0;
    void Add(const SubTrack& e){
        ph.push_back(e.ph); ce += e.ce;
        a.Add(e.a, e.a1lo, e.a1hi, e.a2lo, e.a2hi);
        if (std::isfinite(e.h1)) r1.Add(e.h1);
        if (std::isfinite(e.h2)) r2.Add(e.h2);
    }
    PFit Fit(double smearBias, bool parallel){
        a.smearBias = smearBias;
        return UnbinnedP(ph, a, kBlockPhiLo, kBlockPhiHi, nullptr, parallel, &r1, &r2);
    }
};

// SCAN_ONLY still writes the 100 random 50% subsample fits to subsamples.csv
void WriteSubsamples(const Recon& r, const Folder& f, double smearBias){
    const std::vector<SubTrack> all = TotalFitTracks(r, f);
    gSystem->mkdir((f.dir + "/2_phi_cosfit").c_str(), true);
    std::ofstream csv(f.dir + "/2_phi_cosfit/subsamples.csv");
    csv.precision(10);
    csv << "subsample,nAll,nCE,purity,P,err\n";
    if (all.size() < 10) return;
    // fits run serial, one per thread; csv rows stay in subsample order
    struct SubFit {PFit uf; size_t m = 0, ceS = 0;};
    std::vector<unsigned> ids(kNTrials); std::iota(ids.begin(), ids.end(), 0u);
    ROOT::TThreadExecutor exSub(NThreads());
    const auto fits = exSub.Map([&](unsigned s){
        std::vector<size_t> idx(all.size());
        for (size_t i = 0; i < idx.size(); i++) idx[i] = i;
        TRandom3 rng(12345 + 200 + s);
        for (size_t i = idx.size() - 1; i > 0; i--) std::swap(idx[i], idx[rng.Integer(i + 1)]);
        SubFit fit; fit.m = size_t(std::lround(0.5 * idx.size()));
        Trial t; t.ph.reserve(fit.m);
        for (size_t q = 0; q < fit.m; q++) t.Add(all[idx[q]]);
        fit.ceS = t.ce;
        fit.uf = t.Fit(smearBias, false);
        return fit;
    }, ids);
    for (int s = 0; s < kNTrials; s++) csv << s + 1 << "," << fits[s].m << "," << fits[s].ceS << "," << Ratio((double)fits[s].ceS, (double)fits[s].m) << "," << fits[s].uf.p << "," << fits[s].uf.err << "\n";
}

// avgcos and chi2_2d fits (PhiErrFits.h) with per track phi errors, CE (k = 0) and total (k = 2)
void DrawPhiErrPages(const Recon& r, const Folder& f, int k, double smearBias, const Budget& budget){
    std::vector<PhiTrackIn> trk; AMean aM, aCE; // A of the CE fit at the true angle
    for (const NewRow& x : r.rows){
        if (!f.InFit(x, k)) continue;
        const AEffIn e = f.RowAEff(x);
        aM.Add(e.a, e.a1lo, e.a1hi, e.a2lo, e.a2hi);
        double b = 0, dT = 0; bool hasT = false;
        if (std::isfinite(x.phiRelN)) b = std::fabs(std::remainder((x.phiRelND - x.phiRelN), 2.0 * M_PI));
        const long j = x.evClass == 0 ? r.ce.Find(x.eventID) : -1;
        if (j >= 0){hasT = true; dT = x.phiRelND * kDeg - r.ce.cols[1][j]; if (k == 0) aCE.Add(r.ce.cols[3][j]);}
        trk.push_back({x.phiRelND * kDeg, x.thetaRelND * kDeg, e.a, std::isfinite(x.phHalf) ? x.phHalf : 0.0, b, dT, hasT});
    }
    if (trk.size() < 10) return;
    aM.smearBias = smearBias;
    const double A0 = k == 0 ? aCE.Corrected() : aM.Corrected(), errA = k == 0 ? aCE.Err() : aM.Err(), pTrue = r.settings.at("PPValue");
    const double syst = f.mega && !f.ownP && k == 2 ? budget.syst : NAN;
    const std::string what = std::string(SampleName(k)) + " at the recon block angle" + f.cutText; // cutText starts with ", "
    const std::string base = Form("%s/2_phi_cosfit/%d_phiBlock_cosfit_%s", f.dir.c_str(), k + 1, SampleFile(k));
    Chi2CellPages(trk, base + "_chi2_2d.pdf", what, A0, errA, pTrue, syst);
    AvgCosPages(trk, base + "_avgcos.pdf", what, A0, errA, pTrue, syst, budget.p);
}

// the rows of one fit sample, found on all the threads (MapRows, in row order)
std::vector<std::vector<Long64_t>> SampleRows(const Recon& r, const Folder& f, int sample){
    return MapRows(r.n, [&](Long64_t a, Long64_t z){
        std::vector<Long64_t> v;
        for (Long64_t i = a; i < z; i++) if (f.InFit(r.rows[i], sample)) v.push_back(i);
        return v;
    });
}

// columns kept in memory so PhiCosFit does not reread the tree
std::vector<std::vector<double>> FitColumns(const Recon& r, const std::vector<std::vector<Long64_t>>& sampleRows){
    std::vector<std::vector<double>> cols(8);
    size_t n = 0; for (const auto& v : sampleRows) n += v.size();
    for (auto& col : cols) col.reserve(n);
    for (const auto& v : sampleRows) for (const Long64_t i : v){
        const NewRow& x = r.rows[i];
        cols[0].push_back(x.phiRelND * kDeg); cols[1].push_back(x.thetaRelND * kDeg);
        cols[2].push_back(x.thMin); cols[3].push_back(x.thMax); cols[4].push_back(x.phHalf);
        cols[5].push_back(x.th2Min); cols[6].push_back(x.th2Max); cols[7].push_back(x.ph2Half);
    }
    return cols;
}

void FitAtBlockAngle(const Recon& r, const std::vector<std::vector<double>>& cols, const std::string& hist, const std::string& title, const std::string& path, int color, double smearBias, const std::string& budgetText){
    PhiCosFit(&r.c, nullptr, "phiRelNDdeg", "thetaDeg", "", hist, title, path, {}, "", {"rThMin", "rThMax", "rPhHalf"}, {"r2ThMin", "r2ThMax", "r2PhHalf"}, color, smearBias, kNPhiBins, budgetText, &cols);
}

// prints moment estimator P for physics list vs block phi and A, to show where P drops
void PrintCePDrop(const Recon& r, const Folder& f, const std::vector<std::vector<Long64_t>>& ceRows){
    double sc[4] = {0, 0, 0, 0}, sd[4] = {0, 0, 0, 0}, cDphi = 0, nM = 0;
    for (const auto& v : ceRows) for (const Long64_t i : v){
        const NewRow& x = r.rows[i];
        const long j = r.ce.Find(x.eventID);
        if (j < 0) continue;
        const double phP = r.ce.cols[1][j] * M_PI / 180, phB = x.phiRelND, aP = r.ce.cols[3][j], aB = f.RowAEff(x).a;
        cDphi += std::cos(phB - phP); nM++;
        const double cP = std::cos(phP), cB = std::cos(phB);
        sc[0] += cP; sd[0] += aP * cP * cP; sc[1] += cB; sd[1] += aB * cB * cB; sc[2] += cB; sd[2] += aP * cB * cB; sc[3] += cP; sd[3] += aB * cP * cP;
    }
    if (nM > 0) printf(">>> CE P drop (%s, %.0f CE tracks of the fit): moment estimator P physics phi + physics A %.4f | block phi + block A %.4f | block phi + physics A %.4f | physics phi + block A %.4f, mean cos(block phi - physics phi) %.4f\n", f.cutText.c_str(), nM, sc[0] / sd[0], sc[1] / sd[1], sc[2] / sd[2], sc[3] / sd[3], cDphi / nM);
}

// CE recon protons at block angle and block theta A_eff (middle of the three P fits)
int FitCeAtBlockAngle(const Recon& r, const Folder& f, double smearBias){
    const auto ceRows = SampleRows(r, f, 0);
    const auto cols = FitColumns(r, ceRows);
    PrintCePDrop(r, f, ceRows);
    if (cols[0].size() < 10) return 0;
    FitAtBlockAngle(r, cols, Form("hPhiNew_%d_ceblock", f.mode),
                    std::string(SampleName(0)) + ", RECONPHIBL_ESTNEU Distribution, at the recon block angle in the est neutron frame, A_{eff} at the recon block #theta" + f.cutText,
                    f.dir + "/2_phi_cosfit/6_phiBlock_cosfit_CE_blockangle.pdf", ClassColor(0), smearBias, std::string());
    return 1;
}

// CE recon events at true CE angle: phi, theta, LastAP
void FitCeAtTrueAngle(const Recon& r, const Folder& f, const std::string& hist, const std::string& path){
    std::vector<std::vector<double>> cols(3);
    for (const NewRow& x : r.rows){
        if (!f.InFit(x, 0)) continue;
        const long j = r.ce.Find(x.eventID);
        if (j < 0) continue; // no carbon-block CE row for this event
        for (int q = 0; q < 3; q++) cols[q].push_back(r.ce.cols[q + 1][j]);
    }
    PhiCosFit(&r.c, nullptr, "CEPhiNeuTrue", "CEThetaNeuTrue", "", hist,
              std::string(SampleName(0)) + ", CEPHI_NEUFRAME Distribution, the actual CE angle, A_{eff} from the CE #theta and LastAP" + f.cutText, path,
              {}, "LastAP", {}, {}, ClassColor(0), 0, kNPhiBins, "", &cols);
}

struct Spread {double lo, hi, mean = 0, rms = 0;};

Spread Describe(const std::vector<double>& v){
    Spread s; s.lo = s.hi = v[0];
    for (const double x : v){s.lo = std::min(s.lo, x); s.hi = std::max(s.hi, x); s.mean += x / v.size();}
    for (const double x : v) s.rms += (x - s.mean) * (x - s.mean);
    s.rms = v.size() > 1 ? std::sqrt(s.rms / (v.size() - 1)) : 0;
    return s;
}

double Padding(double lo, double hi, double flat){return 0.1 * (hi - lo > 0 ? hi - lo : flat);}

void StyleFilled(TH1D& h){h.SetStats(0); h.SetLineColor(ClassColor(2)); h.SetLineWidth(2); h.SetFillColorAlpha(ClassColor(2), 0.35); h.SetMinimum(0);}

// the phi histogram of one BG rejection trial with its fit
void DrawTrialPage(TCanvas& c, TH1D& h, const Trial& t, const PFit& fit, int s, const std::string& cutText, const std::string& head, double pFull, const std::string& path){
    c.Clear(); c.cd();
    c.SetLeftMargin(0.16); c.SetRightMargin(0.04); c.SetTopMargin(0.17); c.SetBottomMargin(0.13);
    h.SetStats(0); h.SetLineColor(ClassColor(2)); h.SetLineWidth(2); h.SetMinimum(0);
    h.SetTitle(Form("BG rejection, trial %d of %d (first %d shown, whole sample, no subsample), %s, RECONPHIBL_ESTNEU Distribution, %d phi bins of %.1f deg%s;RECONPHIBL_ESTNEU (degrees);Count", s + 1, kNTrials, kNShow, SampleName(2), kNPhiBins, 360.0 / kNPhiBins, cutText.c_str()));
    AddPhiBinErrors(&h, t.r1.RelErr()); // delta_phi (est neutron frame range) of the trial, in the bin error bars
    {double yTop = 0; for (int b = 1; b <= h.GetNbinsX(); b++) yTop = std::max(yTop, h.GetBinContent(b) + h.GetBinError(b)); h.SetMaximum(1.1 * yTop);} // the highest error bar, so none runs past the frame
    h.Draw("hist E"); // error bars sqrt(N) with delta_phi added in quadrature on every phi bin
    const double mean = h.GetEntries() / kNPhiBins;
    TF1 curve("fSubBgDrawNew", "[0] * (1 + [1] * [2] * [3] * cos(x * TMath::Pi() / 180))", 0, 360); // corrected P and A_eff, D the phi dilution: the curve stays on the data
    curve.SetParameters(mean, fit.p, t.a.Corrected(), fit.dil); curve.SetLineColor(kBlack); curve.SetLineStyle(2); curve.SetLineWidth(3); curve.Draw("same");
    TLine meanBin(0, mean, 360, mean); meanBin.SetLineStyle(3); meanBin.SetLineWidth(2); meanBin.Draw(); // dotted line at the mean bin content
    TLatex tx; tx.SetNDC(); tx.SetTextSize(0.026);
    tx.DrawLatex(0.18, 0.93, head.c_str());
    tx.DrawLatex(0.18, 0.895, Form("%.0f entries kept, %s = %.4f #pm %.4f,  P = %.3g #pm %.2g (without the rejection P = %.3g)", h.GetEntries(), AEffEq(), t.a.Corrected(), t.a.Err(), fit.p, fit.err, pFull));
    c.Modified(); c.Update();
    c.Print((path + (s == 0 ? "(" : "")).c_str());
}

// BG rejection trials: purity known to kBgPurErr; remove (1 - p) N random phi tracks, then fit
int BgRejectionTrials(const Recon& r, const Folder& f, double smearBias){
    const std::vector<SubTrack> all = TotalFitTracks(r, f);
    const double pTrue = r.settings.at("PPValue");
    size_t ceAll = 0; for (const SubTrack& e : all) ceAll += e.ce;
    const double purFull = Ratio((double)ceAll, (double)all.size());
    const double pFull = 0;
    std::ofstream subCsv(f.dir + "/2_phi_cosfit/subsamples.csv");
    subCsv.precision(10);
    subCsv << "subsample,nAll,nCE,purity,P,err\n";
    if (all.size() < 10) return 0;
    TCanvas& c = r.c;
    const double kBgPurErr = 0.05; // relative uniform error on the assumed purity
    const std::string path = f.dir + "/2_phi_cosfit/5_phiBlock_cosfit_all_bgrej_trials.pdf";
    std::ofstream csv(f.dir + "/2_phi_cosfit/bgrej_trials.csv"); csv.precision(10);
    csv << "trial,nAll,nCE,purity_real,purity_assumed,nRemoved,nKept,purity_after,P_plain,P_bgrej,err_bgrej\n";
    std::vector<double> pBg, purAfter, purAss;
    for (int s = 0; s < kNTrials; s++){
        const size_t m = all.size(); // the whole sample in every trial
        TRandom3 rng(98765 + s);
        const double pAss = std::min(1.0, std::max(0.05, purFull * (1 + rng.Uniform(-kBgPurErr, kBgPurErr))));
        const size_t nRem = std::min(m - 1, (size_t)std::lround((1 - pAss) * m));
        std::multiset<std::pair<double, size_t>> alive;
        size_t ceS = 0;
        for (size_t q = 0; q < m; q++){alive.insert({all[q].ph, q}); ceS += all[q].ce;}
        for (size_t j = 0; j < nRem; j++){
            const double u = 360.0 * rng.Rndm();
            const auto it = alive.lower_bound({u, 0});
            const auto upIt = it == alive.end() ? alive.begin() : it;
            const auto dnIt = it == alive.begin() ? std::prev(alive.end()) : std::prev(it);
            auto circ = [&](double a){const double d = std::fabs(a - u); return std::min(d, 360.0 - d);};
            alive.erase(circ(upIt->first) < circ(dnIt->first) ? upIt : dnIt);
        }
        Trial t;
        TH1D h(Form("hPhiBgNew_%d", s), "", kNPhiBins, 0, 360);
        for (const auto& pr : alive){
            t.Add(all[pr.second]);
            h.Fill(all[pr.second].ph);
        }
        const PFit fit = t.Fit(smearBias, true);
        pBg.push_back(fit.p); purAss.push_back(pAss); purAfter.push_back(Ratio((double)t.ce, (double)alive.size()));
        csv << s + 1 << "," << m << "," << ceS << "," << purFull << "," << pAss << "," << nRem << "," << alive.size() << "," << purAfter.back() << "," << pFull << "," << fit.p << "," << fit.err << "\n";
        if (s >= kNShow) continue;
        const std::string head = Form("BG rejection, %zu random phi tracks removed of %zu (assumed purity %.3f, real purity %.3f, %.3f after the removal)", nRem, m, pAss, purFull, purAfter.back());
        DrawTrialPage(c, h, t, fit, s, f.cutText, head, pFull, path);
    }

    // P histogram
    c.Clear(); c.cd();
    c.SetLeftMargin(0.12); c.SetRightMargin(0.04); c.SetTopMargin(0.17); c.SetBottomMargin(0.12);
    const Spread p = Describe(pBg);
    const double lo = std::min(p.lo, std::min(pFull, pTrue)), hi = std::max(p.hi, std::max(pFull, pTrue));
    const double pad = Padding(lo, hi, 0.1);
    TH1D hP("hSubPBgNew", Form("P after the BG rejection, %d trials on the whole sample, %s%s;Polarization fit P;Trials", kNTrials, SampleName(2), f.cutText.c_str()), 50, lo - pad, hi + pad);
    for (const double v : pBg) hP.Fill(v);
    StyleFilled(hP); hP.SetMaximum(1.3 * hP.GetMaximum());
    hP.Draw("hist");
    TLine lFull(pFull, 0, pFull, hP.GetMaximum()); lFull.SetLineColor(ClassColor(2)); lFull.SetLineWidth(3); lFull.Draw();
    TLine lTrue(pTrue, 0, pTrue, hP.GetMaximum()); lTrue.SetLineStyle(3); lTrue.SetLineWidth(3); lTrue.Draw();
    TLatex tp; tp.SetNDC(); tp.SetTextSize(0.026);
    tp.DrawLatex(0.14, 0.93, "solid line = P of the whole sample without the rejection, dotted black = true P (PPValue)");
    tp.DrawLatex(0.14, 0.89, Form("with BG rejection mean %.3g, RMS %.2g; without it %.3g; purity known to +-%.0f%% of itself (uniform)", p.mean, p.rms, pFull, 100 * kBgPurErr));
    c.Modified(); c.Update();
    c.Print(path.c_str());

    // assumed purity (filled), after rejection (dashed), real purity (line)
    c.Clear(); c.cd();
    const Spread ass = Describe(purAss), after = Describe(purAfter);
    const double qlo = std::min(purFull, std::min(ass.lo, after.lo)), qhi = std::max(purFull, std::max(ass.hi, after.hi));
    const double qpad = Padding(qlo, qhi, 0.01);
    {
        TH1D hAss("hSubPurBgNew", Form("assumed purity of %d trials on the whole sample, %s%s;purity (CE recon / all recon tracks);Trials", kNTrials, SampleName(2), f.cutText.c_str()), 50, qlo - qpad, qhi + qpad);
        TH1D hAfter("hSubPurAfterNew", "", 50, qlo - qpad, qhi + qpad);
        for (const double v : purAss) hAss.Fill(v);
        for (const double v : purAfter) hAfter.Fill(v);
        StyleFilled(hAss); hAss.SetMaximum(1.3 * std::max(hAss.GetMaximum(), hAfter.GetMaximum()));
        hAfter.SetStats(0); hAfter.SetLineColor(kBlack); hAfter.SetLineWidth(2); hAfter.SetLineStyle(2);
        hAss.Draw("hist"); hAfter.Draw("hist same");
        TLine lReal(purFull, 0, purFull, hAss.GetMaximum()); lReal.SetLineColor(ClassColor(2)); lReal.SetLineWidth(3); lReal.Draw();
        TLatex tq; tq.SetNDC(); tq.SetTextSize(0.026);
        tq.DrawLatex(0.14, 0.93, "filled = assumed purity of the trial, dashed = purity after the random phi tracks are removed, solid line = real purity of the whole sample");
        tq.DrawLatex(0.14, 0.89, Form("real purity %.3f; assumed mean %.3f, RMS %.3f; after the rejection mean %.3f, RMS %.3f", purFull, ass.mean, ass.rms, after.mean, after.rms));
        c.Modified(); c.Update();
        c.Print(path.c_str());
        c.Clear(); c.cd();
    }

    // last page: P with the BG rejection against the assumed purity of each trial
    TH2D hPQ("hSubPurPNew", Form("P with the BG rejection against the assumed purity, %d trials on the whole sample, %s%s;assumed purity (CE recon / all recon tracks);Polarization fit P", kNTrials, SampleName(2), f.cutText.c_str()), 50, qlo - qpad, qhi + qpad, 50, lo - pad, hi + pad);
    for (size_t i = 0; i < pBg.size(); i++) hPQ.Fill(purAss[i], pBg[i]);
    hPQ.SetStats(0); hPQ.SetMarkerStyle(20); hPQ.SetMarkerColor(ClassColor(2)); hPQ.SetMarkerSize(0.8);
    hPQ.Draw("scat");
    TLine lq(qlo - qpad, pTrue, qhi + qpad, pTrue); lq.SetLineStyle(3); lq.SetLineWidth(3); lq.Draw();
    c.Modified(); c.Update();
    c.Print((path + ")").c_str());
    c.Clear(); c.SetLeftMargin(0.13); c.SetRightMargin(0.30); c.SetTopMargin(0.1); c.SetBottomMargin(0.13);
    return kNShow + 3;
}

// phi fits (PhiCosFit) at block angle: CE and CE + CE mix; megaCut adds total recon and matrices
int FitFolder(const Recon& r, const Folder& f, std::vector<int>& modes){
    TCanvas& c = r.c;
    int made = 0;
    if (!f.bdtMode || f.bdtFull) gSystem->mkdir((f.dir + "/2_phi_cosfit").c_str(), true);
    c.SetLogy(false); // the canvas still has the log scale of the plot before
    gStyle->SetOptStat(1111); gStyle->SetOptFit(11); // unbinned fit has no chi2; PhiCosFit needs a stats box
    // CE sample is fitted at the true CE angle and LastAP; smearBias applies to the two recon fits only
    double smearBias = 0;
    const Budget budget = f.mega && !f.ownP ? ReadBudget() : Budget(); // the budget is the one of 8_megaCutTube: 7_megaCutClean shows the P of its own fit
    if (r.ce.tree){
        smearBias = SmearBias(r, f);
        if (f.mega && !r.scanOnly) made += DrawMatrices(r, f);
    }
    const Counts counts = CountTracks(r, f);
    const SampleFits fits = FitSamples(r, f, smearBias);
    WriteScanStats(r, f, counts, fits);
    if (f.mode == kFirstBdtPlotMode - 1 && !r.scanOnly){ // every BDT cut is scanned: the best one gets its fit pdfs
        const int best = BestBdtPlotMode();
        if (best >= 0) modes.push_back(best);
    }
    if (r.scanOnly && f.mega && !f.bdtMode) WriteSubsamples(r, f, smearBias);
    if (r.scanOnly || (f.bdtMode && !f.bdtFull)) return made; // the plots below are not wanted
    made += FitCeAtBlockAngle(r, f, smearBias);
    for (int k = 0; k < (f.mega || f.bdtFull ? 3 : 2); k++){
        if (k != 1) DrawPhiErrPages(r, f, k, smearBias, budget);
        const std::string hist = Form("hPhiNew_%d_%d", f.mode, k), pdf = Form("%s/2_phi_cosfit/%d_phiBlock_cosfit_%s.pdf", f.dir.c_str(), k + 1, SampleFile(k));
        made++;
        if (k == 0 && r.ce.tree){
            FitCeAtTrueAngle(r, f, hist, pdf);
            continue;
        }
        const auto cols = FitColumns(r, SampleRows(r, f, k));
        FitAtBlockAngle(r, cols, hist, std::string(SampleName(k)) + ", RECONPHIBL_ESTNEU Distribution, A_{eff} at the recon block #theta" + f.cutText, pdf, ClassColor(k), smearBias, f.mega && !f.ownP && k == 2 ? budget.text : std::string());
        if (k == 2 && !f.bdtMode) made += BgRejectionTrials(r, f, smearBias);
    }
    gStyle->SetOptStat(0);
    return made;
}

// CE fraction of recon events per bin of total ZDC KE, binomial errors
void DrawKeFraction(const Recon& r, const Folder& f, int number){
    constexpr int nb = 60;
    const double kLo = f.ke80 ? f.keCut : 0.0, kHi = r.keAxisMax;
    TCanvas& c = r.c;
    struct FracPart {std::vector<double> ce, mix, all;};
    const auto parts = MapRows(r.n, [&](Long64_t a, Long64_t z){
        FracPart p; p.ce.assign(nb, 0.0); p.mix.assign(nb, 0.0); p.all.assign(nb, 0.0);
        for (Long64_t i = a; i < z; i++){
            const NewRow& row = r.rows[i];
            if (!KnownClass(row) || !f.Passes(row)) continue;
            const double x = row.zdcKEAllD;
            if (!std::isfinite(x) || x < kLo || x >= kHi) continue;
            const int bin = std::min(nb - 1, (int)((x - kLo) / (kHi - kLo) * nb));
            p.all[bin]++;
            if (row.evClass == 0) p.ce[bin]++;
            if (row.evClass <= 1) p.mix[bin]++;
        }
        return p;
    });
    TH1D* fr[2];
    for (int k = 0; k < 2; k++){fr[k] = new TH1D(Form("hRN_keFrac_%d_%d", f.mode, k), "", nb, kLo, kHi); fr[k]->SetLineColor(ClassColor(k)); fr[k]->SetLineWidth(2);}
    for (int j = 0; j < nb; j++){
        double ce = 0, mix = 0, all = 0;
        for (const auto& p : parts){ce += p.ce[j]; mix += p.mix[j]; all += p.all[j];}
        if (all <= 0) continue;
        const double f0 = ce / all, f1 = mix / all;
        fr[0]->SetBinContent(j + 1, f0); fr[0]->SetBinError(j + 1, std::sqrt(f0 * (1.0 - f0) / all));
        fr[1]->SetBinContent(j + 1, f1); fr[1]->SetBinError(j + 1, std::sqrt(f1 * (1.0 - f1) / all));
    }
    c.Clear(); c.SetLogy(false);
    const std::string path = Form("%s/%d_KEEndFraction.pdf", f.infoDir.c_str(), number);
    fr[1]->SetTitle(PlotTitle(path, "fraction of the recon events that are CE, per bin of the smeared total ZDC KE" + f.cutText + ";KE (MeV);fraction of the recon events in the bin").c_str());
    fr[1]->SetMinimum(0.0); fr[1]->SetMaximum(1.05);
    fr[1]->Draw("hist"); fr[0]->Draw("hist same"); // CE only on top, CE + CE mix behind
    TLegend leg(0.12, 0.78, 0.60, 0.90);
    StyleLegend(leg);
    leg.AddEntry(fr[0], "CE recon / total recon particles", "l");
    leg.AddEntry(fr[1], "CE + CE mix recon / total recon particles", "l");
    leg.Draw();
    c.SaveAs(path.c_str());
    for (int k = 0; k < 2; k++) delete fr[k];
}
}

void F9_PlotReconNew(){
    TTree* t = OpenCut("cuts/cut_angles_all.root", "AnglesRaw"); // the event columns (zdcKEAllD, nRecoEv, ...) are on its rows
    if (!t){Error("F9_PlotReconNew", "no cuts/cut_angles_all.root (run ReconAngleAll.cpp)"); return;}
    if (!t->GetBranch("nNucleusUsed")){Error("F9_PlotReconNew", "cut_angles_all.root has no nNucleusUsed (rerun ReconAngleAll.cpp)"); return;}
    if (!t->GetBranch("zdcKEAllD")){Error("F9_PlotReconNew", "cut_angles_all.root has no zdcKEAllD, the smeared total ZDC KE of the KE cut (rerun ReconAngleAll.cpp)"); return;}

    const double keAxisMax = 1.2 * ReadSettings().at("BeamKE"); // the KE axes run to 120% of the beam KE (settings.csv), so the plots follow the sim energy
    const std::vector<NewVar> vars = Variables(keAxisMax);

    gStyle->SetOptStat(0);
    TCanvas c("cReconNew", "", 900, 650);
    c.SetRightMargin(0.04);
    const Long64_t nEntries = t->GetEntries();
    // one MT read of the needed branches into memory, then all plots loop over it
    // F9_MEGACUT_ONLY=1: keep only 8_megaCutTube rows and folder, to fit huge runs in node memory
    const auto settings = ReadSettings(); // settings.csv of the sim, read once
    const bool megaOnly = EnvSet("F9_MEGACUT_ONLY");
    EventCut pre; // the cut of mode 102, applied to every row as it is read
    pre.ke = kMegaKePercent / 100.0 * settings.at("BeamKE"); pre.theta = true; pre.thLo = 0.0; pre.thHi = 1.0; pre.cleanTrack = true; pre.tubeMax = kMegaTubeMax; pre.minPlanes = MegaTubeMinPlanes(settings);
    ROOT::EnableImplicitMT(NThreads()); // implicit MT; NThreads() only returns the count
    const std::vector<double> bdtByEntry = ReadBdtScores(nEntries);
    const bool haveBdt = !bdtByEntry.empty();
    const int tmvaEvery = haveBdt ? BdtTrainPrescale() : 1;
    const bool haveShared = t->GetBranch("nSharedPlanes") != nullptr; // ReconAngleAll.cpp of this version; without it 7_megaCutClean is skipped
    std::vector<NewRow> rows = ReadRows(t, haveShared, bdtByEntry, megaOnly ? &pre : nullptr);
    if (megaOnly) printf(">>> F9_MEGACUT_ONLY: %zu of %lld rows pass the 8_megaCutTube cut\n", rows.size(), (long long)nEntries);
    else CountRecoPerEvent(rows);
    if (settings.count("PPValue")) gPTrue = settings.at("PPValue"); // the true P, for the pull on the phi fit pages
    const double apScale = settings.at("APScale");
    const bool scanOnly = EnvSet("SCAN_ONLY"); // write only cuts.txt and scan_stats.csv of every folder, no pdf (SubmitPlotNew.sh)
    const int maxPlanes = MaxTrackerHits(); // all planes of the stack, so extra trackers do not cut CE fits

    std::vector<int> modes = {0, 1, 2, 3, 4, 100};
    if (haveShared){ // megacut folders need nSharedPlanes from ReconAngleAll.cpp
        modes.push_back(102);
        modes.push_back(101);
    }
    if (haveBdt) for (int m = kFirstBdtMode; m < kFirstBdtPlotMode; m++) modes.push_back(m);
    if (megaOnly) modes = {102}; // only the rows of 8_megaCutTube are in memory

    const CeTruth ce = ReadCeTruth(); // does not depend on the folder, so it is read once
    const Recon r{rows, (Long64_t)rows.size(), ce, settings, c, apScale, keAxisMax, maxPlanes, tmvaEvery, scanOnly};
    int made = 0;
    for (size_t mi = 0; mi < modes.size(); mi++){ // FitFolder appends the BDT plot mode
        const Folder f = MakeFolder(modes[mi], r);
        gSystem->mkdir((f.bdtMode ? f.dir : f.infoDir).c_str(), true); gSystem->mkdir(f.statDir.c_str(), true); // the BDT folders have no variable plots, so no 1_additionalinfo
        {std::ofstream cutsTxt(f.statDir + "/cuts.txt"); cutsTxt << "Folder " << f.statDir << ": every recon track of cuts/cut_angles_all.root (AnglesRaw, one row per track the finder finds), cuts" << f.cutText << "\n";}
        const bool varPlots = !scanOnly && !f.bdtMode;
        if (varPlots){
            made += DrawVariables(r, f, vars);
            DrawParticleTypes(r, f, (int)vars.size() + 1);
            made++;
        }
        made += FitFolder(r, f, modes);
        if (varPlots){
            const int nFits = f.mega ? 3 : 2;
            DrawKeFraction(r, f, (int)vars.size() + nFits + 2);
            made++;
        }
    }
    printf(">>> F9_PlotReconNew: %d plots in plots/6_ReconNew_1 (1_noCuts, 2_KECUT%s, 3_ to 5_ one cut each, 7_megaCutClean, 8_megaCutTube)%s\n", made, Form("%.0f", kKeCutPercent), haveBdt ? ", BDT cut folders in plots/10_BDTcuts" : ", no cuts/tmva_scores.root so no BDT folders");
}
