#pragma once
#include <memory>
#include <TAxis.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TLatex.h>
#include <TLine.h>
#include <TTree.h>
#include <TGraph.h>
#include <TH1.h>

#include <TLegend.h>
#include <TList.h>
#include <TPaveStats.h>
#include <TPaveText.h>
#include <TSystem.h>
#include <TVirtualPad.h>

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <set>
#include <cctype>
#include <cmath>
#include <string>
#include <vector>
#include <thread>
#include <functional>
#include <numeric>
#include <cstdlib>
#include <sys/stat.h>
#include <TStyle.h>
#include <TROOT.h>
#include <TColor.h>

// resDRms (mm) stays a branch of AnglesRaw so it can be plotted; no residual cut anywhere

// Okabe-Ito color blind friendly colors: CE vermillion, all protons blue, all charged bluish green
// Functions, not globals: runtime-initialized globals fail on LCRC (Failed to materialize symbols)
inline int CbCE(){static const int c = TColor::GetColor(213, 94, 0); return c;}
inline int CbProton(){static const int c = TColor::GetColor(0, 114, 178); return c;}
inline int CbAll(){static const int c = TColor::GetColor(0, 158, 115); return c;}

// Plain Helvetica everywhere; a function, not a global initializer (ACLiC fails on LCRC)
inline void PlainFonts(){
    gStyle->SetTextFont(42); gStyle->SetStatFont(42); gStyle->SetLegendFont(42);
    gStyle->SetTitleFont(42, "XYZ"); gStyle->SetLabelFont(42, "XYZ"); gStyle->SetTitleFont(42, ""); // "": the pad title
}

// Beam mean p and KE (MeV) from settings.csv; older runs default to 25 GeV/c (KE 24078 MeV)
inline const std::map<std::string, double>& ReadSettings(const std::string& path); // defined below, its default path is added there
static const double kNeutronMass = 939.565;   // MeV
inline double BeamSetting(const char* name, double fallback){
    try {
        const auto s = ReadSettings("settings.csv");
        const auto it = s.find(name);
        if (it != s.end() && it->second > 0) return it->second;
    } catch (const std::exception&) {}
    if (std::string(name) == "BeamMomentum") std::fprintf(stderr, "Warning: no BeamMomentum in settings.csv, using the 25 GeV/c beam of the first runs\n");
    return fallback;
}
static const double kBeamMomentum = BeamSetting("BeamMomentum", 25000.0); // MeV/c
static const double kBeamKE = BeamSetting("BeamKE", std::sqrt(25000.0 * 25000.0 + kNeutronMass * kNeutronMass) - kNeutronMass); // MeV
static const double kBeamMomentumSD = BeamSetting("BeamMomentumSD", 0.0); // MeV/c, the spread of the beam momentum (/randGun/EnergySD), 0 without one

// Axis limits scale with the beam (theta ~ 1/p); t axes stay fixed
inline double KeAxisMax(){return std::ceil(1.2 * kBeamKE / 5000.0 - 1e-9) * 5000.0;} // MeV
inline double ThetaScale(){return 25000.0 / kBeamMomentum;}
inline double ThetaAxisMax(){return 2.3 * ThetaScale();} // deg

// Beam p uncertainty +-sdP as relative errors, fully correlated over events (MeV/c; model k per GeV)
static const double kAPA = 0.7079, kAPk = 0.3860;
inline double BeamTFrac(double pBeam, double sdP){return pBeam > 0 ? 2 * sdP / pBeam : 0;}
inline double BeamAFrac(double pBeam, double sdP){
    if (pBeam <= 0) return 0;
    const double k = kAPk / 1000.0; // per MeV
    const auto shape = [&](double p){return p * (1 - std::exp(-k * p));};
    return (shape(pBeam + sdP) - shape(std::max(pBeam - sdP, 0.0))) / (2 * shape(pBeam));
}
static const double kBeamTFrac = BeamTFrac(kBeamMomentum, kBeamMomentumSD);
static const double kBeamAFrac = BeamAFrac(kBeamMomentum, kBeamMomentumSD);

// Relative A_eff error from the model coefficient errors (A, k at both extremes, covariance unknown)
static const double kAPAErr = 0.0303, kAPkErr = 0.0523;
inline double ModelAFrac(double pBeam){
    if (pBeam <= 0) return 0;
    const double p = pBeam / 1000.0; // GeV/c
    const auto shape = [&](double a, double k){return a * (1 - std::exp(-k * p));};
    return (shape(kAPA + kAPAErr, kAPk + kAPkErr) - shape(kAPA - kAPAErr, kAPk - kAPkErr)) / (2 * shape(kAPA, kAPk));
}
static const double kModelAFrac = ModelAFrac(kBeamMomentum);

// Transverse t = (p_n sin(theta))^2 in GeV^2; theta rad, p_n in MeV
inline double TFromAngle(double pn, double theta){
    const double pT = pn * std::sin(theta) / 1000.0;
    return pT * pT;
}

// Same AP formula and sign as G4ChargeExchange.cc; pbeam MeV, t GeV^2, clamped at -1
inline double APFromT(double pbeam, double t, double apScale){
    return std::max(-1.0, apScale * -kAPA * (1 - std::exp(-kAPk * pbeam / 1000.0)) * std::sqrt(std::max(t, 0.0)));
}

// A_eff definition printed on plots (TLatex)
inline const char* AEffEq(){return "A_{avg}";}

// AP at a proton's own theta (deg): A_eff = mean of these over the protons of the fit
inline double AEffOfTheta(double thetaDeg, double apScale){
    return APFromT(kBeamMomentum, TFromAngle(kBeamMomentum, thetaDeg * TMath::Pi() / 180), apScale);
}

// A_eff at recon theta (deg) and its two est neutron range ends; r1, r2: range exists
struct AEffIn {double a, a1lo, a1hi, a2lo, a2hi; bool r1, r2;};
inline AEffIn AEffInOf(double thDeg, double th1Min, double th1Max, double th2Min, double th2Max, double apScale){
    const double a = AEffOfTheta(thDeg, apScale);
    const bool r1 = std::isfinite(th1Min) && std::isfinite(th1Max), r2 = std::isfinite(th2Min) && std::isfinite(th2Max);
    const auto end = [&](bool has, double th){return has ? AEffOfTheta(th, apScale) : a;};
    return AEffIn{a, end(r1, th1Min), end(r1, th1Max), end(r2, th2Min), end(r2, th2Max), r1, r2};
}

// settings.csv as name -> value; throws if missing or malformed
inline const std::map<std::string, double>& ReadSettings(const std::string& path = "settings.csv"){
    // memoised by path and mtime+size; reference valid until settings.csv changes
    static std::map<std::string, std::pair<std::pair<long long, long long>, std::map<std::string, double>>> memo;
    struct stat st;
    const bool haveStat = (::stat(path.c_str(), &st) == 0);
    const std::pair<long long, long long> stamp = haveStat ? std::make_pair((long long)st.st_mtime, (long long)st.st_size) : std::make_pair(-1LL, -1LL);
    if (haveStat){
        auto it = memo.find(path);
        if (it != memo.end() && it->second.first == stamp) return it->second.second;
    }
    std::ifstream in(path);
    std::string names, values;
    if (!std::getline(in, names) || !std::getline(in, values))
        throw std::runtime_error("cannot read " + path + " (copy it from the sim's root/<folder>/ next to the ROOT files)");
    std::map<std::string, double> settings;
    std::istringstream nameStream(names), valueStream(values);
    std::string name, value;
    while (std::getline(nameStream, name, ',') && std::getline(valueStream, value, ',')){
        if (!name.empty() && name[0] == '#') name.erase(0, 1); // # marks a default value, the name is the same
        settings[name] = std::stod(value);
    }
    if (settings.empty()) throw std::runtime_error(path + " has no settings");
    auto& entry = memo[path]; // also without a stat (stamp -1: never a hit), so there is always an entry to refer to
    entry = {stamp, std::move(settings)};
    return entry.second;
}

// One row of scan_stats.csv
struct CutRow {double totN = 0, meanA = 0, cut = 0, ppv = 0, sAll = 0, bAll = 0, nS = 0, nB = 0, nFitMix = 0, pMix = 0, eMix = 0, nFitAll = 0, pAll = 0, eAll = 0, nFitCE = 0, pCE = 0, eCE = 0;};

// columns: nBlocks,TotalNeutrons,PPValue,nCETrue,sAll,bAll,nS,nB,meanA,nFitCEMix,pCEMix,errCEMix,nFitAll,pAll,errAll,nFitCE,pCE,errCE
inline bool ReadCutRow(const std::string& file, CutRow& r){
    std::ifstream in(file);
    std::string head, line;
    if (!in || !std::getline(in, head) || !std::getline(in, line)) return false;
    std::vector<double> v;
    std::stringstream ss(line);
    std::string tok;
    while (std::getline(ss, tok, ',')) v.push_back(std::atof(tok.c_str()));
    if (v.size() < 21) return false; // fewer: csv of an older F9_PlotReconNew.cpp
    r.totN = v[1]; r.ppv = v[2]; r.bAll = v[5]; r.nB = v[7];
    r.nFitMix = v[9]; r.pMix = v[10]; r.eMix = v[11]; r.nFitAll = v[12]; r.pAll = v[13]; r.eAll = v[14];
    r.nFitCE = v[15]; r.pCE = v[16]; r.eCE = v[17];
    r.sAll = v[18]; r.nS = v[19]; r.meanA = v[20]; // signal here is CE only tracks (evClass 0): sAll, nS, meanA hold those values
    return true;
}

// zlib 6; the algorithm member type differs between ROOT 6.32 (LCRC) and 6.38 (Mac)
template <class Options> void SetZlib6(Options& o){o.fCompressionAlgorithm = static_cast<decltype(o.fCompressionAlgorithm)>(ROOT::RCompressionSetting::EAlgorithm::kZLIB); o.fCompressionLevel = 6;}
// MaxTrackerHits reads settings.csv: call once outside event loops
inline bool EvenHits(int n, int maxHits){return n >= 2 && n <= maxHits && n % 2 == 0;}

// Whole-event cuts of F9, shared with PErrorBudget.cpp; ke MeV (<0 off), theta deg
// cleanTrack: 7_megaCutClean per track rule; tubeMax mm (<0 off): 8_megaCutTube radius cut
constexpr double kMegaTubeMax = 0.275; // mm
// Planes >= nAdditionalTrackers + 3 drops last-block tracks, whose radius sits on the 0.275 mm edge
inline int MegaTubeMinPlanes(const std::map<std::string, double>& settings){return (int)std::lround(settings.at("nAdditionalTrackers")) + 3;}
struct EventCut {double ke = -1, thLo = 0, thHi = 1, tubeMax = -1; bool even = false, theta = false, avgOne = false, firstTrack = false, cleanTrack = false; int maxPlanes = 0, minPlanes = 0;};
inline bool PassEventCut(const EventCut& c, double zdcKEAllD, int nPlanesUsed, int nRecoEv, double thetaDeg, int nPlanesHit, int nTrackerHits, int nSharedPlanes = 0, double tubeRadius = 0){
    if (c.cleanTrack && (nSharedPlanes != 0 || nPlanesUsed < 3)) return false; // cleanTrack: 1 hit on each of the track's planes; track count is firstTrack
    if (c.ke >= 0 && !(std::isfinite(zdcKEAllD) && zdcKEAllD > c.ke)) return false;
    if (c.even && !EvenHits(nPlanesUsed, c.maxPlanes)) return false;
    if (c.theta && !(thetaDeg >= c.thLo && thetaDeg <= c.thHi)) return false;
    if (c.avgOne && !(nPlanesHit > 0 && nTrackerHits == nPlanesHit)) return false;
    if (c.firstTrack && (nPlanesUsed < 3 || nRecoEv != 1)) return false; // no 2 plane tracks (two points always fit a line), only events with 1 recon track
    if (c.minPlanes > 0 && nPlanesUsed < c.minPlanes) return false; // 8_megaCutTube: MegaTubeMinPlanes
    if (c.tubeMax >= 0 && !(tubeRadius <= c.tubeMax)) return false;
    return true;
}

// ImplicitMT threads: env ANA_NTHREADS, else hardware count
inline unsigned NThreads(){
    static const bool fonts = (PlainFonts(), true); (void)fonts; // first call sets the fonts of every plot
    if (const char* e = std::getenv("ANA_NTHREADS")){
        const long v = std::atol(e);
        if (v > 0) return (unsigned)v;
    }
    const unsigned h = std::thread::hardware_concurrency();
    return h ? h : 1;
}

// f(lo, hi) over 256 fixed ranges of [0, n) in parallel, results in order; f only reads shared data
#include <ROOT/TThreadExecutor.hxx>
template <class F>
inline auto MapRows(Long64_t n, F f) -> std::vector<decltype(f(Long64_t(0), Long64_t(0)))>
{
    const unsigned nChunk = 256;
    std::vector<unsigned> ids(nChunk);
    std::iota(ids.begin(), ids.end(), 0u);
    static ROOT::TThreadExecutor ex(NThreads()); // one pool for the whole macro: UnbinnedPFromCos calls MapRows once per Newton step
    return ex.Map([&](unsigned c){return f(n * c / nChunk, n * (c + 1) / nChunk);}, ids);
}

// Rows collected per slot, one vector per column; all columns stay row-aligned
#include <ROOT/RVec.hxx>
#include <ROOT/RDataFrame.hxx>
using RowCols = std::vector<std::vector<double>>;
inline void RowsAppend(RowCols& acc, const ROOT::RVecD& v){
    if (acc.size() < v.size()) acc.resize(v.size());
    for (size_t c = 0; c < v.size(); c++) acc[c].push_back(v[c]);
}
inline void RowsMerge(std::vector<RowCols>& slots){
    RowCols& dst = slots[0];
    size_t ncol = 0; for (auto& s : slots) ncol = std::max(ncol, s.size());
    dst.resize(ncol);
    for (size_t c = 0; c < ncol; c++){
        size_t tot = 0; for (auto& s : slots) if (c < s.size()) tot += s[c].size();
        dst[c].reserve(tot);
        for (size_t i = 1; i < slots.size(); i++) if (c < slots[i].size()){
            dst[c].insert(dst[c].end(), slots[i][c].begin(), slots[i][c].end());
            std::vector<double>().swap(slots[i][c]); // clear() would keep the capacity
        }
    }
}

// rdfentry_ is wrong under implicit MT on multi-cluster trees: use WithEntryNumber
inline bool MultiCluster(TTree* t){
    auto it = t->GetClusterIterator(0);
    const Long64_t n = t->GetEntries();
    return n > 0 && it.Next() < n && it.Next() < n; // a second cluster starts before the last entry
}
// Exact "entryNo" column under MT (per file for TChain); call after EnableImplicitMT, nSlots = GetNSlots()
// The counter must see every row, so it is forced by a Filter before any caller Filter
inline ROOT::RDF::RNode WithEntryNumber(ROOT::RDF::RNode df, unsigned nSlots){
    auto count = std::make_shared<std::vector<Long64_t>>(std::max(1u, nSlots) + 1, 0);
    return df.DefinePerSample("entryNo_b", [count](unsigned slot, const ROOT::RDF::RSampleInfo& s){(*count)[slot] = 0; return (Long64_t)s.EntryRange().first;})
             .DefineSlot("entryNo", [count](unsigned slot, Long64_t first){return (ULong64_t)(first + (*count)[slot]++);}, {"entryNo_b"})
             .Filter([](ULong64_t){return true;}, {"entryNo"});
}

// z (mm) of blocks and tracker planes, mirrors 2construction.cc; needs stackSpread (1 or 3)
struct StackLayout {std::vector<double> blockZ, planeZ; double zdcFront = 7700.0;}; // zdcFront: z (mm) of the ZDC front face
inline StackLayout StackZ(const std::map<std::string, double>& s){
    const int nBlocks = (int)std::lround(s.at("nBlocks"));
    const double dzMm = s.at("dz") * 1000.0;
    const long spread = s.count("stackSpread") ? std::lround(s.at("stackSpread")) : 0;
    if (spread != 1 && spread != 3) throw std::runtime_error("StackZ: settings.csv needs stackSpread 1 or 3");
    const double zdcFrontMm = spread == 3 ? s.at("zdcFrontZ") * 1000.0 : 7700.0, pitch = zdcFrontMm / (nBlocks + 1);
    const double firstFaceMm = spread == 3 ? zdcFrontMm - s.at("blockRegion") * 1000.0 + s.at("firstBlockZ") * 1000.0 : 0.0;
    const double spacing = nBlocks > 0 ? (zdcFrontMm - firstFaceMm) / nBlocks : 0.0;
    const double halfBlock = s.at("CarbonThickness") * 1000.0 / 2.0;
    const double offset = halfBlock + dzMm + 0.25; // block centre to tracker centre: half block + gap + half tracker (0.5 mm)
    StackLayout sp; sp.zdcFront = zdcFrontMm;
    // nAdditionalTrackers: extra planes between a block's rear plane and the next plane; 0 if unset
    const int nAdd = s.count("nAdditionalTrackers") ? (int)std::lround(s.at("nAdditionalTrackers")) : 0;
    const double zdcPlane = zdcFrontMm - dzMm - 0.25;
    const auto blockCentre = [&](int i){return spread == 3 ? firstFaceMm + i * spacing + halfBlock : (i + 1) * pitch;};
    for (int i = 0; i < nBlocks; i++){
        const double zc = blockCentre(i);
        sp.blockZ.push_back(zc);
        if (i > 0) sp.planeZ.push_back(zc - offset);
        sp.planeZ.push_back(zc + offset);
        const double zFrom = zc + offset, zTo = (i + 1 < nBlocks) ? blockCentre(i + 1) - offset : zdcPlane;
        for (int k = 1; k <= nAdd; k++) sp.planeZ.push_back(zFrom + (zTo - zFrom) * k / (nAdd + 1));
    }
    sp.planeZ.push_back(zdcPlane);
    return sp;
}

// Tracker planes in the run: nBlocks * (2 + nAdditionalTrackers)
inline int MaxTrackerHits(){return (int)StackZ(ReadSettings()).planeZ.size();}

// theta, phi (rad, phi in [0, 2 pi)) of p in the frame with n along z; no unit length needed
inline void RelToDir(const double p[3], const double n[3], double& theta, double& phi){
    const double pn = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]), nn = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    const double px = p[0] / pn, py = p[1] / pn, pz = p[2] / pn, nz = n[2] / nn, s = std::hypot(n[0], n[1]) / nn; // s = sin of the rotation angle, nz its cosine
    double qx = px, qy = py, qz = pz;
    if (s > 1e-12) {
        const double kx = n[1] / nn / s, ky = -n[0] / nn / s; // unit axis (n x z) / |n x z|, no z component
        const double kdotp = kx * px + ky * py;
        qx = px * nz + (ky * pz) * s + kx * kdotp * (1.0 - nz);
        qy = py * nz + (-kx * pz) * s + ky * kdotp * (1.0 - nz);
        qz = pz * nz + (kx * py - ky * px) * s;
    }
    theta = std::atan2(std::hypot(qx, qy), qz);
    phi = std::atan2(qy, qx); if (phi < 0) phi += 2.0 * M_PI;
}

// Proton (lab th, ph, rad) relative to the TRUE neutron: CETHETA_NEUFRAME, CEPHI_NEUFRAME
inline void CEAnglesNeu(double th, double ph, double nx, double ny, double nz, double& theta, double& phi){
    const double p[3] = {std::sin(th) * std::cos(ph), std::sin(th) * std::sin(ph), std::cos(th)}, n[3] = {nx, ny, nz};
    RelToDir(p, n, theta, phi);
}
inline double CEAngleNeu(double th, double ph, double nx, double ny, double nz, bool wantPhi){
    double t = 0, f = 0; CEAnglesNeu(th, ph, nx, ny, nz, t, f);
    return wantPhi ? f : t;
}
inline double CEThetaNeu(double th, double ph, double nx, double ny, double nz){return CEAngleNeu(th, ph, nx, ny, nz, false);}
inline double CEPhiNeu(double th, double ph, double nx, double ny, double nz){return CEAngleNeu(th, ph, nx, ny, nz, true);}

// CE selection: vertex inside a carbon block (tracker silicon excluded)
inline std::string CarbonCeCut(){
    static std::string memo; static std::map<std::string, double> memoSettings;
    const auto s = ReadSettings();
    if (!memo.empty() && s == memoSettings) return memo;
    memoSettings = s;
    const double halfMm = s.at("CarbonThickness") * 1000.0 / 2.0;
    const StackLayout lay = StackZ(s);
    std::string windows;
    for (const double zc : lay.blockZ){
        char w[96]; std::snprintf(w, sizeof w, "%s(fZ>%.3f && fZ<%.3f)", windows.empty() ? "" : " || ", zc - halfMm, zc + halfMm);
        windows += w;
    }
    char zdc[48]; std::snprintf(zdc, sizeof zdc, "%.3f", lay.zdcFront);
    memo = std::string("didChargeExchange>0 && fZ<") + zdc + " && (" + windows + ")";
    return memo;
}

// title is "title;xaxis;yaxis"; number prefix comes from the file name (1_1_xy.pdf -> 1.1)
inline std::string PlotTitle(const std::string& path, const std::string& title){
    std::string file = path.substr(path.find_last_of('/') + 1);
    std::string num;
    for (size_t i = 0; i < file.size() && std::isdigit((unsigned char)file[i]); ){
        size_t j = i;
        while (j < file.size() && std::isdigit((unsigned char)file[j])) j++;
        num += (num.empty() ? "" : ".") + file.substr(i, j - i);
        i = (j + 1 < file.size() && file[j] == '_') ? j + 1 : file.size();
    }
    std::string out = num.empty() ? "" : num + ". ";
    size_t start = 0;
    for (bool first = true; start <= title.size(); first = false){
        size_t end = title.find(';', start);
        if (end == std::string::npos) end = title.size();
        size_t a = title.find_first_not_of(' ', start), b = title.find_last_not_of(' ', end ? end - 1 : 0);
        std::string seg = (a == std::string::npos || a >= end) ? "" : title.substr(a, b - a + 1);
        out += (first ? "" : ";") + seg;
        start = end + 1;
    }
    return out;
}

// Seed from median and IQR, then refit around the mean until it settles
inline void DrawFitTails(TH1* h, TF1* f){
    double lo = f->GetXmin(), hi = f->GetXmax();
    auto tail = [&](double a, double b, const char* tag){
        if (b <= a) return;
        TF1* t = (TF1*)f->Clone(Form("%s_%s", f->GetName(), tag));
        t->SetRange(a, b);
        t->SetLineStyle(kDotted);
        t->SetLineColor(f->GetLineColor());
        h->GetListOfFunctions()->Add(t);
    };
    tail(h->GetXaxis()->GetXmin(), lo, "tailLo");
    tail(hi, h->GetXaxis()->GetXmax(), "tailHi");
}

// Fit equation box under the stats box; parameter names match it
static constexpr const char* kGausEq ="Constant #times exp(-(x - Mean)^{2} / 2 Sigma^{2})";
// CE and recon proton counts, bottom right; nCEAll, nReconAll are before cuts (optional)
// nRecon < 0: CE only plot. Call after the legend is drawn on gPad
inline void DrawCELost(double nCE, double nCEAll);
// The bordered, left aligned text box of the right margin.
inline TPaveText* MarginBox(double x1, double y1, double x2, double y2, double textSize){
    TPaveText* pt = new TPaveText(x1, y1, x2, y2, "NDC");
    pt->SetBorderSize(1); pt->SetFillColor(0); pt->SetTextAlign(12); pt->SetTextSize(textSize);
    return pt;
}
inline void DrawCEPercent(double nCE, double nRecon, double nCEAll = -1, double nReconAll = -1){
    const bool keptLine = nRecon >= 0 && nReconAll > 0;
    const int lines = (nRecon >= 0) + keptLine;
    if (nCEAll > 0) DrawCELost(nCE, nCEAll);
    if (lines == 0) return;
    TPaveText* pt = MarginBox(0.745, 0.02, 0.99, 0.02 + 0.04 * lines, 0.016); // right of the graph and its tick labels on canvases with a 0.28 or 0.30 right margin
    if (nRecon >= 0) pt->AddText(Form("CE / recon = %.0f / %.0f = %.2f%%", nCE, nRecon, nRecon > 0 ? 100.0 * nCE / nRecon : 0.0));
    if (keptLine) pt->AddText(Form("recon in cut / all = %.0f / %.0f = %.2f%%", nRecon, nReconAll, 100.0 * nRecon / nReconAll));
    pt->Draw();
}

// "CE lost by cuts" box under the legend, else under the stats box
inline void DrawCELost(double nCE, double nCEAll){
    TLegend* leg = nullptr; TH1* h = nullptr; TPave* info = nullptr;
    for (TObject* o : *gPad->GetListOfPrimitives()){
        if (auto* l = dynamic_cast<TLegend*>(o)) leg = l; // the last legend drawn
        else if (auto* hh = dynamic_cast<TH1*>(o)){if (!h || h->TestBit(TH1::kNoStats)) h = hh;} // the first histogram with a stats box (a DrawFrame frame has none)
        else if (auto* p = dynamic_cast<TPave*>(o)) if (p->GetX1NDC() >= 0.7 && p->GetY1NDC() >= 0.4 && strcmp(p->GetName(), "fitEquation")) info = p; // a fit info box in the right margin
    }
    double x1 = 0.745, x2 = 0.99, top = gStyle->GetStatY() - gStyle->GetStatH(), size = 0.016;
    if (leg){x1 = leg->GetX1NDC(); x2 = leg->GetX2NDC(); top = leg->GetY1NDC(); if (leg->GetTextSize() > 0) size = leg->GetTextSize();}
    else {
        const bool hasStats = h && !h->TestBit(TH1::kNoStats);
        TPave* st = hasStats ? (TPave*)h->FindObject("stats") : nullptr;
        if (hasStats && !st){gPad->Modified(); gPad->Update(); st = (TPave*)h->FindObject("stats");} // ROOT makes the stats box when it paints
        if (st) top = st->GetY1NDC();
        else if (info) top = info->GetY1NDC();
    }
    TPaveText* pt = MarginBox(x1, top - 0.05, x2, top - 0.01, size);
    pt->SetName("ceLost");
    pt->AddText(Form("CE lost by cuts = %.0f / %.0f = %.1f%%", nCEAll - nCE, nCEAll, 100.0 * (nCEAll - nCE) / nCEAll));
    pt->Draw();
}

// Stats box made here because ROOT will not widen an existing one; equation sits above the CE box
inline void AddFitEquation(TH1* h, const std::vector<std::string>& lines){
    if (!h->GetListOfFunctions()->FindObject("stats")){
        TPaveStats* st = new TPaveStats(0.745, 0.58, 0.99, 0.935, "brNDC");
        st->SetName("stats"); st->SetParent(h);
        st->SetOptStat(gStyle->GetOptStat()); st->SetOptFit(gStyle->GetOptFit());
        st->SetBorderSize(1); st->SetFillColor(0); st->SetTextFont(42);
        h->GetListOfFunctions()->Add(st);
    }
    TPaveText* eq = MarginBox(0.745, 0.17, 0.99, 0.17 + 0.04 * (lines.size() + 1), 0.017);
    eq->SetName("fitEquation");
    eq->AddText("Fit function:");
    for (const auto& l : lines) eq->AddText(l.c_str());
    h->GetListOfFunctions()->Add(eq);
}

// Unbinned fit of polarization P to proton phi (deg): density (1 + P A cos phi) / N(P), P in [-1, 1]
// err = likelihood and A errors in quadrature; biases are corrected in p, not part of err
struct PFit {double p = 0, err = 0, errFit = 0, errA = 0, errAStat = 0, errABeam = 0, errARange = 0, errARange2 = 0, errAModel = 0, errPhi = 0, pRaw = 0, biasSmear = 0, biasPhi = 0, biasPhi2 = 0, dil = 1; bool ok = false, atBound = false;}; // atBound: P clamped at +-1, errFit not Gaussian; errPhi is not in err (corrected in p)

// Mean A over protons: err = stat, beam and theta range in quadrature; sums add over parts
static constexpr bool kApplySmearBias = false; // apply smearBias to A_eff and P (false: only measured and shown)
static constexpr bool kApplyBlockPhiDilution = false; // apply the block grid phi range D2 to P (false: only measured and shown)
struct AMean {
    double n = 0, sum = 0, sum2 = 0, sLo = 0, sHi = 0, sLo2 = 0, sHi2 = 0, smearBias = 0; // smearBias: signed A_eff bias, not an error; sLo2, sHi2: block grid theta range
    void Add(double a){Add(a, a, a, a, a);}
    void Add(double a, double aLo, double aHi){Add(a, aLo, aHi, a, a);}
    void Add(double a, double aLo, double aHi, double aLo2, double aHi2){n++; sum += a; sum2 += a * a; sLo += aLo; sHi += aHi; sLo2 += aLo2; sHi2 += aHi2;}
    AMean& operator+=(const AMean& o){n += o.n; sum += o.sum; sum2 += o.sum2; sLo += o.sLo; sHi += o.sHi; sLo2 += o.sLo2; sHi2 += o.sHi2; if (smearBias == 0) smearBias = o.smearBias; return *this;}
    double Mean() const {return n > 0 ? sum / n : 0.0;}
    double Corrected() const {return Mean() - (kApplySmearBias ? smearBias : 0.0);} // A_eff with the recon theta smear bias taken out, only when kApplySmearBias is true
    double StatErr() const {
        if (n < 2) return 0.0;
        const double m = Mean(), var = std::max(0.0, (sum2 / n - m * m) * n / (n - 1));
        return std::sqrt(var / n);
    }
    double BeamErr() const {return std::fabs(Mean()) * kBeamAFrac;}
    double ModelErr() const {return std::fabs(Mean()) * kModelAFrac;} // the errors of the fitted model coefficients A and k (kModelAFrac)
    double RangeErr() const {return n > 0 ? std::fabs(sHi - sLo) / (2 * n) : 0.0;}
    double RangeErr2() const {return n > 0 ? std::fabs(sHi2 - sLo2) / (2 * n) : 0.0;} // the block grid theta range, built like RangeErr from sLo2, sHi2 (PFit.errARange2)
    double Err() const {const double s = StatErr(), b = BeamErr(), m = ModelErr(), r = RangeErr(); return std::sqrt(s * s + b * b + m * m + r * r);}
    double RelErr() const {const double m = std::fabs(Mean()); return m > 0 ? Err() / m : std::sqrt(kBeamAFrac * kBeamAFrac + kModelAFrac * kModelAFrac);}
};
// Phi dilution D = mean sin(h)/h, h = phi half width (rad), h >= pi counts 0
struct PhiRange {
    double n = 0, sum = 0, sum2 = 0;
    void Add(double h){const double d = h > 1e-9 ? (h < TMath::Pi() ? std::sin(h) / h : 0.0) : 1.0; n++; sum += d; sum2 += d * d;}
    PhiRange& operator+=(const PhiRange& o){n += o.n; sum += o.sum; sum2 += o.sum2; return *this;}
    double D() const {return n > 0 ? sum / n : 1.0;}
    double RelErr() const {const double d = D(); return d > 1e-6 ? 1 / d - 1 : 0.0;}
};
// Bin error sqrt(N + (N delta_phi)^2), drawn only; unbinned fits ignore bins
inline void AddPhiBinErrors(TH1* h, double deltaRel){
    for (int b = 1; b <= h->GetNbinsX(); b++){const double c = h->GetBinContent(b); h->SetBinError(b, std::sqrt(c + c * c * deltaRel * deltaRel));}
}
// P carries the A and phi range errors; aEachBeamOnly: A per proton, so beam spread only
inline void AddAErrToP(PFit& r, const AMean& a, const PhiRange* ph = nullptr, bool aEachBeamOnly = false, const PhiRange* ph2 = nullptr){
    r.pRaw = r.p;
    r.errFit = r.err;
    const double m = std::fabs(a.Mean()), ap = std::fabs(r.p);
    const bool ofMean = !(aEachBeamOnly || m <= 0); // the errors of the mean A
    r.errAStat = ofMean ? ap * a.StatErr() / m : 0.0;
    r.errABeam = ap * kBeamAFrac;
    r.errAModel = ap * kModelAFrac;
    r.errARange = ofMean ? ap * a.RangeErr() / m : 0.0;
    r.errARange2 = ofMean ? ap * a.RangeErr2() / m : 0.0; // the block grid range, in quadrature with the first
    // First order: rel error of P = rel error of A_eff; errAStat is information only, not in rel
    const double rel = ap > 0 ? std::sqrt(r.errABeam * r.errABeam + r.errAModel * r.errAModel + r.errARange * r.errARange + r.errARange2 * r.errARange2) / ap : 0.0;
    r.errA = ap * rel;
    // Bias corrections on P; errors are scaled by the same factor
    double p = r.p;
    const double c = a.Mean() - a.smearBias; // biasSmear is reported whether or not applied
    const double smearFac = !aEachBeamOnly && m > 0 && c * a.Mean() > 0 ? a.Mean() / c : 1.0;
    r.biasSmear = p * smearFac - p; if (kApplySmearBias) p *= smearFac;
    const double d1 = ph && ph->D() > 1e-6 ? ph->D() : 1.0, d2 = ph2 && ph2->D() > 1e-6 ? ph2->D() : 1.0;
    r.biasPhi = p / d1 - p; p /= d1;
    r.biasPhi2 = p / d2 - p; if (kApplyBlockPhiDilution) p /= d2; // the block grid step only when applied
    r.dil = d1 * (kApplyBlockPhiDilution ? d2 : 1.0); // p * dil = pRaw, so the fit curve stays on the data
    const double f = r.pRaw != 0 ? p / r.pRaw : 1.0;
    r.p = p;
    for (double* e : {&r.errFit, &r.errA, &r.errAStat, &r.errABeam, &r.errAModel, &r.errARange, &r.errARange2}) *e *= f;
    r.errPhi = std::fabs(p) * (1.0 / d1 - 1.0);
    r.err = std::sqrt(r.errFit * r.errFit + r.errA * r.errA); // errPhi is not in err: the same shift is already corrected in p (biases are not errors)
}
// Split of err: stat = errFit, syst = the rest; biases are not included
struct PSplit {double stat = 0, syst = 0, tot = 0, biasSmear = 0, biasPhi = 0, biasPhi2 = 0;}; // signed shifts of P, not in stat, syst or tot
inline PSplit SplitPErr(const PFit& r){PSplit s; s.stat = r.errFit; s.tot = r.err; s.syst = std::sqrt(std::max(0.0, r.err * r.err - r.errFit * r.errFit)); s.biasSmear = r.biasSmear; s.biasPhi = r.biasPhi; s.biasPhi2 = r.biasPhi2; return s;}
// One TLatex line listing each bias on P and whether applied
inline std::string BiasLine(const PFit& r){return std::string(Form("biases, not in the #pm:  #theta smear %+.3f (%s),  #phi range %+.3f (applied),  block #phi %+.3f (%s)", r.biasSmear, kApplySmearBias ? "applied" : "not applied", r.biasPhi, r.biasPhi2, kApplyBlockPhiDilution ? "applied" : "not applied"));}
// Newton's method for P in [-1, 1]; derivs(p, d1, d2) gives dlnL/dP, d2lnL/dP2
template <class D>
inline double NewtonP(D derivs, double tol, bool* clamped = nullptr){ // clamped (optional) is set true when a step was cut at -1 or 1
    double p = 0, d1, d2;
    for (int it = 0; it < 100; it++){
        derivs(p, d1, d2);
        if (!(d2 < 0)) break;
        const double raw = p - d1 / d2, next = std::max(-1.0, std::min(1.0, raw));
        if (clamped && next != raw) *clamped = true;
        const bool done = std::fabs(next - p) < tol;
        p = next;
        if (done) break;
    }
    return p;
}
// a: per proton A, or null for aFix; parallel: false if already inside a thread
inline PFit UnbinnedPFromCos(const double* cosPhi, Long64_t n, const double* a, const AMean& aMean, double loDeg, double hiDeg, bool parallel = true, const PhiRange* ph = nullptr, const PhiRange* ph2 = nullptr){
    PFit r;
    const double aFix = aMean.Mean();
    if (n < 10 || (!a && std::fabs(aFix) < 1e-12)) return r;
    const double lo = loDeg * TMath::Pi() / 180, hi = hiDeg * TMath::Pi() / 180, span = hi - lo, s = std::sin(hi) - std::sin(lo);
    struct Sums {double d1 = 0, d2 = 0;};
    const auto sums = [&](double p){
        const auto range = [&](Long64_t from, Long64_t to){
            Sums t;
            for (Long64_t i = from; i < to; i++){
                const double ai = a ? a[i] : aFix, ci = ai * cosPhi[i], q = 1 + p * ci, as = ai * s, nr = span + p * as;
                t.d1 += ci / q - as / nr;
                t.d2 += -ci * ci / (q * q) + as * as / (nr * nr);
            }
            return t;
        };
        Sums tot;
        if (parallel && n > 200000) for (const Sums& t : MapRows(n, range)){tot.d1 += t.d1; tot.d2 += t.d2;}
        else tot = range(0, n);
        return tot;
    };
    bool clamped = false;
    const double p = NewtonP([&](double pp, double& d1, double& d2){const Sums t = sums(pp); d1 = t.d1; d2 = t.d2;}, 1e-10, &clamped);
    const Sums t = sums(p);
    r.atBound = clamped && std::fabs(p) >= 1.0 - 1e-9; // the maximum is outside [-1, 1]: errFit is a local curvature, not a Gaussian error
    r.p = p; r.err = t.d2 < 0 ? 1 / std::sqrt(-t.d2) : 0; r.ok = true;
    AddAErrToP(r, aMean, ph, a != nullptr, ph2); // the A of each proton: the beam spread only
    return r;
}
// aEach: per proton A (pass AMean() as aMean), else aMean for all
inline PFit UnbinnedP(const std::vector<double>& phiDeg, const AMean& aMean, double loDeg = 0, double hiDeg = 360, const std::vector<double>* aEach = nullptr, bool parallel = true, const PhiRange* ph = nullptr, const PhiRange* ph2 = nullptr){
    std::vector<double> cs(phiDeg.size());
    for (size_t i = 0; i < cs.size(); i++) cs[i] = std::cos(phiDeg[i] * TMath::Pi() / 180);
    return UnbinnedPFromCos(cs.data(), (Long64_t)cs.size(), aEach ? aEach->data() : nullptr, aMean, loDeg, hiDeg, parallel, ph, ph2);
}

// Binned chi2 P fit with per proton phi and theta errors in the bin errors; 4 iterations
// hRad = 0: proton without a range; aLo, aHi: A at the theta range ends
struct ChiFit {double p = 0, err = 0, chi2 = 0; int ndf = 0; bool ok = false; std::vector<double> bx, bn, be, bm, bmig, bth, bhx; double nbar = 0, aD = 0;}; // per non-empty bin: center (deg), count, error, expected; bmig, bth: phi and theta parts
inline ChiFit ChiSqP(const std::vector<double>& phiDeg, const std::vector<double>& a, const std::vector<double>& aLo, const std::vector<double>& aHi, const std::vector<double>& hRad, int nb = 36, double loDeg = 0, double hiDeg = 360){
    ChiFit r;
    const size_t n = phiDeg.size();
    if (n < 10 || nb < 3 || a.size() != n || aLo.size() != n || aHi.size() != n || hRad.size() != n) return r;
    const double pi = TMath::Pi(), lo = loDeg * pi / 180, w = (hiDeg - loDeg) / nb * pi / 180;
    std::vector<double> cnt(nb, 0.0), sa(nb, 0.0), sr(nb, 0.0), sm(nb, 0.0), cj(nb, 0.0), sh(nb, 0.0); // sum of phi half widths (deg) per bin, for the horizontal error bar
    for (int j = 0; j < nb; j++) cj[j] = (std::sin(lo + (j + 1) * w) - std::sin(lo + j * w)) / w;
    for (size_t i = 0; i < n; i++){
        const int j = (int)std::floor((phiDeg[i] - loDeg) / (hiDeg - loDeg) * nb);
        if (j < 0 || j >= nb) continue;
        const double h = hRad[i];
        cnt[j] += 1; sa[j] += a[i]; sr[j] += 0.5 * std::fabs(aHi[i] - aLo[i]); sm[j] += std::min(1.0, h / w); sh[j] += std::min(h, pi) * 180 / pi;
    }
    const double nTot = std::accumulate(cnt.begin(), cnt.end(), 0.0);
    if (nTot < 10) return r;
    double p = 0, nbar = nTot / nb, S = 0, Sx = 0, Sxx = 0, Sy = 0, Sxy = 0, det = 1;
    // x_j, the theta range part of the error and the variance of bin j (at the current nbar and P)
    const auto xOf = [&](int j){return sa[j] / cnt[j] * cj[j];};
    const auto thOf = [&](int j){return nbar * std::fabs(p) * std::fabs(cj[j]) * sr[j] / cnt[j];};
    const auto varOf = [&](int j){const double th = thOf(j); return cnt[j] + sm[j] * sm[j] + th * th;};
    for (int step = 0; step < 4; step++){
        S = Sx = Sxx = Sy = Sxy = 0;
        for (int j = 0; j < nb; j++){
            if (cnt[j] < 1) continue;
            const double x = xOf(j), wt = 1.0 / varOf(j);
            S += wt; Sx += wt * x; Sxx += wt * x * x; Sy += wt * cnt[j]; Sxy += wt * x * cnt[j];
        }
        det = S * Sxx - Sx * Sx;
        if (!(det > 0)) return r;
        const double nb2 = (Sxx * Sy - Sx * Sxy) / det, q = (S * Sxy - Sx * Sy) / det;
        if (!(nb2 > 0)) return r;
        nbar = nb2; p = q / nb2;
    }
    const double q = p * nbar, vQ = S / det, vN = Sxx / det, cov = -Sx / det;
    r.p = p; r.err = std::sqrt(std::max(0.0, vQ / (nbar * nbar) + q * q * vN / std::pow(nbar, 4) - 2 * q * cov / std::pow(nbar, 3)));
    int used = 0;
    for (int j = 0; j < nb; j++){
        if (cnt[j] < 1) continue;
        const double x = xOf(j), var = varOf(j), res = cnt[j] - nbar - q * x;
        r.chi2 += res * res / var; used++;
        r.bx.push_back(loDeg + (j + 0.5) * (hiDeg - loDeg) / nb); r.bn.push_back(cnt[j]); r.be.push_back(std::sqrt(var)); r.bm.push_back(nbar + q * x); r.bmig.push_back(sm[j]); r.bth.push_back(thOf(j)); r.bhx.push_back(sh[j] / cnt[j]);
    }
    r.aD = std::accumulate(sa.begin(), sa.end(), 0.0) / nTot;
    r.nbar = nbar;
    r.ndf = used - 2; r.ok = true;
    return r;
}

// Unbinned P curve added to h (50 phi bins) where stats box and fit_values.csv expect a fit
// draw = false only stores it in the function list
inline TF1* AddUnbinnedFit(TH1* h, const char* name, const PFit& r, double aFix, double aErr, bool draw){
    TF1* f = new TF1(name, "[0] * (1 + [1] * [2] * [3] * cos(x * TMath::Pi() / 180))", 0, 360); // corrected P and A; D puts the curve back on the data
    f->SetParNames("N0 (mean per bin)", "P", "A", "D (phi dilution)");
    f->SetParameters(h->GetEntries() / h->GetNbinsX(), r.p, aFix, r.dil);
    f->SetParError(1, r.err);
    f->SetParError(2, aErr);
    f->SetParError(3, 0);
    f->SetNDF(0); f->SetChisquare(0);
    if (!draw) f->SetBit(TF1::kNotDraw);
    h->GetListOfFunctions()->Add(f);
    return f;
}

// RDataFrame string expressions JIT at -O0 (".O 0"), much faster on small trees; ANA_JIT_O1=1 keeps -O1
inline void FastJit(){if (!std::getenv("ANA_JIT_O1")) gInterpreter->ProcessLine(".O 0");}

// "n,lo,hi" for ZDC block positions: whole cells per bin (400 mm / nCols pitch), centered on the grid
// otherwise bins hold uneven cell counts and spike at 0
inline std::string BlockBins(int nCols, double targetMm, double halfRangeMm){
    const double pitch = 400.0 / nCols;
    int k = std::max(1, (int)std::lround(targetMm / pitch));
    if (nCols % 2 == 1 && k % 2 == 0) k = (k > 1 && std::fabs((k - 1) * pitch - targetMm) <= std::fabs((k + 1) * pitch - targetMm)) ? k - 1 : k + 1;
    int n = std::max(1, (int)std::lround(2.0 * halfRangeMm / (k * pitch)));
    if (nCols % 2 == 1 && n % 2 == 0) n++;
    if (nCols % 2 == 0 && n % 2 == 1) n++;
    const double lo = 0.5 * n * k * pitch;
    return Form("%d,%.6f,%.6f", n, -lo, lo);
}

// Unbinned gaussian fits: cell == 0 window mode, cell > 0 values on a grid of that pitch
// Parameters: mu, s, [mu2, s2, f2 if nGaus 2], [fb if flat]; Nelder-Mead, no Minuit2
constexpr int kFitNone = 0, kFitCore = 1, kFitBlocks = 2; // none, FitCore (window, background, 2nd gaussian), FitBlocks (block cells)
inline double GausCdf(double z){return 0.5 * std::erfc(-z / 1.4142135623730951);}
inline double GausFrac(double lo, double hi, double mu, double s){return GausCdf((hi - mu) / s) - GausCdf((lo - mu) / s);} // the share of the gaussian between lo and hi

struct UGaussModel {
    double lo = 0, hi = 0, cell = 0; int nGaus = 1; bool flat = false;
    std::vector<double> pLo, pHi; // bounds of the parameters
};
inline double UGaussNll(const std::vector<double>& x, const UGaussModel& m, const std::vector<double>& p){
    for (size_t k = 0; k < p.size(); k++) if (!(p[k] >= m.pLo[k] && p[k] <= m.pHi[k])) return 1e300;
    const double mu = p[0], s = p[1];
    double mu2 = 0, s2 = 1, f2 = 0, fb = 0;
    size_t ix = 2;
    if (m.nGaus == 2){mu2 = p[2]; s2 = p[3]; f2 = p[4]; ix = 5;}
    if (m.flat) fb = p[ix];
    const double z1 = GausFrac(m.lo, m.hi, mu, s);
    const double z2 = m.nGaus == 2 ? GausFrac(m.lo, m.hi, mu2, s2) : 1.0;
    if (!(z1 > 1e-12) || !(z2 > 1e-12)) return 1e300;
    const double inv = 1.0 / std::sqrt(2.0 * TMath::Pi()), flatDens = fb / (m.hi - m.lo);
    // the sum over the values for the range [a, z) of x
    const auto sumRange = [&](Long64_t a, Long64_t z){
        double part = 0;
        for (Long64_t i = a; i < z; i++){
            const double v = x[(size_t)i];
            double pdf;
            if (m.cell > 0) pdf = GausFrac(v - 0.5 * m.cell, v + 0.5 * m.cell, mu, s) / z1;
            else {
                const double a2 = (v - mu) / s;
                pdf = inv * std::exp(-0.5 * a2 * a2) / (s * z1);
                if (m.nGaus == 2){const double b = (v - mu2) / s2; pdf = (1 - f2) * pdf + f2 * inv * std::exp(-0.5 * b * b) / (s2 * z2);}
                pdf = (1 - fb) * pdf + flatDens;
            }
            part -= std::log(std::max(pdf, 1e-300));
        }
        return part;
    };
    // long x is summed on all threads; last digits can differ from serial
    if (x.size() < 200000) return sumRange(0, (Long64_t)x.size());
    double nll = 0;
    for (double part : MapRows((Long64_t)x.size(), sumRange)) nll += part;
    return nll;
}

// Orders the vertices s and their values fv from the lowest value up.
inline void SortSimplex(std::vector<std::vector<double>>& s, std::vector<double>& fv){
    std::vector<size_t> idx(fv.size());
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b){return fv[a] < fv[b];});
    std::vector<std::vector<double>> s2(s.size()); std::vector<double> f2(fv.size());
    for (size_t i = 0; i < idx.size(); i++){s2[i] = s[idx[i]]; f2[i] = fv[idx[i]];}
    s.swap(s2); fv.swap(f2);
}
inline std::vector<double> NelderMead(const std::function<double(const std::vector<double>&)>& f, const std::vector<double>& x0, const std::vector<double>& step){
    const size_t n = x0.size();
    std::vector<double> best = x0;
    for (int restart = 0; restart < 3; restart++){ // a restart from the result gets out of a stalled simplex
        std::vector<std::vector<double>> s(n + 1, best);
        for (size_t i = 0; i < n; i++) s[i + 1][i] += step[i] * (restart ? 0.3 : 1.0);
        std::vector<double> fv(n + 1);
        for (size_t i = 0; i <= n; i++) fv[i] = f(s[i]);
        for (int it = 0; it < 3000; it++){
            SortSimplex(s, fv);
            double spread = 0;
            for (size_t i = 1; i <= n; i++) for (size_t k = 0; k < n; k++) spread = std::max(spread, std::fabs(s[i][k] - s[0][k]) / (std::fabs(s[0][k]) + step[k]));
            if (spread < 1e-8 && std::fabs(fv[n] - fv[0]) < 1e-9 * (std::fabs(fv[0]) + 1.0)) break;
            std::vector<double> c(n, 0.0);
            for (size_t i = 0; i < n; i++) for (size_t k = 0; k < n; k++) c[k] += s[i][k] / n;
            const auto along = [&](double t){std::vector<double> q(n); for (size_t k = 0; k < n; k++) q[k] = c[k] + t * (s[n][k] - c[k]); return q;}; // t = -1 reflect, -2 expand, 0.5 contract inside, -0.5 contract outside
            const auto replaceWorst = [&](const std::vector<double>& x, double fx){s[n] = x; fv[n] = fx;};
            const std::vector<double> xr = along(-1.0); const double fr = f(xr);
            if (fr < fv[0]){
                const std::vector<double> xe = along(-2.0); const double fe = f(xe);
                if (fe < fr) replaceWorst(xe, fe); else replaceWorst(xr, fr);
            } else if (fr < fv[n - 1]){
                replaceWorst(xr, fr);
            } else {
                const std::vector<double> xc = along(fr < fv[n] ? -0.5 : 0.5); const double fc = f(xc);
                if (fc < std::min(fr, fv[n])) replaceWorst(xc, fc);
                else for (size_t i = 1; i <= n; i++){for (size_t k = 0; k < n; k++) s[i][k] = s[0][k] + 0.5 * (s[i][k] - s[0][k]); fv[i] = f(s[i]);} // shrink
            }
        }
        best = s[std::min_element(fv.begin(), fv.end()) - fv.begin()];
    }
    return best;
}

// sqrt of inverse Hessian diagonal of -ln L; 0 where not invertible
inline std::vector<double> NllErrors(const std::function<double(const std::vector<double>&)>& f, const std::vector<double>& p, const std::vector<double>& h){
    const size_t n = p.size();
    std::vector<double> err(n, 0.0);
    std::vector<std::vector<double>> H(n, std::vector<double>(2 * n, 0.0)); // [Hessian | identity], inverted in place
    const double f0 = f(p);
    auto at = [&](size_t i, double di, size_t j, double dj){std::vector<double> q = p; q[i] += di; q[j] += dj; return f(q);};
    for (size_t i = 0; i < n; i++){
        for (size_t j = 0; j <= i; j++){
            double v;
            if (i == j) v = (at(i, h[i], i, 0) - 2 * f0 + at(i, -h[i], i, 0)) / (h[i] * h[i]);
            else v = (at(i, h[i], j, h[j]) - at(i, h[i], j, -h[j]) - at(i, -h[i], j, h[j]) + at(i, -h[i], j, -h[j])) / (4 * h[i] * h[j]);
            if (!(std::fabs(v) < 1e290)) return err;
            H[i][j] = H[j][i] = v;
        }
        H[i][n + i] = 1.0;
    }
    for (size_t c = 0; c < n; c++){ // Gauss-Jordan with row pivoting
        size_t piv = c;
        for (size_t r = c + 1; r < n; r++) if (std::fabs(H[r][c]) > std::fabs(H[piv][c])) piv = r;
        if (std::fabs(H[piv][c]) < 1e-300) return err;
        std::swap(H[c], H[piv]);
        const double d = H[c][c];
        for (size_t k = 0; k < 2 * n; k++) H[c][k] /= d;
        for (size_t r = 0; r < n; r++) if (r != c){const double m = H[r][c]; for (size_t k = 0; k < 2 * n; k++) H[r][k] -= m * H[c][k];}
    }
    for (size_t i = 0; i < n; i++) err[i] = H[i][n + i] > 0 ? std::sqrt(H[i][n + i]) : 0.0;
    return err;
}

struct UGaussFit {bool ok = false; std::vector<double> p, err; double n = 0;};
inline UGaussFit FitUGaus(const std::vector<double>& x, const UGaussModel& m, const std::vector<double>& p0, const std::vector<double>& step){
    UGaussFit r;
    r.n = (double)x.size();
    const auto nll = [&](const std::vector<double>& p){return UGaussNll(x, m, p);};
    r.p = NelderMead(nll, p0, step);
    if (!(nll(r.p) < 1e299)) return r;
    std::vector<double> h(step.size());
    for (size_t k = 0; k < h.size(); k++) h[k] = step[k] / 20;
    r.err = NllErrors(nll, r.p, h);
    r.ok = true;
    for (double v : r.p) if (!std::isfinite(v)) r.ok = false;
    return r;
}

// TF1 with the binned fit parameter names, counts per bin; chi2, NDF 0
inline TF1* AddGausCurve(TH1* h, const char* name, const UGaussFit& r, const UGaussModel& m){
    const double bw = h->GetBinWidth(1), nEff = r.n, root2pi = std::sqrt(2.0 * TMath::Pi());
    const int iFb = m.nGaus == 2 ? 5 : 2; // the flat share among the fit parameters
    const double fb = m.flat ? r.p[iFb] : 0.0, fbErr = m.flat ? r.err[iFb] : 0.0;
    const double f2 = m.nGaus == 2 ? r.p[4] : 0.0;
    const char* form = m.nGaus == 2 ? "gaus(0) + gaus(3) + pol0(6)" : m.flat ? "gaus(0) + pol0(3)" : "gaus";
    TF1* f = new TF1(name, form, m.lo, m.hi);
    auto gauss = [&](int slot, double mu, double s, double muErr, double sErr, double mass){
        const double z = GausFrac(m.lo, m.hi, mu, s);
        const double c = mass * nEff * bw / (s * root2pi * z);
        f->SetParameter(slot, c); f->SetParError(slot, c / std::sqrt(std::max(nEff, 1.0)));
        f->SetParameter(slot + 1, mu); f->SetParError(slot + 1, muErr);
        f->SetParameter(slot + 2, s); f->SetParError(slot + 2, sErr);
    };
    gauss(0, r.p[0], r.p[1], r.err[0], r.err[1], (1 - fb) * (1 - f2));
    if (m.nGaus == 2){
        gauss(3, r.p[2], r.p[3], r.err[2], r.err[3], (1 - fb) * f2);
        f->SetParNames("Constant", "Mean", "Sigma", "Constant2", "Mean2", "Sigma2", "Background");
    } else if (m.flat) f->SetParNames("Constant", "Mean", "Sigma", "Background");
    else f->SetParNames("Constant", "Mean", "Sigma");
    if (m.flat){
        const int slot = m.nGaus == 2 ? 6 : 3;
        f->SetParameter(slot, nEff * bw * fb / (m.hi - m.lo)); f->SetParError(slot, nEff * bw * fbErr / (m.hi - m.lo));
    }
    f->SetNDF(0); f->SetChisquare(0);
    h->GetListOfFunctions()->Add(f);
    return f;
}

// chi2/ndf of h vs f, only to decide on a second gaussian
inline double CurveChi2PerNdf(TH1* h, TF1* f, int nPar){
    double chi2 = 0; int nb = 0;
    for (int b = 1; b <= h->GetNbinsX(); b++){
        const double x = h->GetBinCenter(b);
        if (x < f->GetXmin() || x > f->GetXmax()) continue;
        const double e = f->Eval(x);
        if (e < 1) continue;
        chi2 += (h->GetBinContent(b) - e) * (h->GetBinContent(b) - e) / e; nb++;
    }
    return nb > nPar ? chi2 / (nb - nPar) : 0.0;
}

// Unbinned gaussian over block cells (fDx); no windowed refit
inline void FitBlocks(TH1* h, const std::vector<double>& x){
    const double bw = h->GetBinWidth(1), lo = h->GetXaxis()->GetXmin(), hi = h->GetXaxis()->GetXmax();
    std::vector<double> v;
    for (double a : x) if (a >= lo && a <= hi) v.push_back(a);
    if (v.size() < 3) return;
    double mean = 0, ms = 0;
    for (double a : v) mean += a / v.size();
    for (double a : v) ms += (a - mean) * (a - mean) / v.size();
    const double sigma = std::max(std::sqrt(ms), 0.5 * bw);
    UGaussModel m; m.lo = lo; m.hi = hi; m.cell = bw; m.pLo = {lo, 0.05 * bw}; m.pHi = {hi, hi - lo};
    const UGaussFit r = FitUGaus(v, m, {mean, sigma}, {0.1 * sigma, 0.1 * sigma});
    if (!r.ok) return;
    AddGausCurve(h, "fBlocks", r, m);
    AddFitEquation(h, {kGausEq, "unbinned fit", "integrated over each block"});
}

// FitCore seeds: peak, width, height, flat background (counts per bin)
struct CoreSeed {double mean = 0, sigma = 0, peak = 0, bkg = 0;};
inline CoreSeed SeedCore(TH1* h){
    // Seed from peak and FWHM: a flat background inflates the IQR
    const double bw = h->GetBinWidth(1);
    // Seed from a smoothed copy so one noisy bin is not taken as the peak
    std::unique_ptr<TH1> hs(static_cast<TH1*>(h->Clone("fitCoreSeed")));
    hs->SetDirectory(nullptr);
    hs->Smooth(2);
    const int pk = hs->GetMaximumBin();
    CoreSeed seed;
    seed.mean = hs->GetBinCenter(pk);
    seed.peak = hs->GetBinContent(pk);

    // Fit a flat background (median bin) only if a real fraction of the peak
    std::vector<double> contents;
    for (int b = 1; b <= h->GetNbinsX(); b++) contents.push_back(hs->GetBinContent(b));
    std::nth_element(contents.begin(), contents.begin() + contents.size() / 2, contents.end());
    const double median = contents[contents.size() / 2];
    seed.bkg = median > 0.05 * seed.peak ? median : 0;

    const double half = seed.bkg + 0.5 * (seed.peak - seed.bkg);
    int lo = pk, hi = pk;
    while (lo > 1 && hs->GetBinContent(lo - 1) > half) lo--;
    while (hi < h->GetNbinsX() && hs->GetBinContent(hi + 1) > half) hi++;
    seed.sigma = std::max((h->GetBinCenter(hi) - h->GetBinCenter(lo) + bw) / 2.355, bw);
    return seed;
}
inline std::vector<double> ValuesIn(const std::vector<double>& x, double lo, double hi){
    std::vector<double> v;
    for (double t : x) if (t >= lo && t <= hi) v.push_back(t);
    return v;
}

// Unbinned core fit: gaussian around the peak, plus flat background or 2nd gaussian if needed
inline void FitCore(TH1* h, const std::vector<double>& x){
    if (h->GetEntries() < 3) return;
    const double bw = h->GetBinWidth(1), axLo = h->GetXaxis()->GetXmin(), axHi = h->GetXaxis()->GetXmax();
    const CoreSeed seed = SeedCore(h);
    const bool useBkg = seed.bkg > 0;
    double mean = seed.mean, sigma = seed.sigma;

    // the window fits: mean and sigma are refitted on mean +- halfWin until they stop moving
    UGaussFit r; UGaussModel m; m.flat = useBkg;
    for (int i = 0; i < 4; i++){
        const double halfWin = std::max((useBkg ? 3.0 : 2.5) * sigma, 1.5 * bw);
        m.lo = std::max(axLo, mean - halfWin); m.hi = std::min(axHi, mean + halfWin);
        const std::vector<double> v = ValuesIn(x, m.lo, m.hi);
        if (v.size() < 5) return;
        m.pLo = {m.lo, 0.05 * bw}; m.pHi = {m.hi, m.hi - m.lo};
        std::vector<double> p0 = {mean, sigma}, step = {0.1 * sigma, 0.1 * sigma};
        if (useBkg){
            const double gMass = (seed.peak - seed.bkg) * sigma * std::sqrt(2.0 * TMath::Pi()) / bw, fMass = seed.bkg * (m.hi - m.lo) / bw;
            p0.push_back(std::min(0.9, std::max(0.01, fMass / (gMass + fMass)))); step.push_back(0.05);
            m.pLo.push_back(0.0); m.pHi.push_back(0.95);
        }
        r = FitUGaus(v, m, p0, step);
        if (!r.ok) return;
        const double mm = r.p[0], s = std::fabs(r.p[1]);
        if (s < bw || !std::isfinite(mm) || !std::isfinite(s)) return;
        const bool settled = std::fabs(mm - mean) < 0.05 * sigma && std::fabs(s - sigma) < 0.05 * sigma;
        mean = mm; sigma = s;
        if (settled) break;
    }
    TF1* g = AddGausCurve(h, useBkg ? "fCoreBkg" : "fGaus", r, m);
    // Poor fit: refit the full range with a second wider gaussian for the shoulders
    bool twoGaus = false;
    if (useBkg && CurveChi2PerNdf(h, g, 4) > 3){
        const double mm = r.p[0], s = std::fabs(r.p[1]), fb0 = r.p[2], range = axHi - axLo;
        UGaussModel m2; m2.lo = axLo; m2.hi = axHi; m2.nGaus = 2; m2.flat = true;
        m2.pLo = {axLo, bw, mm - 4 * s, 1.5 * s, 0.0, 0.0}; m2.pHi = {axHi, 2 * s, mm + 4 * s, 0.5 * range, 1.0, 0.95};
        const UGaussFit r2 = FitUGaus(ValuesIn(x, axLo, axHi), m2, {mm, s, mm, 4 * s, 0.3, 0.3 * fb0}, {0.1 * s, 0.1 * s, s, 0.3 * s, 0.05, 0.02});
        if (r2.ok){
            h->GetListOfFunctions()->Remove(g); delete g;
            g = AddGausCurve(h, "fCore2Bkg", r2, m2);
            twoGaus = true;
        }
    }
    std::vector<std::string> eq = {kGausEq};
    if (twoGaus) eq.push_back("+ Constant2 #times exp(-(x - Mean2)^{2} / 2 Sigma2^{2})");
    if (useBkg) eq.push_back("+ Background");
    eq.push_back("unbinned fit");
    AddFitEquation(h, eq);
    DrawFitTails(h, g);
}

// Stats box title is the histogram name: set it just before painting, restore after
// Block phi fits use only phi in [kBlockPhiLo, kBlockPhiHi] (spike at 0 on the block grid)
constexpr double kBlockPhiLo = 0, kBlockPhiHi = 360; // exact 0 and 360 are dropped (block grid spike)
inline bool BlockPhiKept(double ph){
    return ph > kBlockPhiLo && ph < kBlockPhiHi && std::fabs(ph) > 1e-9 && std::fabs(ph - 360.0) > 1e-9;
}

inline std::string StatsTitle(TH1* h, const std::string& what = ""){
    for (TObject* o : *h->GetListOfFunctions()) if (dynamic_cast<TF1*>(o)) return "Fit results";
    return what.empty() ? "Statistics" : what;
}

// Append csv next to plotPath (nullptr on failure); first write per run truncates and adds header
inline FILE* OpenPlotCsv(const std::string& plotPath, const std::string& name, const std::string& header, std::set<std::string>& started){
    const std::string file = std::string(gSystem->GetDirName(plotPath.c_str())) + "/" + name;
    FILE* out = fopen(file.c_str(), started.insert(file).second ? "w" : "a");
    if (out && started.insert(file + "#header").second) fprintf(out, "%s\n", header.c_str());
    return out;
}

// Appends the fit of h (first fit function on it) to fit_values.csv in the folder of plotPath.
inline void WriteFitValues(TH1* h, const std::string& plotPath, std::set<std::string>& started){
    TF1* f = nullptr;
    for (TObject* o : *h->GetListOfFunctions()) {
        if ((f = dynamic_cast<TF1*>(o))) break;
    }
    if (!f) return;
    FILE* out = OpenPlotCsv(plotPath, "fit_values.csv", "plot,function,entries,chi2,ndf,parameter,value,error", started);
    if (!out) return;
    for (int i = 0; i < f->GetNpar(); i++) {
        fprintf(out, "%s,%s,%.0f,%.6g,%d,%s,%.8g,%.4g\n", gSystem->BaseName(plotPath.c_str()), f->GetName(), h->GetEntries(), f->GetChisquare(), f->GetNDF(), f->GetParName(i), f->GetParameter(i), f->GetParError(i));
    }
    fclose(out);
}

// Append entries, mean, std dev of h to stats.csv next to plotPath
inline void WriteHistStats(TH1* h, const std::string& plotPath, std::set<std::string>& started){
    FILE* out = OpenPlotCsv(plotPath, "stats.csv", "plot,entries,mean,sd,mean_y,sd_y", started);
    if (!out) return;
    fprintf(out, "%s,%.0f,%.8g,%.8g", gSystem->BaseName(plotPath.c_str()), h->GetEntries(), h->GetMean(1), h->GetStdDev(1));
    if (h->GetDimension() == 2) fprintf(out, ",%.8g,%.8g\n", h->GetMean(2), h->GetStdDev(2));
    else fprintf(out, ",,\n");
    fclose(out);
}

// Append one row to stats.csv (or name) next to plotPath; header written once
inline void WriteStatsRow(const std::string& plotPath, const std::string& header, const std::string& row, std::set<std::string>& started, const std::string& name = "stats.csv"){
    FILE* out = OpenPlotCsv(plotPath, name, header, started);
    if (!out) return;
    fprintf(out, "%s\n", row.c_str());
    fclose(out);
}

// stats.csv always, fit_values.csv if fitted
inline void WritePlotNumbers(TH1* h, const std::string& plotPath, std::set<std::string>& started){
    WriteHistStats(h, plotPath, started);
    WriteFitValues(h, plotPath, started);
}

// Crop pdfs with python/crop_pdfs.py; called at the end of plotting macros
inline void BoxAndCropPlots(){
    if (std::getenv("PLOT_PIPELINE")) return; // under plot.sh / Plot.pbs the crop runs once after all lanes, to avoid races
    if (!gSystem->AccessPathName("python/crop_pdfs.py")) gSystem->Exec("python3 -I python/crop_pdfs.py plots");
}

// Include FitCore.h before TreeColumns.h, never the reverse
#include "TreeColumns.h"

// x axis phi name for the fitted branch or expression
inline std::string PhiAxisName(const std::string& phiBranch){
    if (phiBranch.rfind("CEPhiNeu", 0) == 0) return "CEPHI_NEUFRAME";
    if (phiBranch.rfind("phiReDLab", 0) == 0) return "recon block phi about the lab z axis";
    if (phiBranch.rfind("phiReLab", 0) == 0) return "recon phi about the lab z axis";
    if (phiBranch.rfind("phiReD", 0) == 0 || phiBranch.rfind("phiRelND", 0) == 0) return "RECONPHIBL_ESTNEU"; // phiRelND: the same angle in AnglesRaw (rad), used by F9_PlotReconNew.cpp
    if (phiBranch.rfind("phiRe", 0) == 0) return "RECONPHI_ESTNEU";
    if (phiBranch.find("LastPhiLab") != std::string::npos) return "CE phi about the lab z axis";
    return "Angle";
}
// PhiCosFit inputs: A_eff with error, est neutron and block grid phi ranges
struct PhiFitSums {AMean a; PhiRange range, range2;};
// columns: phi, theta (deg), [A], [thetaMin, thetaMax (deg), phi half width (rad)] at iRange, iRange2
inline PhiFitSums FillPhiFit(TH1* h, const std::vector<std::vector<double>>& cols, bool hasA, bool hasRange, bool hasRange2, size_t iRange, size_t iRange2){
    PhiFitSums sums;
    const double apScale = ReadSettings().at("APScale"); // settings.csv from the sim, read once
    for (size_t k = 0; k < cols[0].size(); k++){
        h->Fill(cols[0][k]);
        const double a = hasA ? cols[2][k] : AEffOfTheta(cols[1][k], apScale);
        const bool r1 = hasRange && std::isfinite(cols[iRange][k]) && std::isfinite(cols[iRange + 1][k]);
        const bool r2 = hasRange2 && std::isfinite(cols[iRange2][k]) && std::isfinite(cols[iRange2 + 1][k]);
        const auto end = [&](bool has, size_t i){return has ? AEffOfTheta(cols[i][k], apScale) : a;};
        sums.a.Add(a, end(r1, iRange), end(r1, iRange + 1), end(r2, iRange2), end(r2, iRange2 + 1));
        if (r1 && std::isfinite(cols[iRange + 2][k])) sums.range.Add(cols[iRange + 2][k]);
        if (r2 && std::isfinite(cols[iRange2 + 2][k])) sums.range2.Add(cols[iRange2 + 2][k]);
    }
    return sums;
}
// Text above the phi fit: formula, A_eff, P, biases, notes
inline void DrawPhiFitText(const PFit& uf, const AMean& aMean, double pTrue, const std::string& pText, const std::vector<std::string>& notes){
    TLatex tx; tx.SetNDC(); tx.SetTextSize(0.028);
    tx.DrawLatex(0.13, 0.925, "Unbinned fit  N(#phi) #propto N_{0} (1 + P #upoint A_{eff} cos#phi) (every proton, no bins), N_{0} = protons / bins, fixed");
    const PSplit err = SplitPErr(uf); // stat is the likelihood; phi dilution is corrected in P, not added as error
    tx.DrawLatex(0.13, 0.89, Form("%s = %.4f #pm %.4f", AEffEq(), aMean.Corrected(), aMean.Err()));
    const std::string pLine = !pText.empty() ? "#bf{" + pText + "}" : std::string(pTrue > -90 ? Form("#bf{P = %.3f #pm %.3f (stat) #pm %.3f (syst)}, pull %+.1f (total error %.3f)", uf.p, err.stat, err.syst, (uf.p - pTrue) / err.tot, err.tot) : Form("#bf{P = %.3f #pm %.3f (stat) #pm %.3f (syst)} (total error %.3f)", uf.p, err.stat, err.syst, err.tot)); // pText: the P with the error budget stat and syst from F9
    tx.DrawLatex(0.13, 0.855, pLine.c_str());
    tx.SetTextSize(0.026);
    tx.DrawLatex(0.13, 0.80, BiasLine(uf).c_str()); // the biases of this P, shown apart from the +- above
    for (size_t i = 0; i < notes.size(); i++) tx.DrawLatex(0.13, 0.766 - 0.034 * i, notes[i].c_str());
}
// phi histogram of t with the unbinned P fit; A_eff is the mean AP at each proton's theta
// range, range2: thetaMin, thetaMax (deg), phiHalf (rad) branches of est neutron and block ranges
inline double gPTrue = -99; // true P (PPValue) for the pull, -99 = not set
inline void PhiCosFit(TCanvas* canvas, TTree* t, const std::string& phiBranch, const std::string& thetaBranch, const std::string& cut, const std::string& name, const std::string& title, const std::string& path, const std::vector<std::string>& notes = {}, const std::string& aBranch = "", const std::vector<std::string>& range = {}, const std::vector<std::string>& range2 = {}, int color = -1, double aSmearBias = 0, int nBins = 50, const std::string& pText = "", const std::vector<std::vector<double>>* preCols = nullptr){ // preCols: in-memory phi, theta, A, range, range2 (then t, cut unread); color -1: CE color
    canvas->Clear(); canvas->SetRightMargin(0.25); canvas->SetTopMargin(0.17); // top: room for the three text lines above the plot, the P line included
    TH1* h = MakeHist(name + "(" + std::to_string(nBins) + ",0,360)");
    const auto restoreMargins = [&]{canvas->SetRightMargin(0.30); canvas->SetTopMargin(0.1);};
    if (!h){restoreMargins(); return;}
    const bool hasA = !aBranch.empty(), hasRange = range.size() == 3, hasRange2 = range2.size() == 3;
    std::vector<std::string> exprs = {phiBranch, thetaBranch};
    if (hasA) exprs.push_back(aBranch); // the A the model weighted each event with (LastAP), used as it is
    const size_t iRange = exprs.size();
    if (hasRange) exprs.insert(exprs.end(), range.begin(), range.end()); // est neutron range: thetaMin, thetaMax (degrees), phi half width (rad)
    const size_t iRange2 = exprs.size();
    if (hasRange2) exprs.insert(exprs.end(), range2.begin(), range2.end()); // block grid range: thetaMin, thetaMax (degrees), phi half width (rad)
    std::vector<std::vector<double>> colsOwn;
    if (!preCols) colsOwn = Columns(t, exprs, cut);
    const std::vector<std::vector<double>>& cols = preCols ? *preCols : colsOwn;
    PhiFitSums sums = FillPhiFit(h, cols, hasA, hasRange, hasRange2, iRange, iRange2);
    sums.a.smearBias = aSmearBias;
    if (hasRange) AddPhiBinErrors(h, sums.range.RelErr()); // phi range dilution; 0 leaves bin errors sqrt(N)
    h->Draw("hist"); h->Draw("E same"); // draw the histogram and fit, with phi range in every bin error
    if (h->GetEntries() < 10){restoreMargins(); return;}
    const double nFit = h->GetEntries(), n0 = nFit / nBins;
    h->SetTitle((title + Form(", %d phi bins of %.1f deg", nBins, 360.0 / nBins) + ";" + PhiAxisName(phiBranch) + " (degrees);Count").c_str());
    h->SetLineColor(color >= 0 ? color : CbCE()); // CE protons are vermillion
    const PFit uf = UnbinnedP(cols[0], sums.a, kBlockPhiLo, kBlockPhiHi, nullptr, true, hasRange ? &sums.range : nullptr, hasRange2 ? &sums.range2 : nullptr); // unbinned fit of every proton's phi, A fixed to A_eff
    TF1& fit = *AddUnbinnedFit(h, "fPhiCos", uf, sums.a.Corrected(), sums.a.Err(), true);
    fit.SetParameter(0, n0);
    fit.SetLineColor(kBlack);
    TLine* meanLine = new TLine(0, n0, 360, n0); // dotted line at the mean bin content (N0), the cosine swings around it
    meanLine->SetLineStyle(3); meanLine->SetLineWidth(2); meanLine->SetLineColor(kBlack);
    h->GetListOfFunctions()->Add(meanLine);
    double yTop = 0; for (int b = 1; b <= h->GetNbinsX(); b++) yTop = std::max(yTop, h->GetBinContent(b) + h->GetBinError(b)); // the highest error bar, so none runs past the frame
    h->SetMinimum(0); h->SetMaximum(1.1 * yTop);
    h->SetName("Fit results"); // the first line of the stats box is the histogram name
    canvas->Update();
    if (auto* st = (TPaveStats*)h->FindObject("stats")){st->SetX1NDC(0.76); st->SetX2NDC(0.995); st->SetY1NDC(0.55); st->SetY2NDC(0.83);}
    DrawPhiFitText(uf, sums.a, gPTrue, pText, notes);
    canvas->Modified(); canvas->Update();
    canvas->SaveAs(path.c_str());
    restoreMargins();
}
