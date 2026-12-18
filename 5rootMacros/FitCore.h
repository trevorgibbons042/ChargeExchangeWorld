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

// There is no residual cut on any plot, entry list or column. AnglesRaw keeps every fitted proton and the Angles view selects all of them (CutFiles.h).
// resDRms (RMS transverse distance of the track's hits to its fitted line, detector block position, mm) stays a branch of AnglesRaw (ReconAngleAll.cpp), so it can be plotted.

// Color blind friendly colors (Okabe and Ito), the same three in every plot of the analysis:
//   CbCE()      CE recon protons                  vermillion   (213, 94, 0)
//   CbProton()  all recon protons                 blue         (0, 114, 178)
//   CbAll()     all recon charged particles       bluish green (0, 158, 115)
// They stand in for ROOT's kRed, kBlue and kGreen + 2. Functions with a function-local static, not globals: a namespace-scope global with a runtime initializer
// fails on the cluster (5rootMacros/CLAUDE.md, Failed to materialize symbols).
inline int CbCE(){static const int c = TColor::GetColor(213, 94, 0); return c;}
inline int CbProton(){static const int c = TColor::GetColor(0, 114, 178); return c;}
inline int CbAll(){static const int c = TColor::GetColor(0, 158, 115); return c;}

// Every plotting macro includes this header: plain (not bold) Helvetica for every title, label, stats box, legend and text box.
// A function, not a global with a lambda initializer: ACLiC cannot load a macro with a runtime-initialized global on LCRC (Failed to materialize symbols).
// NThreads() calls it, and every macro calls NThreads() at its start.
inline void PlainFonts(){
    gStyle->SetTextFont(42); gStyle->SetStatFont(42); gStyle->SetLegendFont(42);
    gStyle->SetTitleFont(42, "XYZ"); gStyle->SetLabelFont(42, "XYZ"); gStyle->SetTitleFont(42, ""); // "": the pad title
}

// Beam of the run: the mean momentum and kinetic energy the generator (5generator.cc) wrote to settings.csv (BeamMomentum, BeamKE, MeV), set by /randGun/Energy
// and /randGun/EnergySD. Without settings.csv or the keys (an older run) the old beam of 25 GeV/c, which is a KE of sqrt(p^2 + m^2) - m = 24078 MeV, not 25 GeV.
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

// Axis limits that follow the beam; the fixed values of the first runs were made for the 25 GeV/c beam. KeAxisMax: 1.2 x the beam KE rounded up to 5 GeV (30000 MeV at 25 GeV/c).
// Theta at a given t goes as 1 / p, so the theta axes and theta windows scale by ThetaScale (2.3 deg at 25 GeV/c). t itself does not scale with p: the t axes stay fixed.
inline double KeAxisMax(){return std::ceil(1.2 * kBeamKE / 5000.0 - 1e-9) * 5000.0;} // MeV
inline double ThetaScale(){return 25000.0 / kBeamMomentum;}
inline double ThetaAxisMax(){return 2.3 * ThetaScale();} // deg

// The beam mean momentum uncertainty (the mean p is only known to +-sdP, the width of the beam) as relative errors, the same for every event: all tracks move together, the spread within the beam averages out. t =(p sin(theta))^2 gives sigma_t / t = 2 sigma_p / p. A_P is -kAPA (1 - exp(-kAPk p)) p sin(theta) (APFromT), so
// A_max and A_min are A at p + sdP and p - sdP and the error is (A_max - A_min) / (2 A), the theta cancels. P is the fit amplitude over A, so P carries the same fraction as A (PFit, AddAErrToP).
// Only the statistics term of A_eff is a sigma (std / sqrt(n)); the beam, model coefficient and est neutron range terms are all half the A_max to A_min span.
// pBeam, sdP in MeV/c; kAPk is per GeV in the model.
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

// Errors of the fitted model coefficients (the real-world saturating-exponential fit of the raw analyzing power: A = 0.7079 +- 0.0303 GeV^-1, k = 0.3860 +- 0.0523 (GeV/c)^-1). Every proton of a run has
// the same beam p, so theta cancels as in BeamAFrac: A_eff goes as A (1 - e^(-k p)), p in GeV/c. A_max and A_min are A_eff for the coefficients at the two ends of their errors (A + sA, k + sk and
// A - sA, k - sk, the largest and smallest |AP|); the error is half their difference, relative to A_eff: (A_max - A_min) / (2 A_eff). The A-k covariance of the fit is not known, so the ends are the extremes.
static const double kAPAErr = 0.0303, kAPkErr = 0.0523;
inline double ModelAFrac(double pBeam){
    if (pBeam <= 0) return 0;
    const double p = pBeam / 1000.0; // GeV/c
    const auto shape = [&](double a, double k){return a * (1 - std::exp(-k * p));};
    return (shape(kAPA + kAPAErr, kAPk + kAPkErr) - shape(kAPA - kAPAErr, kAPk - kAPkErr)) / (2 * shape(kAPA, kAPk));
}
static const double kModelAFrac = ModelAFrac(kBeamMomentum);

// Transverse-only t in GeV^2: (p_n sin(theta))^2, theta = proton lab polar angle (rad), p_n = lab beam momentum
// (MeV). The full invariant also has an energy term, which the measured final KE (after energy loss) overwhelms.
inline double TFromAngle(double pn, double theta){
    const double pT = pn * std::sin(theta) / 1000.0;
    return pT * pT;
}

// Same formula as the model (G4ChargeExchange.cc, per GeV there), including its minus sign. pbeam in MeV, t in GeV^2.
// AP times apScale (the sim's /CE/APScale), clamped to -1.0 at the low end like the model.
inline double APFromT(double pbeam, double t, double apScale){
    return std::max(-1.0, apScale * -kAPA * (1 - std::exp(-kAPk * pbeam / 1000.0)) * std::sqrt(std::max(t, 0.0)));
}

// The A_eff equation as the plots print it (TLatex), so every plot that quotes an A_eff writes the same definition.
inline const char* AEffEq(){return "A_{avg}";}

// AP at the own theta of a proton (thetaDeg, its lab polar angle, no theta bins): the term AP(theta_i) of A_eff = sum_i N_i AP(theta_i) / N0 of the P fits,
// N(phi) = N0 (1 + P A_eff cos(phi)). Add it per proton to an AMean: Mean() is A_eff over the protons of the fit, N0 = their number.
inline double AEffOfTheta(double thetaDeg, double apScale){
    return APFromT(kBeamMomentum, TFromAngle(kBeamMomentum, thetaDeg * TMath::Pi() / 180), apScale);
}

// A_eff at a recon theta (deg) and at the ends of its two est neutron theta ranges (deg; the centre value where a range is missing); r1, r2 say a range exists. One row of F9_PlotReconNew.cpp and PErrorBudget.cpp.
struct AEffIn {double a, a1lo, a1hi, a2lo, a2hi; bool r1, r2;};
inline AEffIn AEffInOf(double thDeg, double th1Min, double th1Max, double th2Min, double th2Max, double apScale){
    const double a = AEffOfTheta(thDeg, apScale);
    const bool r1 = std::isfinite(th1Min) && std::isfinite(th1Max), r2 = std::isfinite(th2Min) && std::isfinite(th2Max);
    return AEffIn{a, r1 ? AEffOfTheta(th1Min, apScale) : a, r1 ? AEffOfTheta(th1Max, apScale) : a, r2 ? AEffOfTheta(th2Min, apScale) : a, r2 ? AEffOfTheta(th2Max, apScale) : a, r1, r2};
}

// Run settings the sim wrote to settings.csv (a row of names, a row of values), as name -> value (.at("APScale"), ...).
// Throws if the file is missing or the two rows do not match.
inline const std::map<std::string, double>& ReadSettings(const std::string& path = "settings.csv"){
    // memoised by path and mtime+size (called per plot): returns a reference to the memo entry, valid until the same path is read again after settings.csv changed (map nodes never move)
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

// One row of a scan_stats.csv (F9_PlotReconNew.cpp writes it, F10_BDTCuts.cpp plots it, F9 picks the best BDT cut from it).
struct CutRow {double totN = 0, meanA = 0, cut = 0, ppv = 0, sAll = 0, bAll = 0, nS = 0, nB = 0, nFitMix = 0, pMix = 0, eMix = 0, nFitAll = 0, pAll = 0, eAll = 0, nFitCE = 0, pCE = 0, eCE = 0;};

// the columns of scan_stats.csv (F9_PlotReconNew.cpp): nBlocks,TotalNeutrons,PPValue,nCETrue,sAll,bAll,nS,nB,meanA,nFitCEMix,pCEMix,errCEMix,nFitAll,pAll,errAll,nFitCE,pCE,errCE
inline bool ReadCutRow(const std::string& file, CutRow& r){
    std::ifstream in(file);
    std::string head, line;
    if (!in || !std::getline(in, head) || !std::getline(in, line)) return false;
    std::vector<double> v;
    std::stringstream ss(line);
    std::string tok;
    while (std::getline(ss, tok, ',')) v.push_back(std::atof(tok.c_str()));
    if (v.size() < 15) return false;
    r.totN = v[1]; r.meanA = v[8]; r.ppv = v[2]; r.sAll = v[4]; r.bAll = v[5]; r.nS = v[6]; r.nB = v[7];
    r.nFitMix = v[9]; r.pMix = v[10]; r.eMix = v[11]; r.nFitAll = v[12]; r.pAll = v[13]; r.eAll = v[14];
    if (v.size() >= 18){r.nFitCE = v[15]; r.pCE = v[16]; r.eCE = v[17];}
    if (v.size() >= 21){r.sAll = v[18]; r.nS = v[19]; r.meanA = v[20];} // the signal of these plots is the CE only tracks (evClass 0): sAll, nS and meanA hold their values, not those of CE + CE mix
    else return false; // csv of an older F9_PlotReconNew.cpp
    return true;
}


// zlib level 6 like the sim output (7run.cc) on a Snapshot's RSnapshotOptions; the algorithm member is ROOT::ECompressionAlgorithm on ROOT 6.32 (LCRC) and an int on 6.38 (Mac), so the value is cast to whatever the member is.
template <class Options> void SetZlib6(Options& o){o.fCompressionAlgorithm = static_cast<decltype(o.fCompressionAlgorithm)>(ROOT::RCompressionSetting::EAlgorithm::kZLIB); o.fCompressionLevel = 6;}
// EvenHits: an even tracker hit count from 2 up to maxHits. MaxTrackerHits (defined after StackZ) is the number of tracker planes of the run, nBlocks * (2 + nAdditionalTrackers).
// MaxTrackerHits reads settings.csv, so call it once outside an event loop and pass the value to EvenHits.
inline bool EvenHits(int n, int maxHits){return n >= 2 && n <= maxHits && n % 2 == 0;}

// The whole-event cuts of the F9_PlotReconNew.cpp folders (KE, even planes, theta, avg hits per plane, megaCut track count), shared with PErrorBudget.cpp so the error budget refits the same rows.
// ke: MeV, below 0 = no KE cut; theta: cut thetaDeg to [thLo, thHi] (a NAN theta fails); firstTrack: at least 3 planes in the fit and exactly 1 recon track in the event.
// cleanTrack: the per track rule of 7_megaCutClean in place of avgOne and the track count: every plane of the track's own fit has exactly 1 front face event hit (nSharedPlanes == 0, ReconAngleAll.cpp), and at least 3 planes in the fit; the planes of the rest of the event and the track count are not checked (7_megaCutClean adds firstTrack for the track count).
// tubeMax: mm, below 0 = off; the 8_megaCutTube cut: the tube radius of the track (ReconAngleAll.cpp tubeRadius, the 2 sigma fit error of the block line at the block centre) at most this (a NAN fails). A small radius is a well measured track (many hits, long lever arm).
// The level is the fixed kMegaTubeMax. The radius takes few discrete values (0.225, 0.246, 0.277, 0.300 mm on the P07 run), so 0.275 mm keeps the tracks up to 0.246 mm and drops the 0.277 mm step.
constexpr double kMegaTubeMax = 0.275; // mm
// minPlanes: the 8_megaCutTube cut also needs at least MegaTubeMinPlanes(settings) planes in the fit, nAdditionalTrackers + 3. A track born in the last block has at most nAdditionalTrackers + 2 hits (the plane behind it, the extra planes, the ZDC plane), 3 with one extra plane, and the radius of such a track
// (0.2705 to 0.284 mm, growing with the block thickness) sits on the 0.275 mm edge: it passed in some runs (0.2 m 2 blocks) and failed in others (0.3 m 2 blocks, 0.2 m 3 blocks), so the runs did not keep the same tracks.
// With one more plane than that the last block is always out, in every run (4 planes with 1 extra plane, 5 with 2), and the radius cut stays as it was. A run with 1 block has no such track, so its 8_megaCutTube is empty.
inline int MegaTubeMinPlanes(const std::map<std::string, double>& settings){return (int)std::lround(settings.at("nAdditionalTrackers")) + 3;}
struct EventCut {double ke = -1, thLo = 0, thHi = 1, tubeMax = -1; bool even = false, theta = false, avgOne = false, firstTrack = false, cleanTrack = false; int maxPlanes = 0, minPlanes = 0;};
inline bool PassEventCut(const EventCut& c, double zdcKEAllD, int nPlanesUsed, int nRecoEv, double thetaDeg, int nPlanesHit, int nTrackerHits, int nSharedPlanes = 0, double tubeRadius = 0){
    if (c.cleanTrack && (nSharedPlanes != 0 || nPlanesUsed < 3)) return false; // 7_megaCutClean and 8_megaCutTube: the track's own planes have 1 hit each (not the whole event as avgOne), at least 3 planes; the track count is firstTrack, set by 7_megaCutClean only
    if (c.ke >= 0 && !(std::isfinite(zdcKEAllD) && zdcKEAllD > c.ke)) return false;
    if (c.even && !EvenHits(nPlanesUsed, c.maxPlanes)) return false;
    if (c.theta && !(thetaDeg >= c.thLo && thetaDeg <= c.thHi)) return false;
    if (c.avgOne && !(nPlanesHit > 0 && nTrackerHits == nPlanesHit)) return false;
    if (c.firstTrack && (nPlanesUsed < 3 || nRecoEv != 1)) return false; // no 2 plane tracks (two points always fit a line), only events with 1 recon track
    if (c.minPlanes > 0 && nPlanesUsed < c.minPlanes) return false; // 8_megaCutTube: MegaTubeMinPlanes
    if (c.tubeMax >= 0 && !(tubeRadius <= c.tubeMax)) return false;
    return true;
}

// Threads for ROOT::EnableImplicitMT: env ANA_NTHREADS, else the hardware thread count (plot.sh splits the cores between its lanes).
inline unsigned NThreads(){
    static const bool fonts = (PlainFonts(), true); (void)fonts; // first call sets the fonts of every plot
    if (const char* e = std::getenv("ANA_NTHREADS")){
        const long v = std::atol(e);
        if (v > 0) return (unsigned)v;
    }
    const unsigned h = std::thread::hardware_concurrency();
    return h ? h : 1;
}

// Runs f(lo, hi) on contiguous row ranges of [0, n) on NThreads() threads (256 fixed ranges, so a sum of the partial results does not depend on the thread count) and returns the results in range order. The row loops that follow a Columns or
// DrawPlan read use it, so they run on all the cores instead of one. f only reads shared data; each range builds and returns its own partial result.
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

// Rows collected one entry at a time, per RDataFrame slot, as one vector per column (RowsAppend), and the slots appended column by column (RowsMerge, each slot column freed at once).
// The values of one row go into the same position of every column, so the columns stay aligned whatever the order of the rows. Used by ColumnsUnordered (TreeColumns.h) and DrawPlan.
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

// A tree with more than one cluster (a multithreaded Snapshot writes one cluster per task). rdfentry_ is wrong under implicit MT on such a tree (ROOT 6.38: 48 to 76% of the rows of a 5-cluster
// AnglesRaw at 4 and 8 threads), so the macros take the entry number from WithEntryNumber below. MultiCluster only tells the order-free readers (ColumnsUnordered, DrawPlan::unordered) which trees they are for.
inline bool MultiCluster(TTree* t){
    auto it = t->GetClusterIterator(0);
    const Long64_t n = t->GetEntries();
    return n > 0 && it.Next() < n && it.Next() < n; // a second cluster starts before the last entry
}
// The entry number of each row in its tree, exact under implicit MT, as the ULong64_t column "entryNo"; use it instead of rdfentry_ (tested on a 5-cluster AnglesRaw: rdfentry_ labelled 48 to 76% of
// the rows wrong at 4 and 8 threads, this was exact in 18 of 18 runs). Every task starts at s.EntryRange().first and counts the rows it reads. The counter has to see every row of the tree, so the column is
// forced by an always true Filter right here, before any Filter of the caller drops rows. Call it on a node of an RDataFrame built after ROOT::EnableImplicitMT; nSlots is df.GetNSlots().
// For a TChain the number is the one inside the file of the row, which orders the rows of one file (and so of one event) correctly.
inline ROOT::RDF::RNode WithEntryNumber(ROOT::RDF::RNode df, unsigned nSlots){
    auto count = std::make_shared<std::vector<Long64_t>>(std::max(1u, nSlots) + 1, 0);
    return df.DefinePerSample("entryNo_b", [count](unsigned slot, const ROOT::RDF::RSampleInfo& s){(*count)[slot] = 0; return (Long64_t)s.EntryRange().first;})
             .DefineSlot("entryNo", [count](unsigned slot, Long64_t first){return (ULong64_t)(first + (*count)[slot]++);}, {"entryNo_b"})
             .Filter([](ULong64_t){return true;}, {"entryNo"});
}

// z (mm) of the carbon blocks and tracker planes of the run (2construction.cc), from settings.csv stackSpread (1 or 3; a run without either is an error).
// stackSpread = 3: the ZDC front face is at zdcFrontZ (m, from the gun at z = 0), the blocks fill the last blockRegion (m) before it, the front face of the first block sits firstBlockZ (m) into that
// region, and the front faces of the others are spread evenly from there to the ZDC front face:
// face of block i = F + i * (Z - F) / nBlocks with Z the ZDC face and F = Z - blockRegion + firstBlockZ, block centre = face + half the block.
// stackSpread = 1: the blocks sit in evenly spaced slots between z = 0 and the ZDC
// front face (7700 mm), the face being the last slot (block i centred at (i + 1) * 7700 / (nBlocks + 1)). In both, a tracker plane dz behind every block and dz in front of every block but the first,
// and one plane dz in front of the ZDC (last in planeZ). Here dz is the gap between the edge of the block and the edge of the 0.5 mm tracker (the ZDC face for the last plane).
struct StackLayout {std::vector<double> blockZ, planeZ; double zdcFront = 7700.0;}; // zdcFront: z (mm) of the ZDC front face
inline StackLayout StackZ(const std::map<std::string, double>& s){
    const int nBlocks = (int)std::lround(s.at("nBlocks"));
    const double dzMm = s.at("dz") * 1000.0;
    const long spread = s.count("stackSpread") ? std::lround(s.at("stackSpread")) : 0;
    if (spread != 1 && spread != 3) throw std::runtime_error("StackZ: settings.csv needs stackSpread 1 or 3");
    const double zdcFrontMm = spread == 3 ? s.at("zdcFrontZ") * 1000.0 : 7700.0, pitch = zdcFrontMm / (nBlocks + 1);
    const double firstFaceMm = spread == 3 ? zdcFrontMm - s.at("blockRegion") * 1000.0 + s.at("firstBlockZ") * 1000.0 : 0.0;
    const double spacing = nBlocks > 0 ? (zdcFrontMm - firstFaceMm) / nBlocks : 0.0;
    const double offset = s.at("CarbonThickness") * 1000.0 / 2.0 + dzMm + 0.25; // block centre to tracker centre: half block + gap + half tracker (0.5 mm)
    StackLayout sp; sp.zdcFront = zdcFrontMm;
    // nAdditionalTrackers (2construction.cc): extra planes evenly spaced between the plane behind a block and the next plane (the one in front of the next block, or the one in front of the ZDC).
    // A settings.csv without the key is a run with none.
    const int nAdd = s.count("nAdditionalTrackers") ? (int)std::lround(s.at("nAdditionalTrackers")) : 0;
    const double zdcPlane = zdcFrontMm - dzMm - 0.25;
    const auto blockCentre = [&](int i){return spread == 3 ? firstFaceMm + i * spacing + s.at("CarbonThickness") * 1000.0 / 2.0 : (i + 1) * pitch;};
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

// The tracker planes of the run, nBlocks * (2 + nAdditionalTrackers) (the longest possible track in planes; 1 block, no extras: 2).
inline int MaxTrackerHits(){return (int)StackZ(ReadSettings()).planeZ.size();}

// theta and phi (rad, phi in [0, 2 pi)) of the direction p in the frame where the direction n points along z: the minimal rotation about n x z.
// p and n need no unit length. ReconAngleAll.cpp (the estimated neutron) uses it.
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

// The CE proton (lab theta th, lab phi ph, rad) relative to the TRUE neutron direction (CENDirX/Y/Z): CETHETA_NEUFRAME and CEPHI_NEUFRAME (rad, phi in [0, 2 pi)).
// Plain functions of the branch values, so they also work inside Draw strings and RDataFrame expressions (CalcAPandT.cpp, F7_SecondaryCE.cpp).
inline double CEAngleNeu(double th, double ph, double nx, double ny, double nz, bool wantPhi){
    const double p[3] = {std::sin(th) * std::cos(ph), std::sin(th) * std::sin(ph), std::cos(th)}, n[3] = {nx, ny, nz};
    double t = 0, f = 0; RelToDir(p, n, t, f);
    return wantPhi ? f : t;
}
// Both angles from one RelToDir call, for C++ code that needs theta and phi together (CalcAPandT.cpp).
inline void CEAnglesNeu(double th, double ph, double nx, double ny, double nz, double& theta, double& phi){
    const double p[3] = {std::sin(th) * std::cos(ph), std::sin(th) * std::sin(ph), std::cos(th)}, n[3] = {nx, ny, nz};
    RelToDir(p, n, theta, phi);
}
inline double CEThetaNeu(double th, double ph, double nx, double ny, double nz){return CEAngleNeu(th, ph, nx, ny, nz, false);}
inline double CEPhiNeu(double th, double ph, double nx, double ny, double nz){return CEAngleNeu(th, ph, nx, ny, nz, true);}

// The charge exchange selection of every stage: a CE with its vertex inside one of the carbon blocks (CE in the tracker silicon is left out).
// The block z positions mirror MyDetectorConstruction (2construction.cc): the blocks and planes as StackZ gives them. fZ < the ZDC front face (StackZ(s).zdcFront) is in front of the ZDC.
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

// Plot title in the shared "N. Quantity, Label" format. title is "title;xaxis;yaxis". N is the leading digit groups of the
// file name joined by dots (1_1_xy_all.pdf -> 1.1), omitted if the file has none. Spaces around every ';' segment are trimmed.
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

// Seed from median and IQR (robust to sparse bins and far-away outliers),
// then refit on a window around the fitted mean until it settles.
// A fit drawn over a sub-range stops at the range edge. Adds dotted continuations of f from each edge out to the
// histogram axis limits, so it is visible where the fit curve would keep going. Appended after the fit function, so the
// stats box still reports the real fit.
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

// The fit equation in a box in the right margin under the stats box (the fit plots use a 0.30 right margin), added to h's
// function list so it is drawn with h. Parameter names match the stats box.
static constexpr const char* kGausEq ="Constant #times exp(-(x - Mean)^{2} / 2 Sigma^{2})";
// On every plot of all recon protons: the CE protons among them under the same cuts, bottom right below the stats and fit boxes.
// nCEAll: the CE recon protons before any cut, for the share of them the plot's cuts lose (left out when not given), in its own box (DrawCELost).
// nRecon < 0: a CE protons only plot, only the CE lost box.
// nReconAll: every recon proton before any cut, for the share of them in the plot's cut region (left out when not given or nRecon < 0).
// Call it after the legend (and any stats-like info box) is drawn on gPad: the CE lost box is placed under it.
inline void DrawCELost(double nCE, double nCEAll);
inline void DrawCEPercent(double nCE, double nRecon, double nCEAll = -1, double nReconAll = -1){
    const bool keptLine = nRecon >= 0 && nReconAll > 0;
    const int lines = (nRecon >= 0) + keptLine;
    if (nCEAll > 0) DrawCELost(nCE, nCEAll);
    if (lines == 0) return;
    TPaveText* pt = new TPaveText(0.745, 0.02, 0.99, 0.02 + 0.04 * lines, "NDC"); // right of the graph and its tick labels on canvases with a 0.28 or 0.30 right margin
    pt->SetBorderSize(1); pt->SetFillColor(0); pt->SetTextAlign(12); pt->SetTextSize(0.016);
    if (nRecon >= 0) pt->AddText(Form("CE / recon = %.0f / %.0f = %.2f%%", nCE, nRecon, nRecon > 0 ? 100.0 * nCE / nRecon : 0.0));
    if (keptLine) pt->AddText(Form("recon in cut / all = %.0f / %.0f = %.2f%%", nRecon, nReconAll, 100.0 * nRecon / nReconAll));
    pt->Draw();
}

// "CE lost by cuts" in its own one line box right under the legend on gPad, same width and text size; without a legend where the legend would sit:
// under the stats box (the histogram's, or a stats-like text box in the right margin), else under where gStyle puts the stats box.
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
        TPave* st = h && !h->TestBit(TH1::kNoStats) ? (TPave*)h->FindObject("stats") : nullptr;
        if (h && !h->TestBit(TH1::kNoStats) && !st){gPad->Modified(); gPad->Update(); st = (TPave*)h->FindObject("stats");} // ROOT makes the stats box when it paints
        if (st) top = st->GetY1NDC();
        else if (info) top = info->GetY1NDC();
    }
    TPaveText* pt = new TPaveText(x1, top - 0.05, x2, top - 0.01, "NDC");
    pt->SetName("ceLost");
    pt->SetBorderSize(1); pt->SetFillColor(0); pt->SetTextAlign(12); pt->SetTextSize(size);
    pt->AddText(Form("CE lost by cuts = %.0f / %.0f = %.1f%%", nCEAll - nCE, nCEAll, 100.0 * (nCEAll - nCE) / nCEAll));
    pt->Draw();
}

// The fit's stats box goes in the right margin too: ROOT widens a stats box with fit values into the graph, but keeps the place of one that
// already exists, so it is made here at the margin's width. The equation box sits above the CE box of DrawCEPercent (at most 0.02 to 0.10).
inline void AddFitEquation(TH1* h, const std::vector<std::string>& lines){
    if (!h->GetListOfFunctions()->FindObject("stats")){
        TPaveStats* st = new TPaveStats(0.745, 0.58, 0.99, 0.935, "brNDC");
        st->SetName("stats"); st->SetParent(h);
        st->SetOptStat(gStyle->GetOptStat()); st->SetOptFit(gStyle->GetOptFit());
        st->SetBorderSize(1); st->SetFillColor(0); st->SetTextFont(42);
        h->GetListOfFunctions()->Add(st);
    }
    TPaveText* eq = new TPaveText(0.745, 0.17, 0.99, 0.17 + 0.04 * (lines.size() + 1), "NDC");
    eq->SetName("fitEquation");
    eq->SetBorderSize(1); eq->SetFillColor(0); eq->SetTextAlign(12); eq->SetTextSize(0.017);
    eq->AddText("Fit function:");
    for (const auto& l : lines) eq->AddText(l.c_str());
    h->GetListOfFunctions()->Add(eq);
}

// Unbinned fit of the polarization P to the phi of the protons (degrees, from loDeg to hiDeg): every proton enters the likelihood with its own phi, no bins. The density of a proton is
// (1 + P A cos phi) / N(P), N(P) = (hi - lo) + P A (sin hi - sin lo) (angles in rad), A the model A of the sample (fixed, aFix) or of the proton itself (aEach). P is found with Newton's method,
// limited to -1 to 1 (a polarization), and its error is 1 / sqrt(-d2lnL/dP2) at that P. The fit that replaced the chi2 fit of a 50 bin histogram, which the 45 degree grid of the RECONPHIBL_ESTNEU
// (spikes) pushed to the limit of P.
// err is the error on P that every caller quotes: the likelihood error (errFit) and the error from A (errA = |P| * the relative error of A, see AMean) in quadrature.
// A fixed to the mean of a sample has the error of that mean (the spread of A over the theta distribution of the sample, std(A) / sqrt(N)) and the beam spread (kBeamAFrac, see BeamAFrac); the A of
// each proton (aEach) has the beam spread only.
// The error of P by source (the side box of the A_eff and P fits, PhiCosFit at the end of this file), all in quadrature in err: errFit the likelihood (statistics of the phi), errA the error of A carried over (errAStat
// the spread of A over the theta distribution, errABeam the beam energy spread, errARange the est neutron theta range), errPhi the est neutron phi range (PhiRange). Each is |P| times a relative error.
// p is the corrected P (the biases below applied), err its uncertainty. The biases are known one-sided shifts, corrected and not part of err: pRaw the P of the fit before the correction, biasSmear (the shift is kept whether or not kApplySmearBias applies it) the shift of P from
// the recon theta smear of A_eff (AMean::smearBias), biasPhi and biasPhi2 the shifts from the est neutron phi range and the block grid phi range (the dilution D of PhiRange), each signed, dil = D * D2 (1 with no range).
struct PFit {double p = 0, err = 0, errFit = 0, errA = 0, errAStat = 0, errABeam = 0, errARange = 0, errARange2 = 0, errAModel = 0, errPhi = 0, pRaw = 0, biasSmear = 0, biasPhi = 0, biasPhi2 = 0, dil = 1; bool ok = false, atBound = false;}; // errAModel: the errors of the model coefficients A and k (kModelAFrac); errPhi: the est neutron phi range, |P| (1 / D - 1) of the est neutron range D (PhiRange), its own field and NOT in err (the same shift is corrected in p, review/round1/C_referee.md finding 9); atBound: the Newton step was clamped at +-1 (finding 12), the likelihood maximum is outside [-1, 1], errFit is the local curvature there and not a Gaussian error; errARange2: the block grid theta range, like errARange (AMean::RangeErr2), in errA and in the page syst

// The mean A of a sample with its error: A = sum / n over the protons, StatErr = std(A) / sqrt(n) (the error of the mean over the theta distribution of the sample), BeamErr the beam spread
// (kBeamAFrac), RangeErr the est neutron theta range: every proton has A at the central theta (the value that is quoted) and at thetaMin and thetaMax of its est neutron range (Add with aLo, aHi),
// and the range is half the difference of the means of A at the two ends. Err is the three in quadrature, RelErr is relative to the mean and is what the P of that fit carries (AddAErrToP).
// Add per proton, or add the sums of several parts (+=): n, sum, sum^2, sLo and sHi add over slices. Add(a) alone (or a sum made without the range) has no range error.
static constexpr bool kApplySmearBias = false; // true takes smearBias out of A_eff and P (Corrected()); false (now) measures and shows it but does not apply it
static constexpr bool kApplyBlockPhiDilution = false; // true divides P by D2 of the block grid phi range (AddAErrToP); false (now) measures and shows the shift (biasPhi2) but does not apply it
struct AMean {
    double n = 0, sum = 0, sum2 = 0, sLo = 0, sHi = 0, sLo2 = 0, sHi2 = 0, smearBias = 0; // smearBias: the signed bias of A_eff from a smeared recon theta (A at the recon theta minus A at the true theta, theta is a magnitude, small angles read high), set by the caller; it is only taken out when kApplySmearBias is true (Corrected()), not an error term; sLo2, sHi2: a second range of its own, the block grid (the slope error of the block position fit), added in quadrature with the first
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
// The est neutron phi range: a proton whose est phi is only known within +-h (rad) has its cos(phi) modulation diluted by sin(h) / h, D is the mean of that over the protons of a fit, and P is
// too small by the factor D: the error is |P| (1 / D - 1). h >= pi (the tube covers the axis) counts as D = 0 for that proton. Add per proton, or add the sums of parts (+=).
struct PhiRange {
    double n = 0, sum = 0, sum2 = 0;
    void Add(double h){const double d = h > 1e-9 ? (h < TMath::Pi() ? std::sin(h) / h : 0.0) : 1.0; n++; sum += d; sum2 += d * d;}
    PhiRange& operator+=(const PhiRange& o){n += o.n; sum += o.sum; sum2 += o.sum2; return *this;}
    double D() const {return n > 0 ? sum / n : 1.0;}
    double RelErr() const {const double d = D(); return d > 1e-6 ? 1 / d - 1 : 0.0;}
};
// The error bar of every bin of a phi histogram: sqrt(N), the statistics of the count, with delta_phi, the relative size of the est neutron frame phi range dilution (PhiRange::RelErr, 1 / D - 1, the errPhi of AddAErrToP),
// added in quadrature: sqrt(N + (N delta_phi)^2). The unbinned fits do not use the bins, so this is the drawn error only.
inline void AddPhiBinErrors(TH1* h, double deltaRel){
    for (int b = 1; b <= h->GetNbinsX(); b++){const double c = h->GetBinContent(b); h->SetBinError(b, std::sqrt(c + c * c * deltaRel * deltaRel));}
}
// P carries the errors of A, and with ph the phi range. aEachBeamOnly: A of each proton, so the beam spread only (the range of A is of the mean).
inline void AddAErrToP(PFit& r, const AMean& a, const PhiRange* ph = nullptr, bool aEachBeamOnly = false, const PhiRange* ph2 = nullptr){
    r.pRaw = r.p;
    r.errFit = r.err;
    const double m = std::fabs(a.Mean()), ap = std::fabs(r.p);
    r.errAStat = aEachBeamOnly || m <= 0 ? 0.0 : ap * a.StatErr() / m;
    r.errABeam = ap * kBeamAFrac;
    r.errAModel = ap * kModelAFrac;
    r.errARange = aEachBeamOnly || m <= 0 ? 0.0 : ap * a.RangeErr() / m;
    r.errARange2 = aEachBeamOnly || m <= 0 ? 0.0 : ap * a.RangeErr2() / m; // the block grid range, in quadrature with the first
    // P goes as 1 / A_eff: at A_eff max (rel = the relative A_eff error, terms above in quadrature) it is |P| / (1 + rel), at A_eff min |P| / (1 - rel); the first order error is |P| rel (a 1 sigma propagation; the half span of P / (1 +- rel) differs from it by rel^2 only)
    // errAStat (std(A) / sqrt(n)) is not in rel: A_eff is exact for the fitted tracks, so its spread is not an error on P (errFit and the bootstrap hold the real statistics); it stays as a field for the information rows
    const double rel = ap > 0 ? std::sqrt(r.errABeam * r.errABeam + r.errAModel * r.errAModel + r.errARange * r.errARange + r.errARange2 * r.errARange2) / ap : 0.0;
    r.errA = ap * rel;
    // The biases are corrected, one step each: P = pRaw * A / A_corrected (the fit used the A of the recon theta), then / D of the est neutron phi range, then / D2 of the block grid range.
    // The errors above scale with P, so they are scaled by the same factor and err holds the uncertainties only.
    double p = r.p;
    const double c = a.Mean() - a.smearBias; // A_eff without the recon theta smear; biasSmear is its shift on P whether or not it is applied (kApplySmearBias), so a bias table can show it
    const double smearFac = !aEachBeamOnly && m > 0 && c * a.Mean() > 0 ? a.Mean() / c : 1.0;
    r.biasSmear = p * smearFac - p; if (kApplySmearBias) p *= smearFac;
    const double d1 = ph && ph->D() > 1e-6 ? ph->D() : 1.0, d2 = ph2 && ph2->D() > 1e-6 ? ph2->D() : 1.0;
    r.biasPhi = p / d1 - p; p /= d1;
    r.biasPhi2 = p / d2 - p; if (kApplyBlockPhiDilution) p /= d2; // the block grid step only when applied
    r.dil = d1 * (kApplyBlockPhiDilution ? d2 : 1.0); // p * dil = pRaw, so the fit curve stays on the data
    const double f = r.pRaw != 0 ? p / r.pRaw : 1.0;
    r.p = p; r.errFit *= f; r.errA *= f; r.errAStat *= f; r.errABeam *= f; r.errAModel *= f; r.errARange *= f; r.errARange2 *= f;
    r.errPhi = std::fabs(p) * (1.0 / d1 - 1.0); // the est neutron phi range as an error as well as the correction above: the size of the dilution the range model says is there
    r.err = std::sqrt(r.errFit * r.errFit + r.errA * r.errA); // errPhi is not in err: the same shift is already corrected in p (biases are not errors)
}
// The one split of the error of a corrected P into statistics and systematic, for the phi fit pages and scan_stats.csv (round 2 review): stat = errFit (the likelihood), tot = err (errFit and errA in quadrature),
// syst = what is left, so it holds errABeam, errAModel, errARange and errARange2 (in quadrature, errA; errAStat is not an error, A_eff is exact for the fitted tracks). The biases (biasPhi, biasSmear) are corrected in p and are not errors, so they are not in it.
struct PSplit {double stat = 0, syst = 0, tot = 0, biasSmear = 0, biasPhi = 0, biasPhi2 = 0;}; // bias*: the signed shifts of P, known and not in stat, syst or tot; applied in P: biasPhi always, biasSmear when kApplySmearBias, biasPhi2 when kApplyBlockPhiDilution
inline PSplit SplitPErr(const PFit& r){PSplit s; s.stat = r.errFit; s.tot = r.err; s.syst = std::sqrt(std::max(0.0, r.err * r.err - r.errFit * r.errFit)); s.biasSmear = r.biasSmear; s.biasPhi = r.biasPhi; s.biasPhi2 = r.biasPhi2; return s;}
// The one text line of the biases for a plot box (TLatex): each shift on P with whether it is applied. Biases are separate from the +- of the P line.
inline std::string BiasLine(const PFit& r){return std::string(Form("biases, not in the #pm:  #theta smear %+.3f (%s),  #phi range %+.3f (applied),  block #phi %+.3f (%s)", r.biasSmear, kApplySmearBias ? "applied" : "not applied", r.biasPhi, r.biasPhi2, kApplyBlockPhiDilution ? "applied" : "not applied"));}
// P of an unbinned fit by Newton's method from 0, limited to -1 to 1: derivs(p, d1, d2) gives dlnL/dP and d2lnL/dP2. Stops when P moves less than tol, or when d2 is not negative.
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
// cosPhi: cos(phi) of every proton (a: its A, or null for aFix). parallel: the sums over the protons run on all threads (not when the caller is already one of the threads).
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
// aMean: the A fixed for every proton (its error goes into P), or, with aEach, the A of each proton (aMean is then not used: pass AMean())
inline PFit UnbinnedP(const std::vector<double>& phiDeg, const AMean& aMean, double loDeg = 0, double hiDeg = 360, const std::vector<double>* aEach = nullptr, bool parallel = true, const PhiRange* ph = nullptr, const PhiRange* ph2 = nullptr){
    std::vector<double> cs(phiDeg.size());
    for (size_t i = 0; i < cs.size(); i++) cs[i] = std::cos(phiDeg[i] * TMath::Pi() / 180);
    return UnbinnedPFromCos(cs.data(), (Long64_t)cs.size(), aEach ? aEach->data() : nullptr, aMean, loDeg, hiDeg, parallel, ph, ph2);
}

// A chi2 fit of P in phi bins that carries the phi and theta error of every proton (the unbinned fit and its P stay as they are, this is the second P beside it). The expected count of bin j is
// Nb + Q x_j with Q = P Nb, x_j = <A_i>_j c_j: A_i the A of proton i at its recon theta, <>_j the mean over the protons in bin j, c_j the cos of the bin averaged over its width.
// The phi half-width h_i (rad) of each proton is only in the bin errors, there is no dilution factor in the model. The error of bin j is sqrt(N_j) plus, in quadrature, the phi error as bin migration, N_j <min(1, h_i / bin width)>_j (the share of the protons whose
// phi range reaches over a bin edge), and the theta error, Nb |P| c_j <|A_hi - A_lo| / 2>_j (the A range of the est neutron theta range). Both errors scale with the fit, so P goes in from the last step: 4 steps.
// Each step is a weighted linear fit of (Nb, Q), P = Q / Nb with its error from the covariance. aLo, aHi: A at the two ends of the theta range, hRad: 0 for a proton without a range.
struct ChiFit {double p = 0, err = 0, chi2 = 0; int ndf = 0; bool ok = false; std::vector<double> bx, bn, be, bm, bmig, bth, bhx; double nbar = 0, aD = 0;}; // bx, bn, be, bm: the bin centre (deg), the count, the error and the expected count of every bin with protons; bmig, bth: the phi migration and the theta range part of that error; aD: <A D> of all protons
inline ChiFit ChiSqP(const std::vector<double>& phiDeg, const std::vector<double>& a, const std::vector<double>& aLo, const std::vector<double>& aHi, const std::vector<double>& hRad, int nb = 36, double loDeg = 0, double hiDeg = 360){
    ChiFit r;
    const size_t n = phiDeg.size();
    if (n < 10 || nb < 3 || a.size() != n || aLo.size() != n || aHi.size() != n || hRad.size() != n) return r;
    const double pi = TMath::Pi(), lo = loDeg * pi / 180, w = (hiDeg - loDeg) / nb * pi / 180;
    std::vector<double> cnt(nb, 0.0), sa(nb, 0.0), sr(nb, 0.0), sm(nb, 0.0), cj(nb, 0.0), sh(nb, 0.0); // sh: the sum of the phi half-widths (deg) of the protons of the bin, for the horizontal error bar of the plot
    for (int j = 0; j < nb; j++) cj[j] = (std::sin(lo + (j + 1) * w) - std::sin(lo + j * w)) / w;
    for (size_t i = 0; i < n; i++){
        const int j = (int)std::floor((phiDeg[i] - loDeg) / (hiDeg - loDeg) * nb);
        if (j < 0 || j >= nb) continue;
        const double h = hRad[i];
        cnt[j] += 1; sa[j] += a[i]; sr[j] += 0.5 * std::fabs(aHi[i] - aLo[i]); sm[j] += std::min(1.0, h / w); sh[j] += std::min(h, pi) * 180 / pi;
    }
    double nTot = 0; for (int j = 0; j < nb; j++) nTot += cnt[j];
    if (nTot < 10) return r;
    double p = 0, nbar = nTot / nb, S = 0, Sx = 0, Sxx = 0, Sy = 0, Sxy = 0, det = 1;
    for (int step = 0; step < 4; step++){
        S = Sx = Sxx = Sy = Sxy = 0;
        for (int j = 0; j < nb; j++){
            if (cnt[j] < 1) continue;
            const double x = sa[j] / cnt[j] * cj[j], mig = cnt[j] * sm[j] / cnt[j], th = nbar * std::fabs(p) * std::fabs(cj[j]) * sr[j] / cnt[j];
            const double wt = 1.0 / (cnt[j] + mig * mig + th * th);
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
        const double x = sa[j] / cnt[j] * cj[j], mig = sm[j], th = nbar * std::fabs(p) * std::fabs(cj[j]) * sr[j] / cnt[j];
        const double res = cnt[j] - nbar - q * x;
        const double var = cnt[j] + mig * mig + th * th;
        r.chi2 += res * res / var; used++;
        r.bx.push_back(loDeg + (j + 0.5) * (hiDeg - loDeg) / nb); r.bn.push_back(cnt[j]); r.be.push_back(std::sqrt(var)); r.bm.push_back(nbar + q * x); r.bmig.push_back(mig); r.bth.push_back(th); r.bhx.push_back(sh[j] / cnt[j]);
    }
    { double sAll = 0; for (int j = 0; j < nb; j++) sAll += sa[j]; r.aD = sAll / nTot; }
    r.nbar = nbar;
    r.ndf = used - 2; r.ok = true;
    return r;
}

// The curve N0 (1 + P A cos phi) of the unbinned P in the histogram h (50 bins over 0 to 360, N0 = entries / bins), where the stats box and WritePlotNumbers (fit_values.csv) look for a fit.
// Without chi2: chi2 and ndf stay 0. draw: the curve is drawn with the histogram; otherwise it only sits in the function list, like a fit with option "0".
// A is the fixed A with its error (the stats box shows A +- aErr instead of +- 0).
inline TF1* AddUnbinnedFit(TH1* h, const char* name, const PFit& r, double aFix, double aErr, bool draw){
    TF1* f = new TF1(name, "[0] * (1 + [1] * [2] * [3] * cos(x * TMath::Pi() / 180))", 0, 360); // P and A are the corrected ones, D (the phi dilution of the biases) puts the curve back on the data: P A D = pRaw A raw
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

// The RDataFrame string expressions (Filter, Define, Histo of a Draw string) are compiled by cling when the macro runs, with the optimizer on, and that was most of the time of the plot macros:
// they read small trees, so the code of an expression runs for a few hundred thousand rows only. ".O 0" halved the time of Plot3D (ANA_JIT_O1=1 keeps the default). Not for the macros that read the big trees.
inline void FastJit(){if (!std::getenv("ANA_JIT_O1")) gInterpreter->ProcessLine(".O 0");}

// Bin string "n,lo,hi" for a plot of the ZDC block positions (fDx, fDy): the ZDC is a grid of nCols cells over 400 mm, and every bin holds the same whole number of cells.
// A bin width that is not a multiple of the pitch (a plain 100 bins over 100 mm on a pitch of 400 / 801 mm) holds one cell more in some bins than in the others:
// a bin that starts on a cell center, like the one at x = 0, holds the extra cell, which is a line at x = 0 and y = 0 in the 2D plots and spikes in the slices.
// The bin is k cells wide, the closest width to targetMm, and the bins are centered on the grid: an odd nCols has a cell at 0, so n and k are odd, an even one has an edge at 0, so n is even.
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

// ---- Unbinned fits of a gaussian (the position, energy and residual plots) ----
// The raw values x of the plot enter the likelihood one by one, no bins. In window mode (cell == 0) the density of a value in [lo, hi] is
//   (1 - fb) [ (1 - f2) G(x; mu, s) + f2 G(x; mu2, s2) ] + fb / (hi - lo),
// each G a gaussian normalised over the window (erf), the second gaussian (nGaus 2) and the flat part (flat) optional. In cell mode (cell > 0, the values sit on a grid of that pitch,
// the ZDC blocks) the probability of a value is the gaussian probability of its cell, normalised over [lo, hi].
// Parameters, in this order: mu, s, [mu2, s2, f2 if nGaus is 2], [fb if flat]. The minimiser is a plain Nelder-Mead (no Minuit2: it is not in every ROOT build) and the errors come from the
// inverse of the finite-difference Hessian of -ln L at the minimum, like the P fit's 1 / sqrt(-d2lnL/dP2).
constexpr int kFitNone = 0, kFitCore = 1, kFitBlocks = 2; // the gaussian fit a plot gets (F1_2_Plot3D.cpp drawPlot): none, FitCore (window, background, second gaussian), FitBlocks (block cells)
inline double GausCdf(double z){return 0.5 * std::erfc(-z / 1.4142135623730951);}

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
    const double z1 = GausCdf((m.hi - mu) / s) - GausCdf((m.lo - mu) / s);
    const double z2 = m.nGaus == 2 ? GausCdf((m.hi - mu2) / s2) - GausCdf((m.lo - mu2) / s2) : 1.0;
    if (!(z1 > 1e-12) || !(z2 > 1e-12)) return 1e300;
    const double inv = 1.0 / std::sqrt(2.0 * TMath::Pi()), flatDens = fb / (m.hi - m.lo);
    // the sum over the values for the range [a, z) of x
    const auto sumRange = [&](Long64_t a, Long64_t z){
        double part = 0;
        for (Long64_t i = a; i < z; i++){
            const double v = x[(size_t)i];
            double pdf;
            if (m.cell > 0) pdf = (GausCdf((v + 0.5 * m.cell - mu) / s) - GausCdf((v - 0.5 * m.cell - mu) / s)) / z1;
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
    // the minimiser calls this thousands of times: a long x is summed on all the threads (the range sums are added in range order; the last digits can differ from the serial sum)
    if (x.size() < 200000) return sumRange(0, (Long64_t)x.size());
    double nll = 0;
    for (double part : MapRows((Long64_t)x.size(), sumRange)) nll += part;
    return nll;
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
            std::vector<size_t> idx(n + 1);
            std::iota(idx.begin(), idx.end(), 0);
            std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b){return fv[a] < fv[b];});
            std::vector<std::vector<double>> s2(n + 1); std::vector<double> f2(n + 1);
            for (size_t i = 0; i <= n; i++){s2[i] = s[idx[i]]; f2[i] = fv[idx[i]];}
            s = s2; fv = f2;
            double spread = 0;
            for (size_t i = 1; i <= n; i++) for (size_t k = 0; k < n; k++) spread = std::max(spread, std::fabs(s[i][k] - s[0][k]) / (std::fabs(s[0][k]) + step[k]));
            if (spread < 1e-8 && std::fabs(fv[n] - fv[0]) < 1e-9 * (std::fabs(fv[0]) + 1.0)) break;
            std::vector<double> c(n, 0.0);
            for (size_t i = 0; i < n; i++) for (size_t k = 0; k < n; k++) c[k] += s[i][k] / n;
            auto along = [&](double t){std::vector<double> q(n); for (size_t k = 0; k < n; k++) q[k] = c[k] + t * (s[n][k] - c[k]); return q;}; // t = -1 reflect, -2 expand, 0.5 contract inside, -0.5 contract outside
            const std::vector<double> xr = along(-1.0); const double fr = f(xr);
            if (fr < fv[0]){
                const std::vector<double> xe = along(-2.0); const double fe = f(xe);
                if (fe < fr){s[n] = xe; fv[n] = fe;} else {s[n] = xr; fv[n] = fr;}
            } else if (fr < fv[n - 1]){
                s[n] = xr; fv[n] = fr;
            } else {
                const std::vector<double> xc = along(fr < fv[n] ? -0.5 : 0.5); const double fc = f(xc);
                if (fc < std::min(fr, fv[n])){s[n] = xc; fv[n] = fc;}
                else for (size_t i = 1; i <= n; i++){for (size_t k = 0; k < n; k++) s[i][k] = s[0][k] + 0.5 * (s[i][k] - s[0][k]); fv[i] = f(s[i]);}
            }
        }
        size_t b = 0;
        for (size_t i = 1; i <= n; i++) if (fv[i] < fv[b]) b = i;
        best = s[b];
    }
    return best;
}

// Errors of the parameters p at the minimum of f (-ln L): sqrt of the diagonal of the inverse Hessian, from central differences with steps h. 0 where the Hessian cannot be inverted
// (a parameter at its bound).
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

// The fitted curve as a TF1 of the names of the old binned fits (Constant, Mean, Sigma, [Constant2, Mean2, Sigma2], [Background]) in the function list of h, so the stats box, the fit equation box
// and fit_values.csv read it like before. Height in counts per bin of h (it overlays the histogram), chi2 and NDF 0 (unbinned). Constant = mass * binWidth / (sigma sqrt(2 pi) Z).
inline TF1* AddGausCurve(TH1* h, const char* name, const UGaussFit& r, const UGaussModel& m){
    const double bw = h->GetBinWidth(1), nEff = r.n, root2pi = std::sqrt(2.0 * TMath::Pi());
    const double fb = m.flat ? r.p[m.nGaus == 2 ? 5 : 2] : 0.0, fbErr = m.flat ? r.err[m.nGaus == 2 ? 5 : 2] : 0.0;
    const double f2 = m.nGaus == 2 ? r.p[4] : 0.0;
    const char* form = m.nGaus == 2 ? "gaus(0) + gaus(3) + pol0(6)" : m.flat ? "gaus(0) + pol0(3)" : "gaus";
    TF1* f = new TF1(name, form, m.lo, m.hi);
    auto gauss = [&](int slot, double mu, double s, double muErr, double sErr, double mass){
        const double z = GausCdf((m.hi - mu) / s) - GausCdf((m.lo - mu) / s);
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

// Pearson chi2 of h against the curve f per degree of freedom, bins with at least 1 expected count: only used to decide whether the core fit needs a second gaussian, never to fit.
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

// Block positions (fDx) are discrete cell centers (one bin of h per block, bin width = block pitch). Unbinned fit of the gaussian to the values x, each value with the probability of
// its cell (gaussian integrated over the block width), over the whole axis of h, seeded from the mean and RMS. No windowed refit, since a block cannot be split.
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

// Unbinned fit of the core of the values x of h: a gaussian on a window around the peak (mean +- 2.5 sigma, refitted until it settles), plus a flat background when the plot has one (phi
// difference wrapped at +-180), plus a second wider gaussian when that does not describe the shoulders. h is only used for the seed and the axis.
inline void FitCore(TH1* h, const std::vector<double>& x){
    if (h->GetEntries() < 3) return;

    // Seed from the peak bin and its FWHM, not the quantiles: a flat background (e.g. phi difference, wrapped at
    // +-180) inflates the IQR until the window covers the whole histogram and the fit goes broad.
    double bw = h->GetBinWidth(1);
    // The seed (peak bin, background, FWHM) is read from a lightly smoothed copy: with few entries one noisy bin
    // looked like a one-bin-wide peak and the fit locked onto it.
    std::unique_ptr<TH1> hs(static_cast<TH1*>(h->Clone("fitCoreSeed")));
    hs->SetDirectory(nullptr);
    hs->Smooth(2);
    int pk = hs->GetMaximumBin();
    double mean = hs->GetBinCenter(pk);

    // Flat background level = median bin content (robust to the peak). Only when it is a real fraction of the peak
    // (e.g. phi difference wrapped at +-180) is the background fitted; otherwise the plain gaussian is kept.
    std::vector<double> contents;
    for (int b = 1; b <= h->GetNbinsX(); b++) contents.push_back(hs->GetBinContent(b));
    std::nth_element(contents.begin(), contents.begin() + contents.size() / 2, contents.end());
    double bkg = contents[contents.size() / 2];
    bool useBkg = bkg > 0.05 * hs->GetBinContent(pk);
    if (!useBkg) bkg = 0;

    double half = bkg + 0.5 * (hs->GetBinContent(pk) - bkg);
    int lo = pk, hi = pk;
    while (lo > 1 && hs->GetBinContent(lo - 1) > half) lo--;
    while (hi < h->GetNbinsX() && hs->GetBinContent(hi + 1) > half) hi++;
    double sigma = std::max((h->GetBinCenter(hi) - h->GetBinCenter(lo) + bw) / 2.355, bw);

    const double axLo = h->GetXaxis()->GetXmin(), axHi = h->GetXaxis()->GetXmax();
    const auto inRange = [&](double a, double b){std::vector<double> v; for (double t : x) if (t >= a && t <= b) v.push_back(t); return v;};
    // the window fits: mean and sigma are refitted on mean +- halfWin until they stop moving
    UGaussFit r; UGaussModel m; m.flat = useBkg;
    for (int i = 0; i < 4; i++){
        const double halfWin = useBkg ? std::max(3.0 * sigma, 1.5 * bw) : std::max(2.5 * sigma, 1.5 * bw);
        m.lo = std::max(axLo, mean - halfWin); m.hi = std::min(axHi, mean + halfWin);
        const std::vector<double> v = inRange(m.lo, m.hi);
        if (v.size() < 5) return;
        m.pLo = {m.lo, 0.05 * bw}; m.pHi = {m.hi, m.hi - m.lo};
        std::vector<double> p0 = {mean, sigma}, step = {0.1 * sigma, 0.1 * sigma};
        if (useBkg){
            const double gMass = (hs->GetBinContent(pk) - bkg) * sigma * std::sqrt(2.0 * TMath::Pi()) / bw, fMass = bkg * (m.hi - m.lo) / bw;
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
    if (!useBkg){
        AddFitEquation(h, {kGausEq, "unbinned fit"});
        DrawFitTails(h, g);
        return;
    }
    // A flat background cannot take up shoulders around the core, so the window fit pushes it up to the shoulder level.
    // When the fit is poor, refit the whole range with a second, wider gaussian for the shoulders: the flat part is then
    // set by the far wings, and the narrow gaussian stays the core (Constant, Mean, Sigma).
    if (CurveChi2PerNdf(h, g, 4) > 3){
        const double mm = r.p[0], s = std::fabs(r.p[1]), fb0 = r.p[2], range = axHi - axLo;
        UGaussModel m2; m2.lo = axLo; m2.hi = axHi; m2.nGaus = 2; m2.flat = true;
        m2.pLo = {axLo, bw, mm - 4 * s, 1.5 * s, 0.0, 0.0}; m2.pHi = {axHi, 2 * s, mm + 4 * s, 0.5 * range, 1.0, 0.95};
        const UGaussFit r2 = FitUGaus(inRange(axLo, axHi), m2, {mm, s, mm, 4 * s, 0.3, 0.3 * fb0}, {0.1 * s, 0.1 * s, s, 0.3 * s, 0.05, 0.02});
        if (r2.ok){
            h->GetListOfFunctions()->Remove(g); delete g;
            g = AddGausCurve(h, "fCore2Bkg", r2, m2);
        }
    }
    if (std::string(g->GetName()) == "fCore2Bkg")
        AddFitEquation(h, {kGausEq, "+ Constant2 #times exp(-(x - Mean2)^{2} / 2 Sigma2^{2})", "+ Background", "unbinned fit"});
    else
        AddFitEquation(h, {kGausEq, "+ Background", "unbinned fit"});
    DrawFitTails(h, g);
}

// The first line of a stats box is the histogram's name: "Fit results" when h has a fit function, else what (or "Statistics").
// Set it with h->SetName right before the canvas is painted and saved, and put the old name back after, so Draw ">>name" and gDirectory->Get still find h.
// RECONPHIBL_ESTNEU sits on the block grid: tracks along the x axis pile up at exactly 0 (a spike in the first phi bin). Every fit of the RECONPHIBL_ESTNEU
// (the block phi fits) only uses the protons with phi from kBlockPhiLo to kBlockPhiHi degrees, and says so on its plot.
constexpr double kBlockPhiLo = 0, kBlockPhiHi = 360; // the fit range, the protons with phi exactly 0 or exactly 360 are left out (the spike on the block grid)
// Round 3 also left out exactly 180 (a grid spike with cos = -1); undone on the user's request, 180 is kept again. Only exactly 0 and 360 are left out (within 1e-9 degrees).
inline bool BlockPhiKept(double ph){
    return ph > kBlockPhiLo && ph < kBlockPhiHi && std::fabs(ph) > 1e-9 && std::fabs(ph - 360.0) > 1e-9;
}
inline const char* BlockPhiNote(){return "block phi fit: 0 to 360 deg, protons at exactly 0 or 360 left out (the spike)";}

inline std::string StatsTitle(TH1* h, const std::string& what = ""){
    for (TObject* o : *h->GetListOfFunctions()) if (dynamic_cast<TF1*>(o)) return "Fit results";
    return what.empty() ? "Statistics" : what;
}

// Appends the fit of h (first fit function on it) to fit_values.csv in the folder of plotPath. The first write to a
// file in a run truncates it, so reruns do not pile up.
inline void WriteFitValues(TH1* h, const std::string& plotPath, std::set<std::string>& started){
    TF1* f = nullptr;
    for (TObject* o : *h->GetListOfFunctions()) {
        if ((f = dynamic_cast<TF1*>(o))) break;
    }
    if (!f) return;
    const std::string csv = std::string(gSystem->GetDirName(plotPath.c_str())) + "/fit_values.csv";
    FILE* outCsv = fopen(csv.c_str(), started.insert(csv).second ? "w" : "a");
    if (!outCsv) return;
    if (started.insert(csv + "#header").second) fprintf(outCsv, "plot,function,entries,chi2,ndf,parameter,value,error\n");
    for (int i = 0; i < f->GetNpar(); i++) {
        fprintf(outCsv, "%s,%s,%.0f,%.6g,%d,%s,%.8g,%.4g\n", gSystem->BaseName(plotPath.c_str()), f->GetName(), h->GetEntries(), f->GetChisquare(), f->GetNDF(), f->GetParName(i), f->GetParameter(i), f->GetParError(i));
    }
    fclose(outCsv);
}

// Appends entries, mean and standard deviation of h (x, and y too for 2D histograms) to stats.csv in the folder of
// plotPath. Same truncate-on-first-write rule as WriteFitValues.
inline void WriteHistStats(TH1* h, const std::string& plotPath, std::set<std::string>& started){
    const std::string file = std::string(gSystem->GetDirName(plotPath.c_str())) + "/stats.csv";
    FILE* out = fopen(file.c_str(), started.insert(file).second ? "w" : "a");
    if (!out) return;
    if (started.insert(file + "#header").second) fprintf(out, "plot,entries,mean,sd,mean_y,sd_y\n");
    fprintf(out, "%s,%.0f,%.8g,%.8g", gSystem->BaseName(plotPath.c_str()), h->GetEntries(), h->GetMean(1), h->GetStdDev(1));
    if (h->GetDimension() == 2) fprintf(out, ",%.8g,%.8g\n", h->GetMean(2), h->GetStdDev(2));
    else fprintf(out, ",,\n");
    fclose(out);
}

// Appends one row (the numbers drawn on a graph, not a histogram) to stats.csv in the folder of plotPath, after a header
// row written once per file. Same truncate-on-first-write rule as WriteHistStats; header and row are comma-joined strings.
// name: the csv in the plot's folder, for a second table with its own header next to stats.csv
inline void WriteStatsRow(const std::string& plotPath, const std::string& header, const std::string& row, std::set<std::string>& started, const std::string& name = "stats.csv"){
    const std::string file = std::string(gSystem->GetDirName(plotPath.c_str())) + "/" + name;
    FILE* out = fopen(file.c_str(), started.insert(file).second ? "w" : "a");
    if (!out) return;
    if (started.insert(file + "#header").second) fprintf(out, "%s\n", header.c_str());
    fprintf(out, "%s\n", row.c_str());
    fclose(out);
}

// Every number worth keeping from one saved plot: stats.csv always, fit_values.csv when it has a fit.
inline void WritePlotNumbers(TH1* h, const std::string& plotPath, std::set<std::string>& started){
    WriteHistStats(h, plotPath, started);
    WriteFitValues(h, plotPath, started);
}

// The crop of every pdf to its content (python/crop_pdfs.py in the run folder, plot.sh runs it last
// too): called at the end of the macros that write plots, so a single macro run leaves finished plots.
inline void BoxAndCropPlots(){
    if (std::getenv("PLOT_PIPELINE")) return; // plot.sh / Plot.pbs run the crop after all lanes finished; running them here races with other lanes
    for (const char* script : {"python/crop_pdfs.py"})
        if (!gSystem->AccessPathName(script)) gSystem->Exec((std::string("python3 -I ") + script + " plots").c_str());
}

// TreeColumns.h includes FitCore.h itself: include FitCore.h before TreeColumns.h, never the other way round (Columns and MakeHist are used below).
#include "TreeColumns.h"

// The name of the phi on the x axis, from the branch or expression that is fitted: CEPHI_NEUFRAME (true CE phi about the true neutron), RECONPHI_ESTNEU, RECONPHIBL_ESTNEU (block), or the lab phi (no neutron frame).
inline std::string PhiAxisName(const std::string& phiBranch){
    if (phiBranch.rfind("CEPhiNeu", 0) == 0) return "CEPHI_NEUFRAME";
    if (phiBranch.rfind("phiReDLab", 0) == 0) return "recon block phi about the lab z axis";
    if (phiBranch.rfind("phiReLab", 0) == 0) return "recon phi about the lab z axis";
    if (phiBranch.rfind("phiReD", 0) == 0 || phiBranch.rfind("phiRelND", 0) == 0) return "RECONPHIBL_ESTNEU"; // phiRelND: the same angle in AnglesRaw (rad), used by F9_PlotReconNew.cpp
    if (phiBranch.rfind("phiRe", 0) == 0) return "RECONPHI_ESTNEU";
    if (phiBranch.find("LastPhiLab") != std::string::npos) return "CE phi about the lab z axis";
    return "Angle";
}
// phi histogram (50 bins) of t with the polarization fit N(phi) = N0 (1 + P A_eff cos(phi)): N0 = entries / bins (the protons that pass cut) and A_eff = sum_i N_i AP(theta_i) / N0 are fixed, only P is fitted.
// theta_i is the own theta of each of those protons, no theta bins (AEffOfTheta, FitCore.h); thetaBranch is the theta of the plot in degrees, the CETHETA_NEUFRAME for a CEPHI_NEUFRAME and the RECONTHETA_ESTNEU for a RECONPHI_ESTNEU.
// Used by F9_PlotReconNew.cpp.
// notes: extra text lines under the fit formula (which frame the angles are in, which neutron).
// range: {thetaMin, thetaMax, phiHalf} branches (degrees, degrees, rad) of the est neutron range of each proton (CalcAPandT.cpp), none for a fit with no est neutron frame. With them A_eff gets the
// theta range error (A at the two ends, AMean) and P the phi range error (PhiRange), and the side box splits the errors of A_eff and P by source.
// range2: the same three branches for the block grid range alone (the slope error of the block position fit, a range of its own in quadrature), only on the block fits.
inline double gPTrue = -99; // the true P of the sim (PPValue), set by F9_PlotReconNew.cpp, for the pull on the phi fit pages; -99 = not set
inline void PhiCosFit(TCanvas* canvas, TTree* t, const std::string& phiBranch, const std::string& thetaBranch, const std::string& cut, const std::string& name, const std::string& title, const std::string& path, const std::vector<std::string>& notes = {}, const std::string& aBranch = "", const std::vector<std::string>& range = {}, const std::vector<std::string>& range2 = {}, int color = -1, double aSmearBias = 0, int nBins = 50, const std::string& pText = "", const std::vector<std::vector<double>>* preCols = nullptr){ // pText: the P part of the second line when not empty (P with its stat and syst errors from the error budget), else P +- err of this fit // aSmearBias: the signed A_eff bias of the smeared recon theta, corrected in A_eff and P (0 none) // preCols: the columns already in memory, in the order of the expressions below (phi, theta, A if aBranch, range, range2); t and cut are not read then (t may be nullptr) // color: the histogram line, -1 the CE color // nBins: phi bins of the plot
    canvas->Clear(); canvas->SetRightMargin(0.25); canvas->SetTopMargin(0.17);
    TH1* h = MakeHist(name + "(" + std::to_string(nBins) + ",0,360)");
    std::vector<double> phiAll;
    AMean aMean; // A_eff of the protons of the fit, with its error
    PhiRange phiRange, phiRange2; // the est neutron phi range of those protons, and the block grid one
    double deltaPhiRel = -1; // delta_phi in the bin error bars (AddPhiBinErrors), -1 for a fit with no est neutron phi range: sqrt(N) only
    if (h){
        std::vector<std::string> exprs = {phiBranch, thetaBranch};
        if (!aBranch.empty()) exprs.push_back(aBranch); // the A the model weighted each event with (LastAP), used as it is
        const size_t iRange = exprs.size();
        if (range.size() == 3) for (const auto& r : range) exprs.push_back(r); // est neutron range: thetaMin, thetaMax (degrees), phi half width (rad)
        const size_t iRange2 = exprs.size();
        if (range2.size() == 3) for (const auto& r : range2) exprs.push_back(r); // block grid range: thetaMin, thetaMax (degrees), phi half width (rad)
        std::vector<std::vector<double>> colsOwn;
        if (!preCols) colsOwn = Columns(t, exprs, cut); // phi, theta (degrees), A (if aBranch), range (if range), range2 (if range2)
        const std::vector<std::vector<double>>& cols = preCols ? *preCols : colsOwn;
        phiAll = cols[0];
        const double apScale = ReadSettings().at("APScale"); // settings.csv from the sim, read once
        for (size_t k = 0; k < phiAll.size(); k++){
            h->Fill(phiAll[k]);
            const double a = aBranch.empty() ? AEffOfTheta(cols[1][k], apScale) : cols[2][k];
            const bool r1 = range.size() == 3 && std::isfinite(cols[iRange][k]) && std::isfinite(cols[iRange + 1][k]);
            const bool r2 = range2.size() == 3 && std::isfinite(cols[iRange2][k]) && std::isfinite(cols[iRange2 + 1][k]);
            aMean.Add(a, r1 ? AEffOfTheta(cols[iRange][k], apScale) : a, r1 ? AEffOfTheta(cols[iRange + 1][k], apScale) : a, r2 ? AEffOfTheta(cols[iRange2][k], apScale) : a, r2 ? AEffOfTheta(cols[iRange2 + 1][k], apScale) : a);
            if (r1 && std::isfinite(cols[iRange + 2][k])) phiRange.Add(cols[iRange + 2][k]);
            if (r2 && std::isfinite(cols[iRange2 + 2][k])) phiRange2.Add(cols[iRange2 + 2][k]);
        }
        aMean.smearBias = aSmearBias;
        canvas->SetTopMargin(0.17); // room for the three text lines above the plot, the P line included
        if (range.size() == 3){deltaPhiRel = phiRange.RelErr(); AddPhiBinErrors(h, deltaPhiRel);} // delta_phi: the est neutron frame phi range dilution of the protons
        h->Draw("hist"); h->Draw("E same"); // the histogram with the fit curve, then the error bars on every phi bin: sqrt(N) with sigma_phi / D added in quadrature when the fit has a phi range
    }
    if (!h || h->GetEntries() < 10){canvas->SetRightMargin(0.30); canvas->SetTopMargin(0.1); return;}
    canvas->SetTopMargin(0.17); // room for the three text lines above the plot, the P line included
    const double nFit = h->GetEntries();
    h->SetTitle((title + Form(", %d phi bins of %.1f deg", nBins, 360.0 / nBins) + ";" + PhiAxisName(phiBranch) + " (degrees);Count").c_str());
    h->SetLineColor(color >= 0 ? color : CbCE()); // CE protons are vermillion
    const PFit uf = UnbinnedP(phiAll, aMean, kBlockPhiLo, kBlockPhiHi, nullptr, true, range.size() == 3 ? &phiRange : nullptr, range2.size() == 3 ? &phiRange2 : nullptr); // unbinned fit of every proton's phi (FitCore.h), A fixed to A_eff
    TF1& fit = *AddUnbinnedFit(h, "fPhiCos", uf, aMean.Corrected(), aMean.Err(), true);
    fit.SetParameter(0, nFit / nBins);
    fit.SetLineColor(kBlack);
    {TLine* meanLine = new TLine(0, nFit / nBins, 360, nFit / nBins); meanLine->SetLineStyle(3); meanLine->SetLineWidth(2); meanLine->SetLineColor(kBlack); h->GetListOfFunctions()->Add(meanLine);} // dotted line at the mean bin content (N0), the cosine swings around it
    double yTop = 0; for (int b = 1; b <= h->GetNbinsX(); b++) yTop = std::max(yTop, h->GetBinContent(b) + h->GetBinError(b)); // the highest error bar, so none runs past the frame
    h->SetMinimum(0); h->SetMaximum(1.1 * yTop);
    h->SetName("Fit results"); // the first line of the stats box is the histogram name
    canvas->Update();
    if (auto* st = (TPaveStats*)h->FindObject("stats")){st->SetX1NDC(0.76); st->SetX2NDC(0.995); st->SetY1NDC(0.55); st->SetY2NDC(0.83);}
    TLatex tx; tx.SetNDC(); tx.SetTextSize(0.028);
    tx.DrawLatex(0.13, 0.925, "Unbinned fit  N(#phi) #propto N_{0} (1 + P #upoint A_{eff} cos#phi) (every proton, no bins), N_{0} = protons / bins, fixed");
    const double pStat = uf.errFit; // statistics: the likelihood (the spread of AP over the tracks is not a random error, A_eff is exact for these tracks)
    const double pSyst = SplitPErr(uf).syst; // one function (SplitPErr) for the page, scan_stats.csv and the budget; the phi dilution is corrected in P, not added as an error
    const double pTot = SplitPErr(uf).tot;
    tx.DrawLatex(0.13, 0.89, Form("%s = %.4f #pm %.4f", AEffEq(), aMean.Corrected(), aMean.Err()));
    const std::string pLine = !pText.empty() ? "#bf{" + pText + "}" : std::string(gPTrue > -90 ? Form("#bf{P = %.3f #pm %.3f (stat) #pm %.3f (syst)}, pull %+.1f (total error %.3f)", uf.p, pStat, pSyst, (uf.p - gPTrue) / pTot, pTot) : Form("#bf{P = %.3f #pm %.3f (stat) #pm %.3f (syst)} (total error %.3f)", uf.p, pStat, pSyst, pTot)); // pText: the P with the error budget stat and syst from F9
    tx.DrawLatex(0.13, 0.855, pLine.c_str());
    tx.SetTextSize(0.026);
    tx.DrawLatex(0.13, 0.80, BiasLine(uf).c_str()); // the biases of this P, shown apart from the +- above
    for (size_t i = 0; i < notes.size(); i++) tx.DrawLatex(0.13, 0.766 - 0.034 * i, notes[i].c_str());
    canvas->Modified(); canvas->Update();
    canvas->SaveAs(path.c_str());
    canvas->SetRightMargin(0.30); canvas->SetTopMargin(0.1);
}
