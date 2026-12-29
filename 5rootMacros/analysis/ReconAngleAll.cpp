#include <TFile.h>
#include <ROOT/TBufferMerger.hxx>
#include <TChain.h>
#include <TTree.h>
#include <ROOT/RDataFrame.hxx>
#include <ROOT/TTreeProcessorMT.hxx>
#include <TDatabasePDG.h>
#include <TRandom3.h>
#include <TParticlePDG.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <string>
#include <set>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "FitCore.h"
#include "SeedExtend.h"
#include "CeTracks.h"
#include "Misalign.h"
#include <chrono>
#include <fstream>
#include <thread>

// One tracker point from the read pass, flat per slot
struct Point {int eventID, trackID, pdg, parentID; double x, y, z, xD, yD, zD; ULong64_t entry;};

struct FitResult {
    double x0, y0, bx, by;
    double x0D, y0D, bxD, byD;
    double BlockX(double z) const {return x0D + bxD * z;}
    double BlockY(double z) const {return y0D + byD * z;}
};
// Points of one track, struct of arrays
struct Track {
    std::vector<double> x, y, z, xD, yD, zD;
    std::vector<int> rank; // weight rank of each point = its plane's position among hit planes; empty = rank in z
    std::size_t size() const {return z.size();}
    void clear(){ // empties the track, keeps capacity
        x.clear(); y.clear(); z.clear(); xD.clear(); yD.clear(); zD.clear();
        rank.clear();
    }
    void push(double x_, double y_, double z_, double xD_, double yD_, double zD_){
        x.push_back(x_); y.push_back(y_); z.push_back(z_); xD.push_back(xD_); yD.push_back(yD_); zD.push_back(zD_);
    }
};

// Reads files [lo, hi) to warm the page cache for the next group (LCRC: 11.6 s cold, 3.3 s warm)
static void PrefetchFiles(const std::vector<std::string>& names, std::size_t lo, std::size_t hi){
    std::vector<char> buf(8u << 20);
    for (std::size_t i = lo; i < hi; i++){
        std::ifstream f(names[i], std::ios::binary);
        while (f) f.read(buf.data(), (std::streamsize)buf.size());
    }
}
// Line fit weight by z rank: ranks 0, 1 weight 1, rank 2 0.5, later 0.25
static double WeightOfRank(std::size_t rank){return rank < 2 ? 1.0 : (rank == 2 ? 0.5 : 0.25);}
// Weight of point i, k = its sorted position; event tracks use the plane rank
static double PointWeight(const Track& t, std::size_t i, std::size_t k){return WeightOfRank(t.rank.empty() ? k : (std::size_t)t.rank[i]);}

// Weighted LS line x = x0 + bx z, y = y0 + by z (block: block positions only, zD != 0)
// Outputs left alone (NAN) with fewer than 2 points or no spread in z
static void LineFit(const Track& t, bool block, double& x0, double& y0, double& bx, double& by){
    const std::vector<double>& X = block ? t.xD : t.x; const std::vector<double>& Y = block ? t.yD : t.y; const std::vector<double>& Z = block ? t.zD : t.z;
    // sorted by z once (ties by index): position = rank; per thread, no allocation per fit
    thread_local std::vector<std::size_t> idx;
    idx.clear();
    for (std::size_t i = 0; i < t.size(); i++) {
        if (block && t.zD[i] == 0.0) {continue;}
        idx.push_back(i);
    }
    if (idx.size() < 2) {return;}
    std::stable_sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b){return Z[a] < Z[b];});
    double sw = 0.0, meanX = 0.0, meanY = 0.0, meanZ = 0.0;
    for (std::size_t k = 0; k < idx.size(); k++) {
        const std::size_t i = idx[k];
        const double w = PointWeight(t, i, k);
        sw += w; meanX += w * X[i]; meanY += w * Y[i]; meanZ += w * Z[i];
    }
    meanX /= sw; meanY /= sw; meanZ /= sw;

    double Szz = 0.0, Szx = 0.0, Szy = 0.0;
    for (std::size_t k = 0; k < idx.size(); k++) {
        const std::size_t i = idx[k];
        const double w = PointWeight(t, i, k), dz = Z[i] - meanZ;
        Szz += w * dz * dz;
        Szx += w * dz * (X[i] - meanX);
        Szy += w * dz * (Y[i] - meanY);
    }
    if (std::abs(Szz) >= 1e-20) {
        bx = Szx / Szz; by = Szy / Szz;
        x0 = meanX - bx * meanZ; y0 = meanY - by * meanZ;
    }
}

FitResult fitTrack(const Track& t){
    FitResult fit{NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN};
    LineFit(t, false, fit.x0, fit.y0, fit.bx, fit.by);
    LineFit(t, true, fit.x0D, fit.y0D, fit.bxD, fit.byD);
    return fit;
}

// RMS transverse distance (mm) to the line and R^2 (x and y together)
// rms NAN with no points; r2 NAN with fewer than 3 points or no spread
static void FitQuality(const Track& t, double x0, double y0, double bx, double by, bool block, double& rms, double& r2){
    double sx = 0, sy = 0; int n = 0;
    for (std::size_t i = 0; i < t.size(); i++) {
        if (block && t.zD[i] == 0.0) {continue;}
        sx += block ? t.xD[i] : t.x[i]; sy += block ? t.yD[i] : t.y[i]; n++;
    }
    if (n == 0) {rms = NAN; r2 = NAN; return;}
    const double mx = sx / n, my = sy / n;
    double ssRes = 0, ssTot = 0;
    for (std::size_t i = 0; i < t.size(); i++) {
        if (block && t.zD[i] == 0.0) {continue;}
        const double x = block ? t.xD[i] : t.x[i], y = block ? t.yD[i] : t.y[i], z = block ? t.zD[i] : t.z[i];
        const double rx = x - (x0 + bx * z), ry = y - (y0 + by * z);
        ssRes += rx * rx + ry * ry;
        ssTot += (x - mx) * (x - mx) + (y - my) * (y - my);
    }
    rms = std::sqrt(ssRes / n);
    r2 = (n >= 3 && ssTot > 0) ? 1.0 - ssRes / ssTot : NAN;
}

// RMS transverse distance (mm) of block hits [lo, hi) to the line; NAN with no hits
static double ResidualRmsHits(const Track& t, const std::vector<std::size_t>& hits, std::size_t lo, std::size_t hi, double x0, double y0, double bx, double by){
    double sum = 0.0;
    for (std::size_t k = lo; k < hi; k++) {
        const std::size_t i = hits[k];
        const double rx = t.xD[i] - (x0 + bx * t.zD[i]), ry = t.yD[i] - (y0 + by * t.zD[i]);
        sum += rx * rx + ry * ry;
    }
    return hi > lo ? std::sqrt(sum / (hi - lo)) : NAN;
}

// Closest approach (mm) of the line to the beam axis
static double ImpactToAxis(double x0, double y0, double bx, double by){
    const double slope = std::hypot(bx, by);
    return slope > 0 ? std::fabs(x0 * by - y0 * bx) / slope : std::hypot(x0, y0);
}

// theta and phi (rad, phi in [0, 2 pi)) of the line with slopes bx, by
static void SlopeAngles(double bx, double by, double& theta, double& phi){
    theta = std::atan2(std::hypot(bx, by), 1.0);
    phi = std::atan2(by, bx);
    if (phi < 0) {phi += 2.0 * M_PI;}
}

// index of the last carbon block centre at or before z, -1 if none
static int BlockUpstreamOf(const std::vector<double>& blockZ, double z){
    return int(std::upper_bound(blockZ.begin(), blockZ.end(), z) - blockZ.begin()) - 1;
}

// nuclei (pdg >= 1e9) charged when Z > 0; unknown pdg kept
static bool IsCharged(int pdg){
    const int a = pdg < 0 ? -pdg : pdg;
    if (a >= 1000000000) return (a / 10000) % 1000 > 0;
    const TParticlePDG* p = TDatabasePDG::Instance()->GetParticle(pdg);
    return p == nullptr || p->Charge() != 0.;
}

namespace recon {

constexpr int kMaxPlanes = 32; // Row::nChargedPlane size: nBlocks * (2 + nAdditionalTrackers) planes
constexpr double kTubeSigmas = 2.0; // holds 92% of CE vertices (801x801 run); PlotTubeDebug.cpp repeats this number

// Per-event EventSummary counts; -1 without the row, tree or column
// zdcKEAll: true KE sum of all particles at the ZDC (MeV)
struct EvCounts {int zdcCharged = -1, trackerHits = -1, trackerTracks = -1; double zdcKEAll = -1;};
struct EvHits {std::vector<long> planes; std::vector<int> perPlane;};

// Everything the event loop reads and never changes
struct Setup {
    std::vector<double> blockZ, planeZ;
    double halfBlockMm = 0, hitSigmaMm = 0, zdcResA = 0, zdcResB = 0;
    int trackerSkip = 0;
    std::map<int, std::set<int>> ceTracks;
    std::vector<EvCounts> evCountsOf;
    std::vector<EvHits> evHitsOf;
};

struct Row {
    int eventID, isFromCE, nHits; // event level values live in EvRow, not on the rows
    double theta, phi, dTheta, dPhi, x0D, y0D, bxD, byD;
    double xVertex, yVertex, zVertex, zBxRecon;
    double resRms, resDRms, impact, impactD, r2, r2D, firstXD, firstYD, lastX, lastY, lastXD, lastYD, resHalfRatioD;
    int tubeBlock;
    int nSharedPlanes = 0; // planes of this fit with more than 1 front face hit in the event (0 = clean track)
    int trackNo = 0, nPlanesUsed = 0, nCEUsed = 0, nOtherUsed = 0, evClass = -1; // trackNo: finder order (0 first); class: 0 CE only, 1 CE mix, 2 non-CE
    int nProtonUsed = 0, nPionUsed = 0, nKaonUsed = 0, nNucleusUsed = 0; // non-CE-child hits by pdg; nuclei = pdg above 1e9
    double tubeZ0, tubeZ1, tubeRadius, tubeX0, tubeY0, tubeX1, tubeY1, thetaNMin, thetaNMax, phiNMid, phiNHalf;
    double thetaRelN, thetaRelNMin, thetaRelNMax, phiRelN, phiRelNHalf, thetaRelND, thetaRelNDMin, thetaRelNDMax, phiRelND, phiRelNDHalf; // proton angles in the frame of the estimated neutron
    double thetaRelNDBMin, thetaRelNDBMax, phiRelNDBHalf, thetaLabDBMin, thetaLabDBMax, phiLabDBHalf; // block grid range only: est neutron frame and about the lab z axis
};

// Event level values: repeated on every AnglesRaw row, once in Events
struct EvCols {
    int inCE = 0, nChargedParticle = 0, nZdcCharged = -1, nTrackerHitsEv = -1, nTrackerTracksEv = -1, nMaxChargedPerPlaneEv = 0, nPlanesHitEv = 0;
    int nChargedPlane[kMaxPlanes] = {}; // charged hits on tracker plane i
    double zdcKEAll = -1.0, zdcKEAllD = NAN; // true / smeared KE sum of every particle at the ZDC
    int nCEPartEv = 0, nOtherPartEv = 0, nCERecoEv = 0, nOtherRecoEv = 0; // particles that entered a tracker (CE children, others) and those in a fit
    int nRecoEv = 0; // the fits (AnglesRaw rows) of the event
};
// One row of the Events tree (the tally uses front face tracker hits, any particle)
struct EvRow : EvCols {
    int eventID = 0;
    int nHitPlane[kMaxPlanes] = {}; // front face tracker hits on plane i
    int trkClassEv = 0, nPureEv = 0, nPureCEEv = 0, nMixedCEEv = 0, nMixedNoCEEv = 0, nMissingEv = 0, nMissingCEEv = 0, nTrueEv = 0, nTrueCEEv = 0, nPureTrueEv = 0, maxHitEv = 0, maxHitLastEv = 0, chainLenEv = 0;
    // trkClassEv: 0 no CE with 2+ hits, 1 CE (pure track), 2 CE mix
    // nPure*: pure tracks; nTrue*: true tracks with 2+ hits; maxHit*, chainLen: longest track / run
    std::vector<int> trueLastPlane, trueKind; // last tracker per true track (1 = first): 0 non-CE, 1 CE mixed only, 2 CE pure
};

} // namespace recon

// One pass over EventSummary: event counts and planes hit
static bool ReadEventSummary(recon::Setup& st){
    using recon::EvCounts; using recon::EvHits;
    const std::vector<double>& planeZ = st.planeZ;
    TChain es("EventSummary");
    es.Add("output0_t*.root");
    if (es.LoadTree(0) < 0 || !es.GetBranch("hitTrackerZ")){Error("ReconAngleAll", "no EventSummary hitTrackerZ (run a sim built after the per-tracker hit columns)"); return false;}
    ROOT::RDataFrame dfEsAll(es);
    ROOT::RDF::RNode dfEs = dfEsAll;
    for (const char* col : {"nZdcCharged", "nTrackerHitsEv", "nTrackerTracksEv"}){
        if (!es.GetBranch(col)) dfEs = dfEs.Define(col, []{return (int)-1;}); // a sim run before that column
    }
    if (!es.GetBranch("zdcKEAll")) dfEs = dfEs.Define("zdcKEAll", []{return -1.0;}); // a sim run before that column
    struct SummaryRow {int eventID; EvCounts counts; EvHits hits;};
    std::vector<std::vector<SummaryRow>> slotRows(dfEsAll.GetNSlots());
    dfEs.ForeachSlot([&](unsigned slot, int eventID, int nZ, int nH, int nT, double keAll, const ROOT::RVec<double>& hz){
        EvHits h;
        std::vector<long> zl(hz.size());
        for (std::size_t i = 0; i < hz.size(); i++) zl[i] = std::lround(hz[i] * 1000.0);
        std::vector<long> sorted = zl;
        std::sort(sorted.begin(), sorted.end());
        for (std::size_t a = 0, b; a < sorted.size(); a = b) {
            for (b = a + 1; b < sorted.size() && sorted[b] == sorted[a]; b++) {}
            h.planes.push_back(sorted[a]); // every plane hit counts for the weight rank
        }
        // a hit counts for the nearest planeZ within 1 mm, else dropped
        h.perPlane.assign(planeZ.size(), 0);
        for (std::size_t i = 0; i < hz.size(); i++) {
            const int k = misalign::PlaneOf(planeZ, hz[i]);
            if (k >= 0) h.perPlane[k]++;
        }
        slotRows[slot].push_back(SummaryRow{eventID, EvCounts{nZ, nH, nT, keAll}, std::move(h)});
    }, {"fEvent", "nZdcCharged", "nTrackerHitsEv", "nTrackerTracksEv", "zdcKEAll", "hitTrackerZ"});
    int maxEvent = -1;
    for (const auto& rows : slotRows) for (const auto& r : rows) maxEvent = std::max(maxEvent, r.eventID);
    st.evCountsOf.assign(maxEvent + 1, EvCounts());
    st.evHitsOf.assign(maxEvent + 1, EvHits());
    for (auto& rows : slotRows) for (auto& r : rows){st.evCountsOf[r.eventID] = r.counts; st.evHitsOf[r.eventID] = std::move(r.hits);}
    return true;
}

static bool ReadSetup(recon::Setup& st){
    // Carbon block centres (mm, ascending) and half thickness, for the vertex tube
    const auto settings = ReadSettings();
    const StackLayout stackLay = StackZ(settings);
    st.blockZ = stackLay.blockZ;
    st.halfBlockMm = settings.at("CarbonThickness") * 1000.0 / 2.0;
    // tracker hit error (mm) = pitch / sqrt(12); tracker is 400 mm over nCols_blocks cells
    st.hitSigmaMm = 400.0 / settings.at("nCols_blocks") / std::sqrt(12.0);
    st.trackerSkip = (settings.count("trackerEfficiency") && settings.at("trackerEfficiency") < 1.0) ? 1 : 0; // inefficient trackers: a track may skip one plane

    // CE neutrons: event -> CE track IDs (CeTracks.h)
    if (!CarbonCeTracks(st.blockZ, st.halfBlockMm, stackLay.zdcFront, st.ceTracks, "ReconAngleAll")) return false;

    // per event: sorted hit planes (z in um) and charged hits per plane
    st.planeZ = stackLay.planeZ;
    if ((int)st.planeZ.size() > recon::kMaxPlanes){Error("ReconAngleAll", "%d tracker planes, at most %d have a nChargedPlane column", (int)st.planeZ.size(), recon::kMaxPlanes); return false;}
    // ZDC smearing as 9stepping.cc: sigma = KE * sqrt(a^2 / KE[GeV] + b^2), floored at 0
    st.zdcResA = settings.count("resStochastic") ? settings.at("resStochastic") : 0.0;
    st.zdcResB = settings.count("resConstant") ? settings.at("resConstant") : 0.0;
    return ReadEventSummary(st);
}

using Buckets = std::vector<std::vector<std::vector<Point>>>; // [slot][shard]

// Points go into the bucket of shard event % nShards, so each shard reads only its own
static Buckets ReadBuckets(const char* rawTree, const std::vector<std::string>& names, std::size_t lo, std::size_t hi, unsigned nShards){
    TChain group(rawTree);
    for (std::size_t i = lo; i < hi; i++) group.Add(names[i].c_str());
    ROOT::RDataFrame df0(group);
    auto df = WithEntryNumber(df0, df0.GetNSlots()); // entryNo: true entry row (rdfentry_ is wrong under MT); orders the points of a track
    Buckets buckets(df.GetNSlots(), std::vector<std::vector<Point>>(nShards));
    // A tracker hit is its entry row (boundaryType 0)
    // guard: the sim writes only charged particles (6detector.hh)
    // PDG table loaded once here so threads only read it
    TDatabasePDG::Instance()->GetParticle(2212);
    // typed lambda: a string Filter is JIT-compiled and fails on the Mac cling
    // Filter node: other branches are read only for passing rows
    df.Filter([](int boundaryType, int pdg){return boundaryType == 0 && IsCharged(pdg);}, {"boundaryType", "pdg"})
      .ForeachSlot([&](unsigned slot,
        int eventID, int trackID, int pdg,
        double x, double y, double z, double xD, double yD, double zD, int ParentID, ULong64_t entry){
        const unsigned shard = (unsigned)eventID % nShards;
        buckets[slot][shard].push_back({eventID, trackID, pdg, ParentID, x, y, z, xD, yD, zD, entry});
    }, {"fEvent", "TrackID", "pdg", "fX", "fY", "fZ", "fDx", "fDy", "fDz", "ParentID", "entryNo"});
    return buckets;
}

namespace recon {

struct Key {ULong64_t track; double z; std::uint32_t idx;};

// one shard's points in sorted order; runs = (begin, end) per track
struct ShardPoints {
    std::vector<Point> pts;
    std::vector<Key> keys;
    std::vector<std::pair<std::size_t, std::size_t>> runs;
    const Point& at(std::size_t i) const {return pts[keys[i].idx];}
};

// runs [firstRun, endRun) are one event
struct EventJob {std::size_t firstRun, endRun; int nCharged, maxPerPlane, nPlanes;};

} // namespace recon

static recon::ShardPoints SortShardPoints(Buckets& buckets, unsigned shard){
    recon::ShardPoints sp;
    // Points are sorted and de-duplicated per track below, so merge order does not matter
    // All points of an event are in one shard, sorted by track then z
    // pdg is not in the key: trackID is unique within an event
    std::vector<Point>& pts = sp.pts;
    std::size_t nPts = 0;
    for (const auto &slotBuckets : buckets) nPts += slotBuckets[shard].size();
    pts.reserve(nPts);
    for (auto &slotBuckets : buckets) {
        pts.insert(pts.end(), slotBuckets[shard].begin(), slotBuckets[shard].end());
        slotBuckets[shard].clear(); slotBuckets[shard].shrink_to_fit();
    }
    // Sorts 24-byte keys (event+track, z); other fields only break ties
    std::vector<recon::Key>& keys = sp.keys;
    keys.resize(pts.size());
    for (std::size_t i = 0; i < pts.size(); i++) {
        keys[i] = {(ULong64_t(std::uint32_t(pts[i].eventID)) << 32) | std::uint32_t(pts[i].trackID), pts[i].z, std::uint32_t(i)};
    }
    std::sort(keys.begin(), keys.end(), [&](const recon::Key &a, const recon::Key &b){
        if (a.track != b.track) return a.track < b.track;
        if (a.z != b.z) return a.z < b.z;
        const Point &p = pts[a.idx], &q = pts[b.idx];
        return std::tie(p.x, p.y, p.zD, p.xD, p.yD, p.entry) < std::tie(q.x, q.y, q.zD, q.xD, q.yD, q.entry);
    });
    // every run counts toward the event's track number, even if dropped below
    std::vector<std::pair<std::size_t, std::size_t>>& runs = sp.runs;
    for (std::size_t i = 0, j; i < keys.size(); i = j) {
        for (j = i + 1; j < keys.size() && keys[j].track == keys[i].track; j++) {}
        runs.emplace_back(i, j);
    }
    return sp;
}

// Per event: tracks, and most distinct charged tracks on one plane (1 um z steps)
static std::vector<recon::EventJob> GroupEvents(const recon::ShardPoints& sp){
    const auto& runs = sp.runs;
    const auto& keys = sp.keys;
    std::vector<std::pair<long, ULong64_t>> planeTracks;
    std::vector<recon::EventJob> jobs;
    for (std::size_t i = 0, j; i < runs.size(); i = j) {
        for (j = i + 1; j < runs.size() && (keys[runs[j].first].track >> 32) == (keys[runs[i].first].track >> 32); j++) {}
        planeTracks.clear();
        for (std::size_t k = i; k < j; k++) for (std::size_t p = runs[k].first; p < runs[k].second; p++) {
            if (sp.at(p).zD != 0.0) planeTracks.emplace_back(std::lround(sp.at(p).zD * 1000.0), keys[p].track);
        }
        std::sort(planeTracks.begin(), planeTracks.end());
        planeTracks.erase(std::unique(planeTracks.begin(), planeTracks.end()), planeTracks.end());
        int best = 0, nPlanes = 0;
        for (std::size_t a = 0, b; a < planeTracks.size(); a = b) {
            for (b = a + 1; b < planeTracks.size() && planeTracks[b].first == planeTracks[a].first; b++) {}
            best = std::max(best, int(b - a)); nPlanes++;
        }
        jobs.push_back({i, j, int(j - i), best, nPlanes});
    }
    return jobs;
}

// per-shard misalignment tree in misMerger, one row per track and seed
struct MisalignShard {
    decltype(std::declval<ROOT::TBufferMerger&>().GetFile()) file;
    TTree* tree = nullptr;
    int ev = 0, trackNo = 0, seed = 0, badFit = 0; // badFit: 1 = misaligned refit failed (else NaN dThetaNDeg means no est neutron)
    float th = 0, ph = 0, dTh = 0, dPh = 0, dThN = NAN, dPhN = NAN; // dThN, dPhN: shift in est neutron frame, NaN without est neutron
    Track tm;
    std::vector<int> plane;
    const misalign::Config& cfg;
    const std::vector<std::vector<double>>& off;
    misalign::Totals& tot;

    MisalignShard(ROOT::TBufferMerger& merger, const misalign::Config& cfg_, const std::vector<std::vector<double>>& off_, misalign::Totals& tot_)
        : file(merger.GetFile()), cfg(cfg_), off(off_), tot(tot_){
        tree = new TTree("Misalign", "tracker misalignment, dTheta and dPhi per track and seed, no cuts");
        tree->Branch("fEvent", &ev); tree->Branch("trackNo", &trackNo); tree->Branch("seed", &seed);
        tree->Branch("thetaDeg", &th); tree->Branch("phiDeg", &ph);
        tree->Branch("dThetaDeg", &dTh); tree->Branch("dPhiDeg", &dPh);
        tree->Branch("badFit", &badFit);
        tree->Branch("dThetaNDeg", &dThN); tree->Branch("dPhiNDeg", &dPhN); // shift in est neutron frame, NaN without est neutron
    }

    // refit with each seed's plane offsets added to the block positions
    void Refit(const recon::Setup& st, const Track& t, const FitResult& fit){
        double th0 = 0, ph0 = 0; SlopeAngles(fit.bxD, fit.byD, th0, ph0);
        const double thDeg = th0 * 180.0 / M_PI, phDeg = ph0 * 180.0 / M_PI;
        const std::size_t binTot = misalign::NBinsTot(), bin = misalign::BinOf(thDeg);
        tot.nTracks++;
        // est neutron of the nominal fit, as the tube code
        double nCen[3] = {NAN, NAN, NAN}, thN0 = NAN, phN0 = NAN;
        {
            double zFirst = INFINITY;
            for (std::size_t q = 0; q < t.size(); q++) if (t.zD[q] != 0.0) zFirst = std::min(zFirst, t.zD[q]);
            const int idxN = std::isfinite(zFirst) ? BlockUpstreamOf(st.blockZ, zFirst) : -1;
            if (idxN >= 0) {
                const double zMidN = st.blockZ[idxN], pN[3] = {fit.bxD, fit.byD, 1.0};
                nCen[0] = fit.BlockX(zMidN); nCen[1] = fit.BlockY(zMidN); nCen[2] = zMidN;
                RelToDir(pN, nCen, thN0, phN0);
            }
        }
        tm = t; plane.clear();
        for (std::size_t q = 0; q < t.size(); q++) plane.push_back(misalign::PlaneOf(st.planeZ, t.zD[q]));
        { // self check: offset scaled by 0 must reproduce the nominal fit
            double x0 = NAN, y0 = NAN, bx = NAN, by = NAN;
            LineFit(tm, true, x0, y0, bx, by);
            tot.maxZeroDiff = (std::isfinite(bx) && std::isfinite(by)) ? std::max(tot.maxZeroDiff, std::max(std::fabs(bx - fit.bxD), std::fabs(by - fit.byD))) : (double)INFINITY;
        }
        for (int sd = 1; sd <= cfg.nSeed; sd++) {
            const std::vector<double>& o = off[sd];
            for (std::size_t q = 0; q < t.size(); q++) {
                const int k = plane[q];
                tm.xD[q] = t.xD[q] + (k >= 0 ? o[3 * k] : 0.0);
                tm.yD[q] = t.yD[q] + (k >= 0 ? o[3 * k + 1] : 0.0);
                tm.zD[q] = t.zD[q] + (k >= 0 ? o[3 * k + 2] : 0.0);
            }
            double x0 = NAN, y0 = NAN, bx = NAN, by = NAN;
            LineFit(tm, true, x0, y0, bx, by);
            if (!std::isfinite(bx) || !std::isfinite(by)) { // failed refit still writes a NaN row so every (fEvent, trackNo, seed) exists
                seed = sd;
                th = (float)thDeg; ph = (float)phDeg; dTh = dPh = dThN = dPhN = NAN;
                badFit = 1; tree->Fill(); badFit = 0; tot.nRowsBadFit++;
                continue;
            }
            tot.nRowsFilled++;
            double th1 = 0, ph1 = 0; SlopeAngles(bx, by, th1, ph1);
            const double dT = (th1 - th0) * 180.0 / M_PI, dP = misalign::WrapDeg((ph1 - ph0) * 180.0 / M_PI);
            seed = sd;
            th = (float)thDeg; ph = (float)phDeg; dTh = (float)dT; dPh = (float)dP;
            dThN = dPhN = NAN;
            if (std::isfinite(nCen[2])) { // refit direction in the same est neutron frame vs nominal
                const double pM[3] = {bx, by, 1.0}; double thN1 = NAN, phN1 = NAN;
                RelToDir(pM, nCen, thN1, phN1);
                dThN = (float)((thN1 - thN0) * 180.0 / M_PI); dPhN = (float)misalign::WrapDeg(std::remainder(phN1 - phN0, 2.0 * M_PI) * 180.0 / M_PI);
            }
            tree->Fill();
            const std::size_t base = (std::size_t)(sd - 1) * binTot;
            tot.acc.add(base, dT, dP); tot.acc.add(base + bin, dT, dP);
            tot.hdT.Fill(dT); tot.hdP.Fill(dP);
            tot.maxAbsD = std::max(tot.maxAbsD, std::max(std::fabs(dT), std::fabs(dP)));
        }
    }
};

static recon::EvRow MakeEvRow(const recon::Setup& st, int ev, const recon::EventJob& job){
    // written for every event with a tracker point, also finder-skipped (tally stays 0)
    recon::EvRow er;
    er.eventID = ev; er.inCE = st.ceTracks.count(ev) ? 1 : 0;
    er.nChargedParticle = job.nCharged; er.nMaxChargedPerPlaneEv = job.maxPerPlane; er.nPlanesHitEv = job.nPlanes;
    if ((std::size_t)ev < st.evHitsOf.size()) for (std::size_t i = 0; i < st.evHitsOf[ev].perPlane.size(); i++) er.nChargedPlane[i] = st.evHitsOf[ev].perPlane[i];
    if ((std::size_t)ev < st.evCountsOf.size()) {const recon::EvCounts& ec = st.evCountsOf[ev]; er.nZdcCharged = ec.zdcCharged; er.nTrackerHitsEv = ec.trackerHits; er.nTrackerTracksEv = ec.trackerTracks; er.zdcKEAll = ec.zdcKEAll;}
    // smeared ZDC total, seeded by event; NAN without zdcKEAll; F9 KE cut uses it
    if (er.zdcKEAll >= 0.0) {
        TRandom3 rngZdc(2000003u + (unsigned)ev);
        const double keAll = er.zdcKEAll;
        er.zdcKEAllD = keAll > 0.0 ? std::max(0.0, rngZdc.Gaus(keAll, keAll * std::sqrt(st.zdcResA * st.zdcResA / (keAll / 1000.0) + st.zdcResB * st.zdcResB))) : 0.0;
    }
    return er;
}

namespace recon {

// The front face tracker hits of one event, the candidates of the finder
struct EventHits {
    std::vector<std::size_t> point; // the point (sorted order) of each hit
    std::vector<std::size_t> run;   // the run (track) of the event of each hit
    std::vector<double> x, y, z;
    std::vector<long> planes;       // the planes with a kept (front face) hit, back face hits do not make a plane
    std::vector<char> taken;        // the hits already in a track found
};

// Purity tally: per track ID front face hits and CE flag
struct Tally {
    std::map<int, std::pair<int, bool>> trueTrack;
    std::set<int> usedIDs, pureIDs, pureCEIDs, mixedCEIDs; // IDs in any track, in a pure track (all, CE), CE IDs in a mixed track
    int nPureTr = 0, nMixedNoCETr = 0;
};

} // namespace recon

static bool IsCEChild(const std::set<int>* ceIDs, int parentID){return ceIDs && ceIDs->count(parentID) > 0;}

static recon::EventHits FrontHits(const recon::ShardPoints& sp, const recon::EventJob& job){
    recon::EventHits h;
    for (std::size_t k = job.firstRun; k < job.endRun; k++) for (std::size_t p = sp.runs[k].first; p < sp.runs[k].second; p++) {
        const Point& pt = sp.at(p);
        if (pt.zD == 0.0 || pt.z > pt.zD) continue; // back face entry (z above plane centre) is not a hit
        h.point.push_back(p); h.run.push_back(k - job.firstRun); h.x.push_back(pt.xD); h.y.push_back(pt.yD); h.z.push_back(pt.zD);
    }
    for (double zz : h.z) h.planes.push_back(std::lround(zz * 1000.0));
    std::sort(h.planes.begin(), h.planes.end()); h.planes.erase(std::unique(h.planes.begin(), h.planes.end()), h.planes.end());
    h.taken.assign(h.x.size(), 0);
    return h;
}

// Seed and extend: find a track, remove its hits, repeat; empty = none left
static std::vector<std::size_t> NextTrack(const recon::Setup& st, recon::EventHits& h){
    std::vector<double> rx, ry, rz; std::vector<std::size_t> hitOf; // index in the hit vectors of each hit still free
    for (std::size_t k = 0; k < h.x.size(); k++) if (!h.taken[k]) {rx.push_back(h.x[k]); ry.push_back(h.y[k]); rz.push_back(h.z[k]); hitOf.push_back(k);}
    const std::vector<std::size_t> found = SeedExtend(rx, ry, rz, h.planes, st.hitSigmaMm, st.trackerSkip);
    std::vector<std::size_t> best;
    for (const std::size_t f : found) {h.taken[hitOf[f]] = 1; best.push_back(hitOf[f]);}
    return best;
}

// tally takes every found track, before the fit can drop it
static void TallyTrack(recon::Tally& tally, const recon::ShardPoints& sp, const recon::EventHits& h, const std::set<int>* ceIDs, const std::vector<std::size_t>& best){
    auto ceHit = [&](std::size_t c){return IsCEChild(ceIDs, sp.at(h.point[c]).parentID);};
    std::set<int> ids; bool anyCE = false;
    for (const std::size_t c : best) {ids.insert(sp.at(h.point[c]).trackID); anyCE = anyCE || ceHit(c);}
    tally.usedIDs.insert(ids.begin(), ids.end());
    if (ids.size() == 1) {tally.nPureTr++; tally.pureIDs.insert(*ids.begin()); if (anyCE) tally.pureCEIDs.insert(*ids.begin());}
    else if (anyCE) {for (const std::size_t c : best) if (ceHit(c)) tally.mixedCEIDs.insert(sp.at(h.point[c]).trackID);}
    else tally.nMixedNoCETr++;
}

// Tally: hit plane = nearest planeZ; unhit planes still count for chain and last tracker
static void FinishTally(recon::Tally& tally, const recon::Setup& st, const recon::ShardPoints& sp, const recon::EventHits& h, recon::EvRow& er){
    const std::vector<double>& planeZ = st.planeZ;
    const auto planeOf = [&](double z){
        const auto it = std::lower_bound(planeZ.begin(), planeZ.end(), z);
        std::size_t k = it - planeZ.begin();
        if (k > 0 && (k == planeZ.size() || z - planeZ[k - 1] < planeZ[k] - z)) k--;
        return (int)std::min(k, planeZ.size() - 1);
    };
    for (const int id : tally.mixedCEIDs) if (!tally.pureCEIDs.count(id) && tally.trueTrack[id].first >= 2) er.nMixedCEEv++; // only particles with 2+ hits
    er.nPureEv = tally.nPureTr; er.nMixedNoCEEv = tally.nMixedNoCETr; er.nPureCEEv = (int)tally.pureCEIDs.size(); er.nPureTrueEv = (int)tally.pureIDs.size();
    er.trkClassEv = er.nPureCEEv > 0 ? 1 : (er.nMixedCEEv > 0 ? 2 : 0);
    for (const auto& [id, tt] : tally.trueTrack) {
        er.maxHitEv = std::max(er.maxHitEv, tt.first);
        if (tt.first < 2) continue;
        er.nTrueEv++; if (tt.second) er.nTrueCEEv++;
        if (!tally.usedIDs.count(id)) {er.nMissingEv++; if (tt.second) er.nMissingCEEv++;}
    }
    std::map<int, int> lastOf; // track ID -> its highest tracker plane index
    std::vector<int> cntPlane(planeZ.size(), 0);
    for (std::size_t c = 0; c < h.point.size(); c++) {
        const int p = planeOf(h.z[c]);
        cntPlane[p]++;
        auto it = lastOf.find(sp.at(h.point[c]).trackID);
        if (it == lastOf.end()) lastOf[sp.at(h.point[c]).trackID] = p; else it->second = std::max(it->second, p);
    }
    int run1 = 0; // longest run of consecutive trackers with exactly 1 charged hit
    for (const int n : cntPlane) {run1 = n == 1 ? run1 + 1 : 0; er.chainLenEv = std::max(er.chainLenEv, run1);}
    for (std::size_t p = 0; p < cntPlane.size(); p++) er.nHitPlane[p] = cntPlane[p];
    for (const auto& [id, p] : lastOf) {
        const auto& tt = tally.trueTrack[id];
        if (tt.first < 2) continue;
        er.trueLastPlane.push_back(p + 1); er.trueKind.push_back(!tt.second ? 0 : (tally.pureCEIDs.count(id) ? 2 : 1));
        if (er.maxHitEv >= 2 && tt.first == er.maxHitEv) er.maxHitLastEv = std::max(er.maxHitLastEv, p + 1);
    }
}

// points of the found track and which particles they belong to
static void FillTrackHits(Track& t, recon::Row& r, const recon::ShardPoints& sp, const recon::EventHits& h, const std::set<int>* ceIDs, const std::vector<std::size_t>& best){
    t.clear();
    for (const std::size_t c : best) {
        const Point &p = sp.at(h.point[c]);
        t.push(p.x, p.y, p.z, p.xD, p.yD, p.zD);
        t.rank.push_back((int)(std::lower_bound(h.planes.begin(), h.planes.end(), std::lround(p.zD * 1000.0)) - h.planes.begin()));
        if (IsCEChild(ceIDs, p.parentID)) r.nCEUsed++;
        else {r.nOtherUsed++; if (p.pdg == 2212) r.nProtonUsed++; else if (p.pdg == 211 || p.pdg == -211) r.nPionUsed++; else if (p.pdg == 321 || p.pdg == -321) r.nKaonUsed++; else if (p.pdg >= 1000000000) r.nNucleusUsed++;}
    }
}

// The angles, vertex, shared planes and fit quality of the row
static void FillFitValues(recon::Row& r, const recon::Setup& st, const Track& t, const FitResult& fit, const recon::EventHits& h){
    const std::size_t startPoint = std::min_element(t.z.begin(), t.z.end()) - t.z.begin();

    SlopeAngles(fit.bx, fit.by, r.theta, r.phi);
    SlopeAngles(fit.bxD, fit.byD, r.dTheta, r.dPhi);

    r.xVertex = t.x[startPoint];
    r.yVertex = t.y[startPoint];
    r.zVertex = t.z[startPoint];

    r.x0D = fit.x0D; r.y0D = fit.y0D; r.bxD = fit.bxD; r.byD = fit.byD;

    r.zBxRecon = (fit.bxD != 0) ? -fit.x0D/fit.bxD : 0;

    r.nPlanesUsed = int(t.size());
    r.nSharedPlanes = 0; // planes of this fit with more than 1 front face hit in the event
    for (std::size_t i = 0; i < t.size(); i++) {
        const int pl = misalign::PlaneOf(st.planeZ, t.zD[i]);
        int nOnPlane = 0;
        for (std::size_t c = 0; c < h.z.size(); c++) if (misalign::PlaneOf(st.planeZ, h.z[c]) == pl) nOnPlane++;
        if (nOnPlane > 1) r.nSharedPlanes++;
    }
    r.evClass = r.nCEUsed == 0 ? 2 : (r.nOtherUsed == 0 ? 0 : 1);
    r.isFromCE = r.evClass <= 1 ? 1 : 0; // the fit used a CE child hit
    FitQuality(t, fit.x0, fit.y0, fit.bx, fit.by, false, r.resRms, r.r2);
    FitQuality(t, fit.x0D, fit.y0D, fit.bxD, fit.byD, true, r.resDRms, r.r2D);
    r.impact  = ImpactToAxis(fit.x0, fit.y0, fit.bx, fit.by);
    r.impactD = ImpactToAxis(fit.x0D, fit.y0D, fit.bxD, fit.byD);
}

// fills blockHits (by z) and first / last hit columns
static void FillHitPositions(recon::Row& r, const Track& t, const FitResult& fit, std::vector<std::size_t>& blockHits){
    blockHits.clear();
    for (std::size_t i = 0; i < t.size(); i++) {if (t.zD[i] != 0.0) {blockHits.push_back(i);}}
    std::sort(blockHits.begin(), blockHits.end(), [&](std::size_t a, std::size_t b){return t.zD[a] < t.zD[b];});
    r.nHits = (int)blockHits.size();
    r.firstXD = r.nHits ? t.xD[blockHits.front()] : NAN; r.firstYD = r.nHits ? t.yD[blockHits.front()] : NAN;
    r.lastXD = r.nHits ? t.xD[blockHits.back()] : NAN; r.lastYD = r.nHits ? t.yD[blockHits.back()] : NAN; // last tracker hit (highest z)
    r.lastX = r.nHits ? t.x[blockHits.back()] : NAN; r.lastY = r.nHits ? t.y[blockHits.back()] : NAN;
    r.resHalfRatioD = NAN;
    if (r.nHits > 2) {
        const double r1 = ResidualRmsHits(t, blockHits, 0, 2, fit.x0D, fit.y0D, fit.bxD, fit.byD), r2h = ResidualRmsHits(t, blockHits, 2, blockHits.size(), fit.x0D, fit.y0D, fit.bxD, fit.byD);
        if (r1 > 0) {r.resHalfRatioD = r2h / r1;}
    }
}

// randPos neutron start (5generator.cc sigma x 0.0055, y 0.003, z 15 mm) is not stored
// so kTubeSigmas of the beam spot widens Rn and moves the start by +-zBeam
static constexpr double kBeamSigmaX = 0.0055, kBeamSigmaY = 0.003, kBeamSigmaZ = 15.0;

// Neutron direction range: straight line from the origin to any point of the tube
// thetaNMin/Max rad; phiNMid in [0, 2 pi), phiNHalf half width (pi if tube covers axis)
static void FillNeutronRange(recon::Row& r, const FitResult& fit, double zMid, double Rn, double zBeam){
    const double phiRef = std::atan2(fit.BlockY(zMid), fit.BlockX(zMid));
    constexpr int kTubeSamples = 41;
    double thLo = INFINITY, thHi = 0.0, phLo = INFINITY, phHi = -INFINITY;
    for (int s = 0; s < kTubeSamples; s++) {
        const double zs = r.tubeZ0 + (r.tubeZ1 - r.tubeZ0) * s / (kTubeSamples - 1);
        const double xs = fit.BlockX(zs), ys = fit.BlockY(zs), rho = std::hypot(xs, ys);
        thLo = std::min(thLo, std::atan2(std::max(0.0, rho - Rn), zs + zBeam)); // the start behind the sample is the longest flight, the smallest angle
        thHi = std::max(thHi, std::atan2(rho + Rn, zs - zBeam));
        const double half = rho > Rn ? std::asin(Rn / rho) : M_PI;
        const double d = std::remainder(std::atan2(ys, xs) - phiRef, 2.0 * M_PI); // phi of the sample relative to the centre of the tube, in (-pi, pi]
        phLo = std::min(phLo, d - half); phHi = std::max(phHi, d + half);
    }
    r.thetaNMin = thLo; r.thetaNMax = thHi;
    r.phiNHalf = std::min(M_PI, (phHi - phLo) / 2.0);
    r.phiNMid = std::fmod(phiRef + (phLo + phHi) / 2.0 + 4.0 * M_PI, 2.0 * M_PI);
}

// Proton directions in the est neutron frame (origin to tube centre at block middle)
// Min/Max, Half: over start z 0, +-zBeam and 8 end points on radius Rn at block front, middle, back
static void FillProtonInNeutronFrame(recon::Row& r, const FitResult& fit, double zMid, double Rn, double zBeam, double slopeSig){
    const double pTrue[3] = {fit.bx, fit.by, 1.0}, pBlock[3] = {fit.bxD, fit.byD, 1.0};
    const double nCentre[3] = {fit.BlockX(zMid), fit.BlockY(zMid), zMid};
    double thC[2], phC[2], thMin[2], thMax[2], phHalf[2];
    const double vx[5] = {0.0, 1.0, 1.0, -1.0, -1.0}, vy[5] = {0.0, 1.0, -1.0, 1.0, -1.0};
    RelToDir(pTrue, nCentre, thC[0], phC[0]); RelToDir(pBlock, nCentre, thC[1], phC[1]);
    for (int f = 0; f < 2; f++) {thMin[f] = thC[f]; thMax[f] = thC[f]; phHalf[f] = 0.0;}
    for (const double zStart : {-zBeam, 0.0, zBeam}) for (const double zEnd : {r.tubeZ0, zMid, r.tubeZ1}) for (int k = 0; k < 9; k++) {
        const double a = (k - 1) * M_PI / 4.0, ex = fit.BlockX(zEnd) + (k ? Rn * std::cos(a) : 0.0), ey = fit.BlockY(zEnd) + (k ? Rn * std::sin(a) : 0.0);
        const double nS[3] = {ex, ey, zEnd - zStart};
        for (int f = 0; f < 2; f++) {
            double th, ph; RelToDir(f ? pBlock : pTrue, nS, th, ph);
            thMin[f] = std::min(thMin[f], th); thMax[f] = std::max(thMax[f], th);
            phHalf[f] = std::max(phHalf[f], std::fabs(std::remainder(ph - phC[f], 2.0 * M_PI)));
        }
    }
    r.thetaRelN = thC[0]; r.thetaRelNMin = thMin[0]; r.thetaRelNMax = thMax[0]; r.phiRelN = phC[0]; r.phiRelNHalf = phHalf[0];
    r.thetaRelND = thC[1]; r.thetaRelNDMin = thMin[1]; r.thetaRelNDMax = thMax[1]; r.phiRelND = phC[1]; r.phiRelNDHalf = phHalf[1];
    // block grid only: four slope corners, neutron at centre; also about the lab z axis
    r.thetaRelNDBMin = r.thetaRelNDBMax = thC[1]; r.phiRelNDBHalf = 0.0;
    r.thetaLabDBMin = r.thetaLabDBMax = r.dTheta; r.phiLabDBHalf = 0.0;
    for (int v = 1; v < 5; v++) {
        const double pV[3] = {pBlock[0] + vx[v] * slopeSig, pBlock[1] + vy[v] * slopeSig, 1.0};
        double th, ph; RelToDir(pV, nCentre, th, ph);
        r.thetaRelNDBMin = std::min(r.thetaRelNDBMin, th); r.thetaRelNDBMax = std::max(r.thetaRelNDBMax, th);
        r.phiRelNDBHalf = std::max(r.phiRelNDBHalf, std::fabs(std::remainder(ph - phC[1], 2.0 * M_PI)));
        const double thL = std::atan2(std::hypot(pV[0], pV[1]), 1.0), phL = std::atan2(pV[1], pV[0]);
        r.thetaLabDBMin = std::min(r.thetaLabDBMin, thL); r.thetaLabDBMax = std::max(r.thetaLabDBMax, thL);
        r.phiLabDBHalf = std::max(r.phiLabDBHalf, std::fabs(std::remainder(phL - r.dPhi, 2.0 * M_PI)));
    }
}

// Vertex tube: fit lines extended back across the block before the first hit
// tubeBlock -1 (tube values NAN) if there is none
static void FillTube(recon::Row& r, const recon::Setup& st, const Track& t, const FitResult& fit, const std::vector<std::size_t>& blockHits){
    r.tubeBlock = -1;
    r.tubeZ0 = r.tubeZ1 = r.tubeRadius = NAN;
    r.thetaNMin = r.thetaNMax = r.phiNMid = r.phiNHalf = r.tubeX0 = r.tubeY0 = r.tubeX1 = r.tubeY1 = NAN;
    r.thetaRelN = r.thetaRelNMin = r.thetaRelNMax = r.phiRelN = r.phiRelNHalf = NAN;
    r.thetaRelND = r.thetaRelNDMin = r.thetaRelNDMax = r.phiRelND = r.phiRelNDHalf = NAN;
    r.thetaRelNDBMin = r.thetaRelNDBMax = r.phiRelNDBHalf = r.thetaLabDBMin = r.thetaLabDBMax = r.phiLabDBHalf = NAN;
    if (r.nHits <= 0) return;
    const int idx = BlockUpstreamOf(st.blockZ, t.zD[blockHits.front()]);
    if (idx < 0) return;
    r.tubeBlock = idx;
    r.tubeZ0 = st.blockZ[idx] - st.halfBlockMm; r.tubeZ1 = st.blockZ[idx] + st.halfBlockMm;
    // Tube line = weighted block fit; hit error hitSigmaMm / sqrt(w)
    // sigma^2 = s^2 (1/W + (z - zMean)^2 / Sxx) at block centre; NAN under 2 hits or no zD spread
    double sw = 0.0, zMean = 0.0;
    for (std::size_t k = 0; k < blockHits.size(); k++) {
        const double w = PointWeight(t, blockHits[k], k);
        sw += w; zMean += w * t.zD[blockHits[k]];
    }
    zMean /= sw;
    double sxx = 0.0;
    for (std::size_t k = 0; k < blockHits.size(); k++) {
        const double w = PointWeight(t, blockHits[k], k), dzh = t.zD[blockHits[k]] - zMean;
        sxx += w * dzh * dzh;
    }
    if (blockHits.size() < 2 || !(sxx > 0.0)) return;
    const double zMid = st.blockZ[idx], dz = zMid - zMean;
    r.tubeRadius = recon::kTubeSigmas * st.hitSigmaMm * std::sqrt(1.0 / sw + dz * dz / sxx);
    r.tubeX0 = fit.BlockX(r.tubeZ0); r.tubeY0 = fit.BlockY(r.tubeZ0);
    r.tubeX1 = fit.BlockX(r.tubeZ1); r.tubeY1 = fit.BlockY(r.tubeZ1);
    const double rBeam = recon::kTubeSigmas * std::hypot(kBeamSigmaX, kBeamSigmaY), zBeam = recon::kTubeSigmas * kBeamSigmaZ, Rn = r.tubeRadius + rBeam;
    FillNeutronRange(r, fit, zMid, Rn, zBeam);
    // Slope error of the block fit: kTubeSigmas * hitSigmaMm / sqrt(Sxx) in x and y
    // Its range (four corners) is not included in the neutron range
    const double slopeSig = recon::kTubeSigmas * st.hitSigmaMm / std::sqrt(sxx);
    FillProtonInNeutronFrame(r, fit, zMid, Rn, zBeam, slopeSig);
}

// Fits every track of one event; t and blockHits are reused buffers
static void ReconstructEvent(const recon::Setup& st, const recon::ShardPoints& sp, const recon::EventJob& job, recon::EvRow& er,
                             std::vector<recon::Row>& rows, Track& t, std::vector<std::size_t>& blockHits, MisalignShard* mis){
    const int ev = er.eventID;
    const auto ce = st.ceTracks.find(ev);
    const std::set<int>* ceIDs = ce != st.ceTracks.end() ? &ce->second : nullptr;
    recon::EventHits h = FrontHits(sp, job);
    recon::Tally tally;
    for (std::size_t c = 0; c < h.point.size(); c++) {
        const Point& p = sp.at(h.point[c]);
        auto& tt = tally.trueTrack[p.trackID]; tt.first++; tt.second = tt.second || IsCEChild(ceIDs, p.parentID);
    }
    // run: has a hit with zD != 0; CE: parent is a CE child; usedRun: in a fitted row
    const std::size_t nRunsEv = job.endRun - job.firstRun;
    std::vector<char> enteredRun(nRunsEv, 0), usedRun(nRunsEv, 0), ceRun(nRunsEv, 0);
    for (std::size_t k = 0; k < nRunsEv; k++) {
        const auto &rn = sp.runs[job.firstRun + k];
        for (std::size_t p = rn.first; p < rn.second; p++) if (sp.at(p).zD != 0.0) {enteredRun[k] = 1; break;}
        ceRun[k] = IsCEChild(ceIDs, sp.at(rn.first).parentID) ? 1 : 0;
    }
    if (mis) mis->tot.nEvents++;
    const std::size_t rowStart = rows.size();
    for (int trackNo = 0; ; trackNo++) {
        const std::vector<std::size_t> best = NextTrack(st, h); // the hits of the track, as indices into h
        if (best.empty()) break;
        TallyTrack(tally, sp, h, ceIDs, best);
        if (best.size() < 2) continue;
        recon::Row r;
        r.eventID = ev;
        r.trackNo = trackNo;
        FillTrackHits(t, r, sp, h, ceIDs, best);

        const FitResult fit = fitTrack(t);
        if (!std::isfinite(fit.bx)  || !std::isfinite(fit.by))  {continue;}
        if (!std::isfinite(fit.bxD) || !std::isfinite(fit.byD)) {continue;}
        if (mis) {mis->ev = ev; mis->trackNo = trackNo; mis->Refit(st, t, fit);}

        FillFitValues(r, st, t, fit, h);
        FillHitPositions(r, t, fit, blockHits);
        FillTube(r, st, t, fit, blockHits);
        for (const std::size_t c : best) usedRun[h.run[c]] = 1;
        rows.push_back(r);
    }
    for (std::size_t k = 0; k < nRunsEv; k++) if (enteredRun[k]) {
        (ceRun[k] ? er.nCEPartEv : er.nOtherPartEv)++;
        if (usedRun[k]) (ceRun[k] ? er.nCERecoEv : er.nOtherRecoEv)++;
    }
    er.nRecoEv = int(rows.size() - rowStart);
    FinishTally(tally, st, sp, h, er);
}

// Fits run on all threads; only the TTree fills are serial
static void FitShard(const recon::Setup& st, Buckets& buckets, unsigned shard, std::vector<recon::Row>& rows, std::vector<recon::EvRow>& events, MisalignShard* mis){
    const recon::ShardPoints sp = SortShardPoints(buckets, shard);
    const std::vector<recon::EventJob> jobs = GroupEvents(sp);
    Track t; // points in z order, duplicate positions dropped; reused across the shard
    std::vector<std::size_t> blockHits; // reused the same way
    for (const recon::EventJob& job : jobs) {
        const int ev = sp.at(sp.runs[job.firstRun].first).eventID;
        if (ev < 0) continue;
        recon::EvRow er = MakeEvRow(st, ev, job);
        if ((std::size_t)ev >= st.evHitsOf.size() || st.evHitsOf[ev].planes.size() < 2) {events.push_back(er); continue;}
        ReconstructEvent(st, sp, job, er, rows, t, blockHits, mis);
        events.push_back(er);
    }
}

// one branch per Row field, one row per track; positions in mm
// resHalfRatioD: block residual after first 2 hits over first 2 (NAN with 2 or fewer)
static void BookTrackBranches(TTree* tree, recon::Row& cur){
    tree->Branch("fEvent", &cur.eventID);
    tree->Branch("trackNo", &cur.trackNo); // with fEvent the key of a row
    tree->Branch("outTheta", &cur.theta);
    tree->Branch("outPhi", &cur.phi);
    tree->Branch("outDTheta", &cur.dTheta);
    tree->Branch("outDPhi", &cur.dPhi);
    tree->Branch("x0DOut", &cur.x0D);
    tree->Branch("y0DOut", &cur.y0D);
    tree->Branch("bxDOut", &cur.bxD);
    tree->Branch("byDOut", &cur.byD);
    tree->Branch("xVertexOut", &cur.xVertex);
    tree->Branch("yVertexOut", &cur.yVertex);
    tree->Branch("zVertexOut", &cur.zVertex);
    tree->Branch("z_bx_reconVertexOut", &cur.zBxRecon);
    tree->Branch("isFromCE", &cur.isFromCE);
    tree->Branch("resRms", &cur.resRms);
    tree->Branch("resDRms", &cur.resDRms);
    tree->Branch("impact", &cur.impact);
    tree->Branch("impactD", &cur.impactD);
    tree->Branch("r2", &cur.r2);
    tree->Branch("r2D", &cur.r2D);
    tree->Branch("nHits", &cur.nHits);
    tree->Branch("firstXD", &cur.firstXD);
    tree->Branch("firstYD", &cur.firstYD);
    tree->Branch("lastX", &cur.lastX);
    tree->Branch("lastY", &cur.lastY);
    tree->Branch("lastXD", &cur.lastXD);
    tree->Branch("lastYD", &cur.lastYD);
    tree->Branch("resHalfRatioD", &cur.resHalfRatioD);
    // tubeBlock (-1 none); tubeZ0/Z1: block faces (mm); tubeRadius: 2 sigma fit error (mm)
    // x0DOut..: block fit weighted by z rank (1, 1, 0.5, 0.25, ...)
    tree->Branch("tubeBlock", &cur.tubeBlock);
    tree->Branch("tubeZ0", &cur.tubeZ0);
    tree->Branch("tubeZ1", &cur.tubeZ1);
    // neutron range from the origin (rad): theta min/max, phi centre and half width
    tree->Branch("thetaNMin", &cur.thetaNMin);
    tree->Branch("thetaNMax", &cur.thetaNMax);
    tree->Branch("phiNMid", &cur.phiNMid);
    tree->Branch("phiNHalf", &cur.phiNHalf);
    // tube centre at block front and back face (mm)
    tree->Branch("tubeX0", &cur.tubeX0);
    tree->Branch("tubeY0", &cur.tubeY0);
    tree->Branch("tubeX1", &cur.tubeX1);
    tree->Branch("tubeY1", &cur.tubeY1);
    // proton angles (rad) in est neutron frame: true fit, and D = block fit
    // Min/Max theta, Half phi: over the start spread and tube
    tree->Branch("thetaRelN", &cur.thetaRelN);
    tree->Branch("thetaRelNMin", &cur.thetaRelNMin);
    tree->Branch("thetaRelNMax", &cur.thetaRelNMax);
    tree->Branch("phiRelN", &cur.phiRelN);
    tree->Branch("phiRelNHalf", &cur.phiRelNHalf);
    tree->Branch("thetaRelND", &cur.thetaRelND);
    tree->Branch("thetaRelNDMin", &cur.thetaRelNDMin);
    tree->Branch("thetaRelNDMax", &cur.thetaRelNDMax);
    tree->Branch("phiRelND", &cur.phiRelND);
    tree->Branch("phiRelNDHalf", &cur.phiRelNDHalf);
    tree->Branch("thetaRelNDBMin", &cur.thetaRelNDBMin);
    tree->Branch("thetaRelNDBMax", &cur.thetaRelNDBMax);
    tree->Branch("phiRelNDBHalf", &cur.phiRelNDBHalf);
    tree->Branch("thetaLabDBMin", &cur.thetaLabDBMin);
    tree->Branch("thetaLabDBMax", &cur.thetaLabDBMax);
    tree->Branch("phiLabDBHalf", &cur.phiLabDBHalf);
    tree->Branch("tubeRadius", &cur.tubeRadius);
    tree->Branch("nPlanesUsed", &cur.nPlanesUsed);
    tree->Branch("nSharedPlanes", &cur.nSharedPlanes); // planes with more than 1 event hit (0 = clean, F9 7_megaCutClean)
    tree->Branch("nCEUsed", &cur.nCEUsed);
    tree->Branch("nOtherUsed", &cur.nOtherUsed);
    tree->Branch("evClass", &cur.evClass);
    tree->Branch("nProtonUsed", &cur.nProtonUsed);
    tree->Branch("nPionUsed", &cur.nPionUsed);
    tree->Branch("nKaonUsed", &cur.nKaonUsed);
    tree->Branch("nNucleusUsed", &cur.nNucleusUsed);
}

// columns shared by AnglesRaw and Events
static void BookEventBranches(TTree* tree, recon::EvCols& ec, std::size_t nPlanes, int* nHitPlane){
    tree->Branch("inCE", &ec.inCE); // the event has a carbon CE (truth)
    tree->Branch("nChargedParticle", &ec.nChargedParticle); // the tracks of the event that entered a tracker (any pdg)
    tree->Branch("nZdcCharged", &ec.nZdcCharged); // from EventSummary (all charged particles), -1 without the column
    tree->Branch("nTrackerHitsEv", &ec.nTrackerHitsEv);
    tree->Branch("nTrackerTracksEv", &ec.nTrackerTracksEv);
    tree->Branch("nMaxChargedPerPlaneEv", &ec.nMaxChargedPerPlaneEv); // most charged tracks on one tracker plane
    tree->Branch("nPlanesHitEv", &ec.nPlanesHitEv); // distinct planes hit by tracks (5_avgTrackerHitsPerPlane denominator)
    for (std::size_t i = 0; i < nPlanes; i++) tree->Branch(Form("nChargedPlane%d", (int)i), &ec.nChargedPlane[i]); // charged hits on plane i (z order, last is before the ZDC)
    if (nHitPlane) for (std::size_t i = 0; i < nPlanes; i++) tree->Branch(Form("nHitPlane%d", (int)i), &nHitPlane[i]); // front face hits (finder's) on plane i
    tree->Branch("zdcKEAll", &ec.zdcKEAll); // true KE sum of all particles at ZDC entry (MeV), -1 without the column
    tree->Branch("zdcKEAllD", &ec.zdcKEAllD); // smeared zdcKEAll (MeV), NAN without it
    tree->Branch("nCEPartEv", &ec.nCEPartEv); // particles that entered a tracker, CE children / every other one
    tree->Branch("nOtherPartEv", &ec.nOtherPartEv);
    tree->Branch("nCERecoEv", &ec.nCERecoEv); // those with a hit in a fit of the event
    tree->Branch("nOtherRecoEv", &ec.nOtherRecoEv);
    tree->Branch("nRecoEv", &ec.nRecoEv); // the fits (AnglesRaw rows) of the event
}

// Event values are repeated on each track row: an Events friend broke above 44.7M events
// (ROOT writes at most 1 GB per object). nHitPlane<i> and purity tally are in Events only
static void WriteTracks(ROOT::TBufferMerger& merger, std::size_t nPlanes, const std::vector<recon::Row>& rows, const std::vector<recon::EvRow>& events){
    auto outFile = merger.GetFile();
    TTree *tree = new TTree("AnglesRaw", "Reconstructed Angles, every recon track before any cut");
    recon::Row cur;
    recon::EvCols evc;
    BookTrackBranches(tree, cur);
    BookEventBranches(tree, evc, nPlanes, nullptr);
    std::unordered_map<int, std::size_t> evIndex; // event number -> EvRow of this shard
    evIndex.reserve(events.size() * 2);
    for (std::size_t i = 0; i < events.size(); i++) evIndex[events[i].eventID] = i;
    for (const recon::Row &r : rows) {
        cur = r;
        evc = events[evIndex.at(r.eventID)];
        tree->Fill();
    }
    outFile->Write();
}

// Events tree: one row per event
static void WriteEvents(ROOT::TBufferMerger& merger, std::size_t nPlanes, const std::vector<recon::EvRow>& events){
    auto evFile = merger.GetFile();
    TTree *evTree = new TTree("Events", "One row per event: event level values and the tracker purity tally");
    recon::EvRow ec;
    evTree->Branch("fEvent", &ec.eventID);
    BookEventBranches(evTree, ec, nPlanes, ec.nHitPlane);
    evTree->Branch("trkClassEv", &ec.trkClassEv);
    evTree->Branch("nPureEv", &ec.nPureEv);
    evTree->Branch("nPureCEEv", &ec.nPureCEEv);
    evTree->Branch("nMixedCEEv", &ec.nMixedCEEv);
    evTree->Branch("nMixedNoCEEv", &ec.nMixedNoCEEv);
    evTree->Branch("nMissingEv", &ec.nMissingEv);
    evTree->Branch("nMissingCEEv", &ec.nMissingCEEv);
    evTree->Branch("nTrueEv", &ec.nTrueEv);
    evTree->Branch("nTrueCEEv", &ec.nTrueCEEv);
    evTree->Branch("nPureTrueEv", &ec.nPureTrueEv);
    evTree->Branch("maxHitEv", &ec.maxHitEv);
    evTree->Branch("maxHitLastEv", &ec.maxHitLastEv);
    evTree->Branch("chainLenEv", &ec.chainLenEv);
    evTree->Branch("trueLastPlane", &ec.trueLastPlane);
    evTree->Branch("trueKind", &ec.trueKind);
    for (const recon::EvRow &e : events) {
        ec = e;
        evTree->Fill();
    }
    evFile->Write();
}

// One row per track found by seed and extend: tree AnglesRaw in cuts/cut_angles_all.root
// evClass: 0 CE only, 1 CE mix, 2 non-CE; isFromCE = evClass 0 or 1; inCE = truth CE
// zdcKEAll / D: true / smeared ZDC KE sum (-1 / NAN without column). No cuts
static void ReconAngleAllFit(){
    using Clock = std::chrono::steady_clock;
    const auto tStart = Clock::now();
    auto secs = [](Clock::time_point a, Clock::time_point b){return std::chrono::duration<double>(b - a).count();};
    ROOT::EnableImplicitMT(NThreads());
    ROOT::TTreeProcessorMT::SetTasksPerWorkerHint(4); // 4 tasks per thread so one file keeps all threads busy

    recon::Setup st;
    if (!ReadSetup(st)) return;

    // All recon tracks, uncut; Angles and AnglesCE are views of it (CutFiles.h)
    // ROOT rolls to _1.root at 100 GB and breaks TBufferMerger, so the limit is 4 TB
    TTree::SetMaxTreeSize(4000000000000LL);
    ROOT::TBufferMerger merger("cuts/cut_angles_all.root", "RECREATE", 106); // zlib level 6 like the sim output (7run.cc)
    // Events: one row per event plus purity tally; no index or friend
    ROOT::TBufferMerger evMerger("cuts/cut_events.root", "RECREATE", 106);
    // ANA_MISALIGN_NSEED=<n> (default 0 = off), ANA_MISALIGN_MM (default 1.0)
    // writes cuts/misalign_tracks.root for PErrorBudget.cpp
    const misalign::Config misCfg = misalign::ReadConfig();
    const bool misOn = misCfg.nSeed > 0;
    const std::vector<std::vector<double>> misOff = misOn ? misalign::MakeOffsets(misCfg.nSeed, misCfg.offsetMm, st.planeZ.size(), misCfg.zScale) : std::vector<std::vector<double>>();
    std::unique_ptr<ROOT::TBufferMerger> misMerger;
    if (misOn) misMerger.reset(new ROOT::TBufferMerger("cuts/misalign_tracks.root", "RECREATE", 106));
    misalign::Totals misTotal(std::max(1, misCfg.nSeed));

    // ANA_FILES_PER_PASS (default 8) files at a time: an event is in one file
    // and all files at once does not fit in memory at 100M events
    // reads TrackerHitsAll (7run.cc)
    const char* rawTree = "TrackerHitsAll";
    TChain rawFiles(rawTree);
    rawFiles.Add("output0_t*.root");
    const unsigned filesPerPass = std::getenv("ANA_FILES_PER_PASS") ? std::max(1, std::atoi(std::getenv("ANA_FILES_PER_PASS"))) : 8;
    std::vector<std::string> rawNames;
    for (const TObject* rawFile : *rawFiles.GetListOfFiles()) rawNames.push_back(rawFile->GetTitle());
    const unsigned nShards = NThreads();
    for (size_t first = 0; first < rawNames.size(); first += filesPerPass) {
        const std::size_t last = std::min(rawNames.size(), first + filesPerPass);
        std::thread prefetch; // prefetches the next group into the page cache
        const auto tRead0 = Clock::now();
        Buckets buckets = ReadBuckets(rawTree, rawNames, first, last, nShards);
        std::vector<std::vector<recon::EvRow>> shardEv(nShards);
        std::vector<std::vector<recon::Row>> shardRows(nShards);
        const auto tFit0 = Clock::now(); // the event loop above is the read
        if (first + filesPerPass < rawNames.size()) prefetch = std::thread(PrefetchFiles, std::cref(rawNames), first + filesPerPass, std::min(rawNames.size(), first + 2 * (size_t)filesPerPass));
        std::vector<misalign::Totals> shardMis(misOn ? nShards : 0, misalign::Totals(std::max(1, misCfg.nSeed)));
        ROOT::TThreadExecutor pool;
        pool.Foreach([&](unsigned shard){
            std::unique_ptr<MisalignShard> mis;
            if (misOn) mis.reset(new MisalignShard(*misMerger, misCfg, misOff, shardMis[shard]));
            FitShard(st, buckets, shard, shardRows[shard], shardEv[shard], mis.get());
            if (misOn) mis->file->Write();
        }, ROOT::TSeqU(nShards));
        if (misOn) for (const auto& m : shardMis) misTotal.merge(m);

        // TTree::Fill is not thread-safe: each shard fills its own tree, merged; row order arbitrary
        const auto tWrite0 = Clock::now();
        ROOT::TThreadExecutor writePool;
        writePool.Foreach([&](unsigned shard){
            WriteTracks(merger, st.planeZ.size(), shardRows[shard], shardEv[shard]);
            shardRows[shard].clear(); shardRows[shard].shrink_to_fit();
            WriteEvents(evMerger, st.planeZ.size(), shardEv[shard]);
            shardEv[shard].clear(); shardEv[shard].shrink_to_fit();
        }, ROOT::TSeqU(nShards));
        printf(">>> ReconAngleAll group %zu: read %.1f s, sort and fit %.1f s, write %.1f s\n", first, secs(tRead0, tFit0), secs(tFit0, tWrite0), secs(tWrite0, Clock::now())); fflush(stdout);
        if (prefetch.joinable()) prefetch.join();
    }
    printf(">>> ReconAngleAll loop total %.1f s (the merger closes after this)\n", secs(tStart, Clock::now())); fflush(stdout);
    if (misOn) misalign::WriteSummary(misTotal, misCfg.nSeed, misCfg.offsetMm);
}

void ReconAngleAll(){
    ReconAngleAllFit(); // the mergers are closed when it returns
    // Events has no index: AnglesRaw carries the event columns itself
    TFile f("cuts/cut_events.root", "READ");
    TTree* ev = f.IsZombie() ? nullptr : (TTree*)f.Get("Events");
    if (!ev){Error("ReconAngleAll", "no Events tree in cuts/cut_events.root"); return;}
    printf(">>> ReconAngleAll Events: %lld events\n", (long long)ev->GetEntries());
}
