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

// One tracker point as the read pass sees it. The read keeps these flat per slot; the tracks are built from them later, in parallel.
struct Point {int eventID, trackID, pdg, parentID; double x, y, z, xD, yD, zD; ULong64_t entry;};

struct FitResult {double x0, y0, bx, by;
    double x0D, y0D, bxD, byD;};
// The points of one track as a struct of arrays: point i is (x[i], y[i], z[i], ...), one array per quantity.
struct Track {
    std::vector<double> x, y, z, xD, yD, zD;
    std::vector<int> rank; // the weight rank of each point = the position of its plane among the tracker planes hit in the event, so a plane dropped for several hits keeps its place (its weight is skipped); empty = rank in z
    std::size_t size() const {return z.size();}
    void clear(){ // empties the track and keeps the capacity, so one Track serves every track of a shard without new allocations
        x.clear(); y.clear(); z.clear(); xD.clear(); yD.clear(); zD.clear();
        rank.clear();
    }
    void push(double x_, double y_, double z_, double xD_, double yD_, double zD_){
        x.push_back(x_); y.push_back(y_); z.push_back(z_); xD.push_back(xD_); yD.push_back(yD_); zD.push_back(zD_);
    }
};

// Reads the raw files names[lo] to names[hi - 1] once through and throws the bytes away: the next group of the loop below then finds them in the page cache. On LCRC the
// first read of a group of 8 files took 11.6 s against 3.3 s when they were cached; this runs beside the fit and the write of the group before.
static void PrefetchFiles(const std::vector<std::string>& names, std::size_t lo, std::size_t hi){
    std::vector<char> buf(8u << 20);
    for (std::size_t i = lo; i < hi; i++){
        std::ifstream f(names[i], std::ios::binary);
        while (f) f.read(buf.data(), (std::streamsize)buf.size());
    }
}
// Weight of the point with the given rank in z (0 = the lowest z) in every line fit, relative to the 2 points with the lowest z (weight 1): the points near the vertex have scattered the least, the later ones more.
// Graded, the later a hit the less it counts: ranks 0 and 1 weight 1, rank 2 weight 0.5, every later one 0.25.
static double WeightOfRank(std::size_t rank){return rank < 2 ? 1.0 : (rank == 2 ? 0.5 : 0.25);}
// Weight of point i of t, k the position of the point in the sorted list of the fit: an event track (rank filled) takes the rank of its plane, so the weights of dropped planes are skipped, not passed on to the next plane.
static double PointWeight(const Track& t, std::size_t i, std::size_t k){return WeightOfRank(t.rank.empty() ? k : (std::size_t)t.rank[i]);}

// Weighted least-squares line x = x0 + bx z, y = y0 + by z through the points of t: all of them, or with block the detector block points (zD != 0) at their block positions.
// Each point is weighted by its rank in z (WeightOfRank): 1, 1, 0.5, 0.25, 0.25, ...
// Leaves the four outputs alone (NAN from the caller) with fewer than 2 points or no spread in z.
static void LineFit(const Track& t, bool block, double& x0, double& y0, double& bx, double& by){
    const std::vector<double>& X = block ? t.xD : t.x; const std::vector<double>& Y = block ? t.yD : t.y; const std::vector<double>& Z = block ? t.zD : t.z;
    // the points of the set sorted by z once (ties by index, a stable sort of the ascending indices): the position in this list is the rank of the point. A list per thread, so no allocation per fit.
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

// RMS transverse distance (mm) of the points to the fitted line x = x0 + bx z, y = y0 + by z, and the R^2 of the same line fit, x and y together:
// 1 - sum of squared residuals / sum of squared deviations from the mean hit position. block: only the detector block points (zD != 0), at their block positions.
// rms is NAN with no points; r2 is NAN with fewer than 3 points or no spread. One function for both: the mean position and the residuals are one pass each.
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

// RMS transverse distance (mm) of the block hits hits[lo] to hits[hi - 1] (indices into t, all with zD != 0) to the line x = x0 + bx z, y = y0 + by z, at their block positions. NAN with no hits.
static double ResidualRmsHits(const Track& t, const std::vector<std::size_t>& hits, std::size_t lo, std::size_t hi, double x0, double y0, double bx, double by){
    double sum = 0.0;
    for (std::size_t k = lo; k < hi; k++) {
        const std::size_t i = hits[k];
        const double rx = t.xD[i] - (x0 + bx * t.zD[i]), ry = t.yD[i] - (y0 + by * t.zD[i]);
        sum += rx * rx + ry * ry;
    }
    return hi > lo ? std::sqrt(sum / (hi - lo)) : NAN;
}

// Closest approach (mm) of the line x = x0 + bx z, y = y0 + by z to the beam axis (x = y = 0).
static double ImpactToAxis(double x0, double y0, double bx, double by){
    const double slope = std::hypot(bx, by);
    return slope > 0 ? std::fabs(x0 * by - y0 * bx) / slope : std::hypot(x0, y0);
}

// One pass fits one line per track the seed and extend finder finds in an event and writes the tree AnglesRaw to cuts/cut_angles_all.root: a row is a track, keyed by fEvent and trackNo.
// The fit uses the hits of one track found by seed and extend: seeds are pairs of hits in the 2 lowest tracker planes hit, each extended through the other planes with the nearest hit in a 3 sigma road, at least 2 planes, any particle
// (positions come from TrackerHitsAll, every charged track that entered a tracker, so every hit has its position). evClass: 0 every used hit is a CE child proton (CE only), 1 CE child and other particles (CE mix), 2 no CE child (non-CE).
// isFromCE = 1 when the fit used a CE child hit (evClass 0 or 1), inCE = 1 when the event had a carbon CE at all (truth).
// zdcKEAll / zdcKEAllD are the true and smeared KE summed over all particles (charged and neutral) that reached the ZDC in the event, -1 / NAN without the sim column.
// No cut is applied here.
static void ReconAngleAllFit(){
    using Clock = std::chrono::steady_clock;
    const auto tStart = Clock::now();
    auto secs = [](Clock::time_point a, Clock::time_point b){return std::chrono::duration<double>(b - a).count();};
    ROOT::EnableImplicitMT(NThreads());
    ROOT::TTreeProcessorMT::SetTasksPerWorkerHint(4); // a raw file is split into 4 tasks per thread, so one file keeps all the threads busy

    // Carbon block centres (z, mm, ascending) and half thickness: the vertex tube of a track is its fitted line across the block just upstream of its first tracker hit.
    const auto settings = ReadSettings();
    const StackLayout stackLay = StackZ(settings);
    const std::vector<double> blockZ = stackLay.blockZ;
    const double halfBlockMm = settings.at("CarbonThickness") * 1000.0 / 2.0;
    // Position error of one tracker hit (mm): the tracker is 400 mm over nCols_blocks cells (2construction.cc), a hit sits at a cell centre, so the error is pitch / sqrt(12).
    const double hitSigmaMm = 400.0 / settings.at("nCols_blocks") / std::sqrt(12.0);
    const int trackerSkip = (settings.count("trackerEfficiency") && settings.at("trackerEfficiency") < 1.0) ? 1 : 0; // trackers that miss hits (sim /detector/trackerEfficiency below 1): a track may pass one plane with no hit

    // CE neutrons (the selection of CutPlots.cpp (events)): event -> CE track IDs (CeTracks.h)
    std::map<int, std::set<int>> ceTracks;
    if (!CarbonCeTracks(blockZ, halfBlockMm, stackLay.zdcFront, ceTracks, "ReconAngleAll")) return;

    // Per-event counts of the sim (EventSummary: every event, no reconstruction needed): event -> charged particles at the ZDC, tracker entries of all charged particles, charged tracks that hit 2+ tracker planes.
    // -1 for an event without a row, a sim without the tree or without that column.
    // zdcKEAll: the true KE summed over every particle (charged and neutral) at the ZDC entry, MeV
    struct EvCounts {int zdcCharged = -1, trackerHits = -1, trackerTracks = -1; double zdcKEAll = -1;};
    std::vector<EvCounts> evCountsOf; // filled with evHitsOf below, in one pass over EventSummary

    // Per event the tracker planes (z in um) that were hit, sorted, and perPlane the number of charged hits on each tracker plane of the run (z mm of planeZ, ascending, the plane in front of the ZDC last).
    const std::vector<double> planeZ = StackZ(settings).planeZ;
    constexpr int kMaxPlanes = 32; // Row::nChargedPlane, nBlocks * (2 + nAdditionalTrackers) planes (6 blocks with 3 extra: 30)
    if ((int)planeZ.size() > kMaxPlanes){Error("ReconAngleAll", "%d tracker planes, at most %d have a nChargedPlane column", (int)planeZ.size(), kMaxPlanes); return;}
    struct EvHits {std::vector<long> planes; std::vector<int> perPlane;};
    // ZDC energy smearing of the sim (9stepping.cc), applied to the all-particle ZDC total zdcKEAll (zdcKEAllD): Gaussian of sigma KE * sqrt(a^2 / KE[GeV] + b^2), floored at 0, a = resStochastic, b = resConstant
    const double zdcResA = settings.count("resStochastic") ? settings.at("resStochastic") : 0.0, zdcResB = settings.count("resConstant") ? settings.at("resConstant") : 0.0;
    std::vector<EvHits> evHitsOf;
    { // the one pass over EventSummary: the event counts (evCountsOf) and the planes hit (evHitsOf) of every event
        TChain es("EventSummary");
        es.Add("output0_t*.root");
        if (es.LoadTree(0) < 0 || !es.GetBranch("hitTrackerZ")){Error("ReconAngleAll", "no EventSummary hitTrackerZ (run a sim built after the per-tracker hit columns)"); return;}
        ROOT::RDataFrame dfEsAll(es);
        ROOT::RDF::RNode dfEs = dfEsAll;
        for (const char* col : {"nZdcCharged", "nTrackerHitsEv", "nTrackerTracksEv"}){
            if (!es.GetBranch(col)) dfEs = dfEs.Define(col, []{return (int)-1;}); // a sim run before that column
        }
        if (!es.GetBranch("zdcKEAll")) dfEs = dfEs.Define("zdcKEAll", []{return -1.0;}); // a sim run before that column
        struct EvRow {int eventID; EvCounts counts; EvHits hits;};
        std::vector<std::vector<EvRow>> slotRows(dfEsAll.GetNSlots());
        dfEs.ForeachSlot([&](unsigned slot, int eventID, int nZ, int nH, int nT, double keAll, const ROOT::RVec<double>& hz){
            EvHits h;
            std::vector<long> zl(hz.size());
            for (std::size_t i = 0; i < hz.size(); i++) zl[i] = std::lround(hz[i] * 1000.0);
            std::vector<long> sorted = zl;
            std::sort(sorted.begin(), sorted.end());
            for (std::size_t a = 0, b; a < sorted.size(); a = b) {
                for (b = a + 1; b < sorted.size() && sorted[b] == sorted[a]; b++) {}
                h.planes.push_back(sorted[a]); // every plane hit, whatever its hit count: the weight rank counts them all
            }
            // the charged hits on each tracker plane of the run: a hit counts for the plane of planeZ nearest to its z when that is within 1 mm, else it is left out
            h.perPlane.assign(planeZ.size(), 0);
            for (std::size_t i = 0; i < hz.size(); i++) {
                const auto it = std::lower_bound(planeZ.begin(), planeZ.end(), hz[i]);
                std::size_t k = it - planeZ.begin();
                if (k > 0 && (k == planeZ.size() || hz[i] - planeZ[k - 1] < planeZ[k] - hz[i])) k--;
                if (k < planeZ.size() && std::fabs(planeZ[k] - hz[i]) < 1.0) h.perPlane[k]++;
            }
            slotRows[slot].push_back(EvRow{eventID, EvCounts{nZ, nH, nT, keAll}, std::move(h)});
        }, {"fEvent", "nZdcCharged", "nTrackerHitsEv", "nTrackerTracksEv", "zdcKEAll", "hitTrackerZ"});
        int maxEvent = -1;
        for (const auto& rows : slotRows) for (const auto& r : rows) maxEvent = std::max(maxEvent, r.eventID);
        evCountsOf.assign(maxEvent + 1, EvCounts());
        evHitsOf.assign(maxEvent + 1, EvHits());
        for (auto& rows : slotRows) for (auto& r : rows){evCountsOf[r.eventID] = r.counts; evHitsOf[r.eventID] = std::move(r.hits);}
    }

    // One tree of every recon track, before any cut. The views Angles and AnglesCE (and their _DE copies) are views of it
    // (AngleSelection, CutFiles.h): inCE picks the rows, zdcKEAll / zdcKEAllD the true / smeared ZDC KE.
    // The file is written through a TBufferMerger: the shards fill their own trees on all the threads (see the write below).
    // ROOT starts a new file (cut_angles_all_1.root) once a tree passes 100 GB, and the merger then deletes its output file ("Fatal in <TFileMerger::RecursiveRemove>"). The 0.7 m 25 GeV grids pass it, so the limit is raised to 4 TB.
    TTree::SetMaxTreeSize(4000000000000LL);
    ROOT::TBufferMerger merger("cuts/cut_angles_all.root", "RECREATE", 106); // zlib level 6 like the sim output (7run.cc), ROOT default is level 1
    // Events: one row per event (fEvent), every event level value and the tracker purity tally (the F8_TrackerFits.cpp logic, run here on the same hits and finder). A file of its own, cut_angles_all.root is dropped after the chain (Full.pbs).
    // It has no index and no friend: AnglesRaw repeats the event columns the macros cut on (see the write below), the macros that need the rest read Events directly (EventsTree(), CutFiles.h).
    ROOT::TBufferMerger evMerger("cuts/cut_events.root", "RECREATE", 106);
    // Tracker misalignment (Misalign.h), in the same pass as the fit: on with ANA_MISALIGN_NSEED=<n seeds> (default 0 = off), offset ANA_MISALIGN_MM (default 1.0).
    // It refits every track the finder makes with the plane offsets added to the block positions and writes cuts/misalign_tracks.root (tree Misalign, key fEvent, trackNo, seed) for PErrorBudget.cpp.
    const misalign::Config misCfg = misalign::ReadConfig();
    const bool misOn = misCfg.nSeed > 0;
    const std::vector<std::vector<double>> misOff = misOn ? misalign::MakeOffsets(misCfg.nSeed, misCfg.offsetMm, planeZ.size(), misCfg.zScale) : std::vector<std::vector<double>>();
    std::unique_ptr<ROOT::TBufferMerger> misMerger;
    if (misOn) misMerger.reset(new ROOT::TBufferMerger("cuts/misalign_tracks.root", "RECREATE", 106));
    misalign::Totals misTotal(std::max(1, misCfg.nSeed));

    // Round 4 D1: the default stays 8. 16 would save about 12 s per group removed (about 96 s on 38M events) and rows are complete per group (an event is in one file), but the buckets, shardEv and shardRows of a group scale with files per pass and the RSS at 16 is not measured here; the row order across groups would also change. Test with ANA_FILES_PER_PASS=16 and watch RSS before changing the default.
    // A group of raw files at a time (ANA_FILES_PER_PASS, default 8): an event, and so every track, lives in a single output0_t<thread>.root, so the tracks of a group are complete
    // and only that group's tracker points are held in memory (all files at once does not fit at 100M events). One file alone cannot keep all the threads busy.
    // Reads TrackerHitsAll (the tracker entries of every charged track that hit a tracker, 7run.cc).
    const char* rawTree = "TrackerHitsAll";
    TChain rawFiles(rawTree);
    rawFiles.Add("output0_t*.root");
    const unsigned filesPerPass = std::getenv("ANA_FILES_PER_PASS") ? std::max(1, std::atoi(std::getenv("ANA_FILES_PER_PASS"))) : 8;
    std::vector<std::string> rawNames;
    for (const TObject* rawFile : *rawFiles.GetListOfFiles()) rawNames.push_back(rawFile->GetTitle());
    const unsigned nShards = NThreads();
    for (size_t first = 0; first < rawNames.size(); first += filesPerPass) {
        std::thread prefetch; // the files of the next group, read into the page cache while this group is processed
        // Round 4 D3: the prefetch now starts after the read of this group (below, after tFit0), so it no longer competes with the read for the disk. Results unchanged. Untested at runtime, measure the read and fit times.
        TChain group(rawTree);
        for (size_t i = first; i < std::min(rawNames.size(), first + filesPerPass); i++) group.Add(rawNames[i].c_str());
        ROOT::RDataFrame df0(group);
        auto df = WithEntryNumber(df0, df0.GetNSlots()); // entryNo: the row of TrackerHitsAll in its file (rdfentry_ is wrong under MT on a tree with several clusters); orders the points of a track

        const auto tRead0 = Clock::now();
        // The read puts every point straight into the bucket of its shard (event % nShards) of its slot: all the tracks of an event land in one shard, so the per-event
        // track count is complete per shard, and a shard reads only its own buckets (a shard that looked through every point of every slot would scan all of them, nShards times over).
        std::vector<std::vector<std::vector<Point>>> buckets(df.GetNSlots(), std::vector<std::vector<Point>>(nShards));
        // A tracker hit is its entry row (boundaryType 0) only; the KE comes from the ZDC sums above (the trackers give none).
        // The sim writes only charged particles (FillParticleInfo in 6detector.hh); the pdg test below is a guard so a neutral row never becomes a recon particle.
        // A nucleus (pdg >= 1000000000) is charged when its Z is above 0, an unknown pdg is kept. The PDG table is loaded once here so the threads only read it.
        TDatabasePDG::Instance()->GetParticle(2212);
        const auto isCharged = [](int pdg){
            const int a = pdg < 0 ? -pdg : pdg;
            if (a >= 1000000000) return (a / 10000) % 1000 > 0;
            const TParticlePDG* p = TDatabasePDG::Instance()->GetParticle(pdg);
            return p == nullptr || p->Charge() != 0.;
        };
        // The selection is a typed Filter lambda, not a Filter string: a string Filter is JIT-compiled, which fails on a ROOT whose cling cannot materialize libc++ symbols (the Mac).
        // A Filter node, unlike a test inside the ForeachSlot lambda, reads the other branches only for rows that pass, not for every particle row.
        df.Filter([isCharged](int boundaryType, int pdg){return boundaryType == 0 && isCharged(pdg);}, {"boundaryType", "pdg"})
          .ForeachSlot([&](unsigned slot,
            int eventID, int trackID, int pdg,
            double x, double y, double z, double xD, double yD, double zD, int ParentID, ULong64_t entry){
            const unsigned shard = (unsigned)eventID % nShards;
            buckets[slot][shard].push_back({eventID, trackID, pdg, ParentID, x, y, z, xD, yD, zD, entry});
        }, {"fEvent", "TrackID", "pdg", "fX", "fY", "fZ", "fDx", "fDy", "fDz", "ParentID", "entryNo"});
        // The fits run on every thread: each shard builds its events, fits them and keeps the results as rows. Only the TTree fills below are serial.
        struct Row {
            int eventID, isFromCE, nHits; // the event level values (inCE, zdcKEAll, nChargedPlane<i>, ...) are not stored on the rows: the write below takes them from the EvRow of the event
            double theta, phi, dTheta, dPhi, x0D, y0D, bxD, byD;
            double xVertex, yVertex, zVertex, zBxRecon;
            double resRms, resDRms, impact, impactD, r2, r2D, firstXD, firstYD, lastX, lastY, lastXD, lastYD, resHalfRatioD;
            int tubeBlock;
            int nSharedPlanes = 0; // the planes of this track's fit on which the event has more than 1 front face tracker hit (the hits of the finder, as nHitPlane<i>): 0 = the track's own planes are clean, whatever the rest of the event holds
            int trackNo = 0, nPlanesUsed = 0, nCEUsed = 0, nOtherUsed = 0, evClass = -1; // trackNo: the order the finder found the track in its event (0 first), planes in the fit, CE child hits and other hits among them, 0 CE only / 1 CE mix / 2 non-CE
            int nProtonUsed = 0, nPionUsed = 0, nKaonUsed = 0, nNucleusUsed = 0; // of the other (non-CE child) hits, those of a proton (pdg 2212), a pi+ or pi-, a K+ or K-, and a nucleus (pdg above 1000000000: d, t, He, ...); the rest of nOtherUsed is any other charged particle
            double tubeZ0, tubeZ1, tubeRadius, tubeX0, tubeY0, tubeX1, tubeY1, thetaNMin, thetaNMax, phiNMid, phiNHalf;
            double thetaRelN, thetaRelNMin, thetaRelNMax, phiRelN, phiRelNHalf, thetaRelND, thetaRelNDMin, thetaRelNDMax, phiRelND, phiRelNDHalf; // proton angles in the frame of the estimated neutron
            double thetaRelNDBMin, thetaRelNDBMax, phiRelNDBHalf, thetaLabDBMin, thetaLabDBMax, phiLabDBHalf; // the range of the block direction from the hit grid alone (the slope error of the block fit): in the est neutron frame, and about the lab z axis (outDTheta, outDPhi)
        };
        // One row of the Events tree: an event, whatever its number of tracks. The tally columns are the per event values F8_TrackerFits.cpp used to make from the raw hits (front face tracker hits, the finder of the fits, any particle).
        struct EvRow {
            int eventID = 0, inCE = 0, nChargedParticle = 0, nZdcCharged = -1, nTrackerHitsEv = -1, nTrackerTracksEv = -1, nMaxChargedPerPlaneEv = 0, nPlanesHitEv = 0;
            int nChargedPlane[kMaxPlanes] = {}; // charged hits of the event on tracker plane i (EvHits::perPlane)
            int nHitPlane[kMaxPlanes] = {}; // the front face tracker hits of the event on plane i (the hits of the finder, F8_TrackerFits.cpp)
            double zdcKEAll = -1.0, zdcKEAllD = NAN; // true / smeared KE sum of every particle at the ZDC
            int nCEPartEv = 0, nOtherPartEv = 0, nCERecoEv = 0, nOtherRecoEv = 0; // particles (distinct trackIDs) that entered a tracker, CE children and every other one, and those with a hit in a fit of the event
            int nRecoEv = 0; // the fits (AnglesRaw rows) of the event
            int trkClassEv = 0, nPureEv = 0, nPureCEEv = 0, nMixedCEEv = 0, nMixedNoCEEv = 0, nMissingEv = 0, nMissingCEEv = 0, nTrueEv = 0, nTrueCEEv = 0, nPureTrueEv = 0, maxHitEv = 0, maxHitLastEv = 0, chainLenEv = 0;
            // trkClassEv 0 no CE particle with 2+ hits, 1 CE (a CE particle has a pure track), 2 CE mix (its hits sit only in mixed tracks); nPureEv pure tracks, nPureCEEv CE particles with a pure track (the Dtrack numerator), nPureTrueEv true tracks in a pure track,
            // nTrueEv / nTrueCEEv true tracks with 2+ hits (all, CE: the Dtrack denominator), maxHitEv most hits of one track ID, maxHitLastEv last tracker (1 = first) of that track, chainLenEv longest run of trackers in a row with exactly 1 charged hit
            std::vector<int> trueLastPlane, trueKind; // per true track with 2+ hits: its last tracker (1 = first), 0 non-CE / 1 CE in a mixed track only / 2 CE with a pure track
        };
        std::vector<std::vector<EvRow>> shardEv(nShards);
        std::vector<std::vector<Row>> shardRows(nShards);
        const auto tFit0 = Clock::now(); // the event loop above is the read
        if (first + filesPerPass < rawNames.size()) prefetch = std::thread(PrefetchFiles, std::cref(rawNames), first + filesPerPass, std::min(rawNames.size(), first + 2 * (size_t)filesPerPass));
        std::vector<misalign::Totals> shardMis(misOn ? nShards : 0, misalign::Totals(std::max(1, misCfg.nSeed)));
        ROOT::TThreadExecutor pool;
        pool.Foreach([&](unsigned shard){
            // Points are sorted and de-duplicated per track below, so the merge order does not matter.
            // Every point of an event is in the buckets of one shard, so the shard builds its tracks alone: its points go in one flat vector, sorted by track
            // and then by z (then x, y, ...), so a track is a run of rows with its points already in order. That is cheaper than a std::map of growing vectors.
            // pdg is not part of the sort or of the track key: a trackID is unique within an event, so it fixes the particle.
            std::vector<Point> pts;
            std::size_t nPts = 0;
            for (const auto &slotBuckets : buckets) nPts += slotBuckets[shard].size();
            pts.reserve(nPts);
            for (auto &slotBuckets : buckets) {
                pts.insert(pts.end(), slotBuckets[shard].begin(), slotBuckets[shard].end());
                slotBuckets[shard].clear(); slotBuckets[shard].shrink_to_fit();
            }
            // The sort moves 24-byte keys (event and track packed in one word, then z), not the Points. The other position fields only break ties,
            // so points of equal z keep the order of the full comparison.
            struct Key {ULong64_t track; double z; std::uint32_t idx;};
            std::vector<Key> keys(pts.size());
            for (std::size_t i = 0; i < pts.size(); i++) {
                keys[i] = {(ULong64_t(std::uint32_t(pts[i].eventID)) << 32) | std::uint32_t(pts[i].trackID), pts[i].z, std::uint32_t(i)};
            }
            std::sort(keys.begin(), keys.end(), [&](const Key &a, const Key &b){
                if (a.track != b.track) return a.track < b.track;
                if (a.z != b.z) return a.z < b.z;
                const Point &p = pts[a.idx], &q = pts[b.idx];
                return std::tie(p.x, p.y, p.zD, p.xD, p.yD, p.entry) < std::tie(q.x, q.y, q.zD, q.xD, q.yD, q.entry);
            });
            auto at = [&](std::size_t i) -> const Point& {return pts[keys[i].idx];}; // the i-th point in sorted order
            // the runs of one track (begin, end), and the number of tracks of the event of each: every run counts, also one that is dropped below
            std::vector<std::pair<std::size_t, std::size_t>> runs;
            for (std::size_t i = 0, j; i < keys.size(); i = j) {
                for (j = i + 1; j < keys.size() && keys[j].track == keys[i].track; j++) {}
                runs.emplace_back(i, j);
            }
            // per event (a group of runs): the tracks of any pdg, and the most distinct charged tracks that entered one tracker plane (a plane is its centre z, 1 um steps;
            // the tracks TrackerHitsAll holds, every charged track that entered a tracker)
            std::vector<int> nChargedInEvent(runs.size()), nMaxPerPlaneInEvent(runs.size()), nPlanesHitInEvent(runs.size()); // nPlanesHitInEvent: the distinct tracker planes those tracks entered
            std::vector<std::pair<long, ULong64_t>> planeTracks;
            std::vector<std::pair<std::size_t, std::size_t>> evGroups; // the runs (i, j) of each event, the jobs
            for (std::size_t i = 0, j; i < runs.size(); i = j) {
                for (j = i + 1; j < runs.size() && (keys[runs[j].first].track >> 32) == (keys[runs[i].first].track >> 32); j++) {}
                planeTracks.clear();
                for (std::size_t k = i; k < j; k++) for (std::size_t p = runs[k].first; p < runs[k].second; p++) {
                    if (at(p).zD != 0.0) planeTracks.emplace_back(std::lround(at(p).zD * 1000.0), keys[p].track);
                }
                std::sort(planeTracks.begin(), planeTracks.end());
                planeTracks.erase(std::unique(planeTracks.begin(), planeTracks.end()), planeTracks.end());
                int best = 0, nPlanes = 0;
                for (std::size_t a = 0, b; a < planeTracks.size(); a = b) {
                    for (b = a + 1; b < planeTracks.size() && planeTracks[b].first == planeTracks[a].first; b++) {}
                    best = std::max(best, int(b - a)); nPlanes++;
                }
                for (std::size_t k = i; k < j; k++) {nChargedInEvent[k] = int(j - i); nMaxPerPlaneInEvent[k] = best; nPlanesHitInEvent[k] = nPlanes;}
                evGroups.emplace_back(i, j);
            }

            std::vector<Row> &rows = shardRows[shard];
            // misalignment: a tree of its own per shard in a file of misMerger, filled inline (one row per track and seed)
            auto misFile = misOn ? misMerger->GetFile() : nullptr;
            misalign::Totals* mt = misOn ? &shardMis[shard] : nullptr;
            TTree* misTree = nullptr;
            int misEv = 0, misTrack = 0, misSeed = 0, misBadFit = 0; // misBadFit (round 4 B7, branch added only): 1 when the misaligned refit failed, so the reader can tell it from a track with no est neutron (both have NaN dThetaNDeg)
            float misTh = 0, misPh = 0, misDTh = 0, misDPh = 0, misDThN = NAN, misDPhN = NAN; // misDThN, misDPhN: the shift in the est neutron frame (RelToDir), NaN with no est neutron
            Track tm; std::vector<int> misPlane;
            if (misOn) {
                misTree = new TTree("Misalign", "tracker misalignment, dTheta and dPhi per track and seed, no cuts");
                misTree->Branch("fEvent", &misEv); misTree->Branch("trackNo", &misTrack); misTree->Branch("seed", &misSeed);
                misTree->Branch("thetaDeg", &misTh); misTree->Branch("phiDeg", &misPh);
                misTree->Branch("dThetaDeg", &misDTh); misTree->Branch("dPhiDeg", &misDPh);
                misTree->Branch("badFit", &misBadFit);
                misTree->Branch("dThetaNDeg", &misDThN); misTree->Branch("dPhiNDeg", &misDPhN); // the shift in the est neutron frame, NaN when the track has no est neutron
            }
            Track t; // the points of the track in z order, repeats of the same position dropped; one Track for the whole shard, emptied for every track
            std::vector<std::size_t> blockHits; // tracker hits by z, reused the same way
            for (std::size_t job = 0; job < evGroups.size(); job++) {
                const std::size_t run = evGroups[job].first; // the first track of the event, for the per-event counts
                const int ev = at(runs[run].first).eventID;
                // Seed and extend (SeedExtend.h): every charged tracker hit of the event is a candidate, any particle. The hits of the track found are taken off and it runs again on the rest, until it finds no track (as F8_TrackerFits.cpp); each track with 2 or more planes is fitted below and is a row of its own, one hit per plane.
                if (ev < 0) continue;
                const auto ce = ceTracks.find(ev);
                // The Events row: the event level values, for every event with a tracker point, also one the finder skips (the tally columns stay 0)
                EvRow er;
                er.eventID = ev; er.inCE = (ce != ceTracks.end()) ? 1 : 0;
                er.nChargedParticle = nChargedInEvent[run]; er.nMaxChargedPerPlaneEv = nMaxPerPlaneInEvent[run]; er.nPlanesHitEv = nPlanesHitInEvent[run];
                if ((std::size_t)ev < evHitsOf.size()) for (std::size_t i = 0; i < evHitsOf[ev].perPlane.size(); i++) er.nChargedPlane[i] = evHitsOf[ev].perPlane[i];
                if ((std::size_t)ev < evCountsOf.size()) {const EvCounts& ec = evCountsOf[ev]; er.nZdcCharged = ec.zdcCharged; er.nTrackerHitsEv = ec.trackerHits; er.nTrackerTracksEv = ec.trackerTracks; er.zdcKEAll = ec.zdcKEAll;}
                // zdcKEAllD: the all-particle ZDC total (charged and neutral) smeared once like the ZDC, seeded by the event so a rerun gives the same numbers; NAN without a ZDC total (zdcKEAll < 0). The KE cut of F9_PlotReconNew.cpp uses it.
                if (er.zdcKEAll >= 0.0) {
                    TRandom3 rngZdc(2000003u + (unsigned)ev);
                    const double keAll = er.zdcKEAll;
                    er.zdcKEAllD = keAll > 0.0 ? std::max(0.0, rngZdc.Gaus(keAll, keAll * std::sqrt(zdcResA * zdcResA / (keAll / 1000.0) + zdcResB * zdcResB))) : 0.0;
                }
                if ((std::size_t)ev >= evHitsOf.size() || evHitsOf[ev].planes.size() < 2) {shardEv[shard].push_back(er); continue;}
                std::vector<std::size_t> evPts; // the points of the event on a tracker plane, in sorted order
                std::vector<std::size_t> evRunOf; // the run (track) of the event of each point of evPts
                std::vector<double> hx, hy, hz;
                for (std::size_t k = evGroups[job].first; k < evGroups[job].second; k++) for (std::size_t p = runs[k].first; p < runs[k].second; p++) {
                    if (at(p).zD == 0.0 || at(p).z > at(p).zD) continue; // a hit that entered the plane through its back face (z above the plane centre) is not a track hit
                    evPts.push_back(p); evRunOf.push_back(k - evGroups[job].first); hx.push_back(at(p).xD); hy.push_back(at(p).yD); hz.push_back(at(p).zD);
                }
                std::vector<long> evPlanes; // the planes with a kept (front face) hit, back face hits do not make a plane
                for (double zz : hz) evPlanes.push_back(std::lround(zz * 1000.0));
                std::sort(evPlanes.begin(), evPlanes.end()); evPlanes.erase(std::unique(evPlanes.begin(), evPlanes.end()), evPlanes.end());
                std::vector<char> taken(hx.size(), 0); // the hits already in a track found
                // the purity tally (F8_TrackerFits.cpp): per track ID its front face tracker hits and whether it is a CE child; the finder below says which IDs sit in a pure, a mixed or no reconstructed track
                auto ceHit = [&](std::size_t c){return ce != ceTracks.end() && ce->second.count(at(evPts[c]).parentID) > 0;};
                std::map<int, std::pair<int, bool>> trueTrack;
                for (std::size_t c = 0; c < evPts.size(); c++) {auto& tt = trueTrack[at(evPts[c]).trackID]; tt.first++; tt.second = tt.second || ceHit(c);}
                std::set<int> usedIDs, pureIDs, pureCEIDs, mixedCEIDs; // IDs with a hit in any track found, with a pure track (all, CE), CE IDs with a hit in a mixed track
                int nPureTr = 0, nMixedNoCETr = 0;
                // particles that entered a tracker: a run with a hit off the plane-less (zD 0) points, CE if its parent is a CE carbon child; usedRun: a run with a hit in a fit that became a row
                const std::size_t nRunsEv = evGroups[job].second - evGroups[job].first;
                std::vector<char> enteredRun(nRunsEv, 0), usedRun(nRunsEv, 0), ceRun(nRunsEv, 0);
                for (std::size_t k = 0; k < nRunsEv; k++) {
                    const auto &rn = runs[evGroups[job].first + k];
                    for (std::size_t p = rn.first; p < rn.second; p++) if (at(p).zD != 0.0) {enteredRun[k] = 1; break;}
                    ceRun[k] = (ce != ceTracks.end() && ce->second.count(at(rn.first).parentID)) ? 1 : 0;
                }
                if (misOn) mt->nEvents++;
                const std::size_t rowStart = rows.size();
                for (int trackNo = 0; ; trackNo++) {
                    std::vector<double> rx, ry, rz; std::vector<std::size_t> hitOf; // index in the hit vectors of each hit still free
                    for (std::size_t k = 0; k < hx.size(); k++) if (!taken[k]) {rx.push_back(hx[k]); ry.push_back(hy[k]); rz.push_back(hz[k]); hitOf.push_back(k);}
                    const std::vector<std::size_t> found = SeedExtend(rx, ry, rz, evPlanes, hitSigmaMm, trackerSkip);
                    if (found.empty()) break;
                    std::vector<std::size_t> best; // the hits of the track, as indices of evPts
                    for (const std::size_t f : found) {taken[hitOf[f]] = 1; best.push_back(hitOf[f]);}
                    { // the tally takes every track the finder makes, before the fit can drop it, as F8_TrackerFits.cpp did
                        std::set<int> ids; bool anyCE = false;
                        for (const std::size_t c : best) {ids.insert(at(evPts[c]).trackID); anyCE = anyCE || ceHit(c);}
                        usedIDs.insert(ids.begin(), ids.end());
                        if (ids.size() == 1) {nPureTr++; pureIDs.insert(*ids.begin()); if (anyCE) pureCEIDs.insert(*ids.begin());}
                        else if (anyCE) {for (const std::size_t c : best) if (ceHit(c)) mixedCEIDs.insert(at(evPts[c]).trackID);}
                        else nMixedNoCETr++;
                    }
                    if (best.size() < 2) continue;
                    t.clear();
                    int nCEUsed = 0, nOtherUsed = 0, nProtonUsed = 0, nPionUsed = 0, nKaonUsed = 0, nNucleusUsed = 0;
                    for (const std::size_t c : best) {
                        const Point &p = at(evPts[c]);
                        t.push(p.x, p.y, p.z, p.xD, p.yD, p.zD);
                        t.rank.push_back((int)(std::lower_bound(evPlanes.begin(), evPlanes.end(), std::lround(p.zD * 1000.0)) - evPlanes.begin()));
                        if (ce != ceTracks.end() && ce->second.count(p.parentID)) nCEUsed++;
                        else {nOtherUsed++; if (p.pdg == 2212) nProtonUsed++; else if (p.pdg == 211 || p.pdg == -211) nPionUsed++; else if (p.pdg == 321 || p.pdg == -321) nKaonUsed++; else if (p.pdg >= 1000000000) nNucleusUsed++;}
                    }
                    Row r;
                    r.trackNo = trackNo;
                    const std::size_t startPoint = std::min_element(t.z.begin(), t.z.end()) - t.z.begin();

                    FitResult fit = fitTrack(t);
                    if (!std::isfinite(fit.bx)  || !std::isfinite(fit.by))  {continue;}
                    if (!std::isfinite(fit.bxD) || !std::isfinite(fit.byD)) {continue;}
                    if (misOn) { // the same track refitted with every seed's plane offsets added to its block positions
                        const double th0 = std::atan2(std::hypot(fit.bxD, fit.byD), 1.0);
                        double ph0 = std::atan2(fit.byD, fit.bxD); if (ph0 < 0) ph0 += 2.0 * M_PI;
                        const double thDeg = th0 * 180.0 / M_PI, phDeg = ph0 * 180.0 / M_PI;
                        const std::size_t binTot = misalign::NBinsTot(), bin = misalign::BinOf(thDeg);
                        mt->nTracks++;
                        // est neutron of the nominal fit (as the tube code below: the line of the nominal block fit at the middle of the block the first block hit is behind), for the shift in the est neutron frame
                        double nCen[3] = {NAN, NAN, NAN}, thN0 = NAN, phN0 = NAN;
                        {
                            double zFirst = INFINITY;
                            for (std::size_t q = 0; q < t.size(); q++) if (t.zD[q] != 0.0) zFirst = std::min(zFirst, t.zD[q]);
                            const int idxN = std::isfinite(zFirst) ? int(std::upper_bound(blockZ.begin(), blockZ.end(), zFirst) - blockZ.begin()) - 1 : -1;
                            if (idxN >= 0) {
                                const double zMidN = blockZ[idxN], pN[3] = {fit.bxD, fit.byD, 1.0};
                                nCen[0] = fit.x0D + fit.bxD * zMidN; nCen[1] = fit.y0D + fit.byD * zMidN; nCen[2] = zMidN;
                                RelToDir(pN, nCen, thN0, phN0);
                            }
                        }
                        tm = t; misPlane.clear();
                        for (std::size_t q = 0; q < t.size(); q++) misPlane.push_back(misalign::PlaneOf(planeZ, t.zD[q]));
                        { // self check: the refit with the offset scaled by 0 must give the nominal fit exactly
                            double x0 = NAN, y0 = NAN, bx = NAN, by = NAN;
                            LineFit(tm, true, x0, y0, bx, by);
                            mt->maxZeroDiff = (std::isfinite(bx) && std::isfinite(by)) ? std::max(mt->maxZeroDiff, std::max(std::fabs(bx - fit.bxD), std::fabs(by - fit.byD))) : (double)INFINITY;
                        }
                        for (int sd = 1; sd <= misCfg.nSeed; sd++) {
                            const std::vector<double>& o = misOff[sd];
                            for (std::size_t q = 0; q < t.size(); q++) {
                                const int k = misPlane[q];
                                tm.xD[q] = t.xD[q] + (k >= 0 ? o[3 * k] : 0.0);
                                tm.yD[q] = t.yD[q] + (k >= 0 ? o[3 * k + 1] : 0.0);
                                tm.zD[q] = t.zD[q] + (k >= 0 ? o[3 * k + 2] : 0.0);
                            }
                            double x0 = NAN, y0 = NAN, bx = NAN, by = NAN;
                            LineFit(tm, true, x0, y0, bx, by);
                            if (!std::isfinite(bx) || !std::isfinite(by)) { // failed refit: still write the row (NaN shifts) so every (fEvent, trackNo, seed) exists and the reader can count it, never a silent missing row
                                misEv = ev; misTrack = trackNo; misSeed = sd;
                                misTh = (float)thDeg; misPh = (float)phDeg; misDTh = misDPh = misDThN = misDPhN = NAN;
                                misBadFit = 1; misTree->Fill(); misBadFit = 0; mt->nRowsBadFit++;
                                continue;
                            }
                            mt->nRowsFilled++;
                            const double th1 = std::atan2(std::hypot(bx, by), 1.0);
                            double ph1 = std::atan2(by, bx); if (ph1 < 0) ph1 += 2.0 * M_PI;
                            const double dT = (th1 - th0) * 180.0 / M_PI, dP = misalign::WrapDeg((ph1 - ph0) * 180.0 / M_PI);
                            misEv = ev; misTrack = trackNo; misSeed = sd;
                            misTh = (float)thDeg; misPh = (float)phDeg; misDTh = (float)dT; misDPh = (float)dP;
                            misDThN = misDPhN = NAN;
                            if (std::isfinite(nCen[2])) { // same est neutron, the refit direction (bx, by) of the misaligned fit in the est neutron frame against the nominal one
                                const double pM[3] = {bx, by, 1.0}; double thN1 = NAN, phN1 = NAN;
                                RelToDir(pM, nCen, thN1, phN1);
                                misDThN = (float)((thN1 - thN0) * 180.0 / M_PI); misDPhN = (float)misalign::WrapDeg(std::remainder(phN1 - phN0, 2.0 * M_PI) * 180.0 / M_PI);
                            }
                            misTree->Fill();
                            const std::size_t base = (std::size_t)(sd - 1) * binTot;
                            mt->acc.add(base, dT, dP); mt->acc.add(base + bin, dT, dP);
                            mt->hdT.Fill(dT); mt->hdP.Fill(dP);
                            mt->maxAbsD = std::max(mt->maxAbsD, std::max(std::fabs(dT), std::fabs(dP)));
                        }
                    }

                    r.theta = std::atan2(std::hypot(fit.bx, fit.by), 1.0);
                    r.phi   = std::atan2(fit.by, fit.bx);
                    if (r.phi < 0) {r.phi += 2.0 * M_PI;}

                    r.dTheta = std::atan2(std::hypot(fit.bxD, fit.byD), 1.0);
                    r.dPhi   = std::atan2(fit.byD, fit.bxD);
                    if (r.dPhi < 0) {r.dPhi += 2.0 * M_PI;}

                    r.eventID = ev;

                    r.xVertex = t.x[startPoint];
                    r.yVertex = t.y[startPoint];
                    r.zVertex = t.z[startPoint];

                    r.x0D = fit.x0D; r.y0D = fit.y0D; r.bxD = fit.bxD; r.byD = fit.byD;

                    r.zBxRecon = (fit.bxD != 0) ? -fit.x0D/fit.bxD : 0;

                    r.nPlanesUsed = int(t.size()); r.nCEUsed = nCEUsed; r.nOtherUsed = nOtherUsed; r.nProtonUsed = nProtonUsed; r.nPionUsed = nPionUsed; r.nKaonUsed = nKaonUsed; r.nNucleusUsed = nNucleusUsed;
                    r.nSharedPlanes = 0; // the planes of this fit with more than 1 front face hit in the event (evPts, the hits nHitPlane<i> counts), the hit of the track itself included
                    for (std::size_t i = 0; i < t.size(); i++) {
                        const int pl = misalign::PlaneOf(planeZ, t.zD[i]);
                        int nOnPlane = 0;
                        for (std::size_t c = 0; c < hz.size(); c++) if (misalign::PlaneOf(planeZ, hz[c]) == pl) nOnPlane++;
                        if (nOnPlane > 1) r.nSharedPlanes++;
                    }
                    r.evClass = nCEUsed == 0 ? 2 : (nOtherUsed == 0 ? 0 : 1);
                    r.isFromCE = r.evClass <= 1 ? 1 : 0; // the fit used a CE child hit
                    FitQuality(t, fit.x0, fit.y0, fit.bx, fit.by, false, r.resRms, r.r2);
                    FitQuality(t, fit.x0D, fit.y0D, fit.bxD, fit.byD, true, r.resDRms, r.r2D);
                    r.impact  = ImpactToAxis(fit.x0, fit.y0, fit.bx, fit.by);
                    r.impactD = ImpactToAxis(fit.x0D, fit.y0D, fit.bxD, fit.byD);

                    {
                        blockHits.clear();
                        for (std::size_t i = 0; i < t.size(); i++) {if (t.zD[i] != 0.0) {blockHits.push_back(i);}}
                        std::sort(blockHits.begin(), blockHits.end(), [&](std::size_t a, std::size_t b){return t.zD[a] < t.zD[b];});
                        r.nHits = (int)blockHits.size();
                        r.firstXD = r.nHits ? t.xD[blockHits.front()] : NAN; r.firstYD = r.nHits ? t.yD[blockHits.front()] : NAN;
                        r.lastXD = r.nHits ? t.xD[blockHits.back()] : NAN; r.lastYD = r.nHits ? t.yD[blockHits.back()] : NAN; // the last tracker hit (highest z), the plane before the ZDC
                        r.lastX = r.nHits ? t.x[blockHits.back()] : NAN; r.lastY = r.nHits ? t.y[blockHits.back()] : NAN;
                        r.resHalfRatioD = NAN;
                        if (r.nHits > 2) {
                            const double r1 = ResidualRmsHits(t, blockHits, 0, 2, fit.x0D, fit.y0D, fit.bxD, fit.byD), r2h = ResidualRmsHits(t, blockHits, 2, blockHits.size(), fit.x0D, fit.y0D, fit.bxD, fit.byD);
                            if (r1 > 0) {r.resHalfRatioD = r2h / r1;}
                        }
                    }
                    // Vertex tube: the fitted lines (true and block-position) extended back across the carbon block just upstream of the first tracker hit.
                    // tubeBlock -1 (all tube values NAN) with no tracker hit or a first hit upstream of every block.
                    r.tubeBlock = -1;
                    r.tubeZ0 = r.tubeZ1 = r.tubeRadius = NAN;
                    r.thetaNMin = r.thetaNMax = r.phiNMid = r.phiNHalf = r.tubeX0 = r.tubeY0 = r.tubeX1 = r.tubeY1 = NAN;
                    r.thetaRelN = r.thetaRelNMin = r.thetaRelNMax = r.phiRelN = r.phiRelNHalf = NAN;
                    r.thetaRelND = r.thetaRelNDMin = r.thetaRelNDMax = r.phiRelND = r.phiRelNDHalf = NAN;
                    r.thetaRelNDBMin = r.thetaRelNDBMax = r.phiRelNDBHalf = r.thetaLabDBMin = r.thetaLabDBMax = r.phiLabDBHalf = NAN;
                    if (r.nHits > 0) {
                        const double zFirst = t.zD[blockHits.front()];
                        const int idx = int(std::upper_bound(blockZ.begin(), blockZ.end(), zFirst) - blockZ.begin()) - 1;
                        if (idx >= 0) {
                            r.tubeBlock = idx;
                            r.tubeZ0 = blockZ[idx] - halfBlockMm; r.tubeZ1 = blockZ[idx] + halfBlockMm;
                            // The tube line is the weighted block-position fit itself (x0D, bxD, y0D, byD, LineFit): the 2 hits right after the CE block (the first 2 in z, the first hit is already
                            // behind the block) have weight 1, the third 0.5 and every later hit 0.25 (WeightOfRank), since the later hits have scattered more. A hit of weight w has error hitSigmaMm / sqrt(w), so
                            // sigma^2 = s^2 (1/W + (z - zMean)^2 / Sxx) with W = sum w, Sxx = sum w (z - zMean)^2, taken at the block centre. NAN with fewer than 2 hits or no spread in zD.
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
                            if (blockHits.size() >= 2 && sxx > 0.0) {
                                const auto lineX = [&](double zz){return fit.x0D + fit.bxD * zz;};
                                const auto lineY = [&](double zz){return fit.y0D + fit.byD * zz;};
                                const double dz = blockZ[idx] - zMean;
                                constexpr double kTubeSigmas = 2.0; // holds 92% of the CE vertices of the 801x801 run (1.5: 67%, 2.25: 98%, 2.45: 99%); PlotTubeDebug.cpp repeats this number
                                r.tubeRadius = kTubeSigmas * hitSigmaMm * std::sqrt(1.0 / sw + dz * dz / sxx);
                                r.tubeX0 = lineX(r.tubeZ0); r.tubeY0 = lineY(r.tubeZ0);
                                r.tubeX1 = lineX(r.tubeZ1); r.tubeY1 = lineY(r.tubeZ1);
                                // Initial neutron direction range: the neutron flies straight from the beam origin (0, 0, 0) to its CE vertex, so every point of the tube (the weighted line over the block
                                // z range, radius tubeRadius) gives a direction. Sampled along the line: at a sample (x, y, z) with rho = hypot(x, y), theta runs from atan((rho - R) / z) (0 when rho < R) to
                                // atan((rho + R) / z), phi covers phiCentre +- asin(R / rho), all of 2 pi when rho < R. thetaNMin / thetaNMax in rad, phiNMid / phiNHalf: centre in [0, 2 pi) and half width of the phi range.
                                const double R = r.tubeRadius, phiRef = std::atan2(lineY(blockZ[idx]), lineX(blockZ[idx]));
                                constexpr int kTubeSamples = 41;
                                // The neutron does not always start at the origin: with randPos the gun draws its start from a gaussian (5generator.cc: sigma x 0.0055 mm, y 0.003 mm, z 15 mm), not stored
                                // per event. The start counts as an error like the tube: kTubeSigmas sigma of the beam spot widens the tube radius in x, y (rBeam) and moves the start by +-zBeam along z.
                                constexpr double kBeamSigmaX = 0.0055, kBeamSigmaY = 0.003, kBeamSigmaZ = 15.0;
                                const double rBeam = kTubeSigmas * std::hypot(kBeamSigmaX, kBeamSigmaY), zBeam = kTubeSigmas * kBeamSigmaZ, Rn = R + rBeam;
                                double thLo = INFINITY, thHi = 0.0, phLo = INFINITY, phHi = -INFINITY;
                                for (int s = 0; s < kTubeSamples; s++) {
                                    const double zs = r.tubeZ0 + (r.tubeZ1 - r.tubeZ0) * s / (kTubeSamples - 1);
                                    const double xs = lineX(zs), ys = lineY(zs), rho = std::hypot(xs, ys);
                                    thLo = std::min(thLo, std::atan2(std::max(0.0, rho - Rn), zs + zBeam)); // the start behind the sample is the longest flight, the smallest angle
                                    thHi = std::max(thHi, std::atan2(rho + Rn, zs - zBeam));
                                    const double half = rho > Rn ? std::asin(Rn / rho) : M_PI;
                                    const double d = std::remainder(std::atan2(ys, xs) - phiRef, 2.0 * M_PI); // phi of the sample relative to the centre of the tube, in (-pi, pi]
                                    phLo = std::min(phLo, d - half); phHi = std::max(phHi, d + half);
                                }
                                r.thetaNMin = thLo; r.thetaNMax = thHi;
                                r.phiNHalf = std::min(M_PI, (phHi - phLo) / 2.0);
                                r.phiNMid = std::fmod(phiRef + (phLo + phHi) / 2.0 + 4.0 * M_PI, 2.0 * M_PI);

                                // The proton direction of each fit (true position: bx, by; block position: bxD, byD) in the frame where the estimated neutron points along z. The estimate is the direction
                                // from the beam origin to the tube centre at the middle of the block; the Min / Max (theta) and Half (phi, the largest offset from the estimate) come from every neutron
                                // the start and the tube allow: the start z at 0 and +-zBeam (the x, y spread of the start is inside Rn), the end at the block front, middle and back, each at the tube centre and
                                // on a circle of radius Rn around it (8 points).
                                const double pTrue[3] = {fit.bx, fit.by, 1.0}, pBlock[3] = {fit.bxD, fit.byD, 1.0};
                                const double zMid = blockZ[idx], nCentre[3] = {lineX(zMid), lineY(zMid), zMid};
                                double thC[2], phC[2], thMin[2], thMax[2], phHalf[2];
                                // The block direction is the slope of the block-position line fit, and a block hit sits on a grid (error hitSigmaMm = pitch / sqrt(12) per hit): the slope error of the weighted fit is
                                // kTubeSigmas * hitSigmaMm / sqrt(Sxx) in x and in y. Its own range (thetaRelNDBMin/Max, phiRelNDBHalf in the est neutron frame, thetaLabDBMin/Max, phiLabDBHalf about the lab z axis)
                                // is the direction at the four corners of that slope error, the neutron at its centre; the neutron range (thetaRelNDMin/Max, phiRelNDHalf) does not include it.
                                const double slopeSig = kTubeSigmas * hitSigmaMm / std::sqrt(sxx);
                                const double vx[5] = {0.0, 1.0, 1.0, -1.0, -1.0}, vy[5] = {0.0, 1.0, -1.0, 1.0, -1.0};
                                RelToDir(pTrue, nCentre, thC[0], phC[0]); RelToDir(pBlock, nCentre, thC[1], phC[1]);
                                for (int f = 0; f < 2; f++) {thMin[f] = thC[f]; thMax[f] = thC[f]; phHalf[f] = 0.0;}
                                for (const double zStart : {-zBeam, 0.0, zBeam}) for (const double zEnd : {r.tubeZ0, zMid, r.tubeZ1}) for (int k = 0; k < 9; k++) {
                                    const double a = (k - 1) * M_PI / 4.0, ex = lineX(zEnd) + (k ? Rn * std::cos(a) : 0.0), ey = lineY(zEnd) + (k ? Rn * std::sin(a) : 0.0);
                                    const double nS[3] = {ex, ey, zEnd - zStart};
                                    for (int f = 0; f < 2; f++) {
                                        double th, ph; RelToDir(f ? pBlock : pTrue, nS, th, ph);
                                        thMin[f] = std::min(thMin[f], th); thMax[f] = std::max(thMax[f], th);
                                        phHalf[f] = std::max(phHalf[f], std::fabs(std::remainder(ph - phC[f], 2.0 * M_PI)));
                                    }
                                }
                                r.thetaRelN = thC[0]; r.thetaRelNMin = thMin[0]; r.thetaRelNMax = thMax[0]; r.phiRelN = phC[0]; r.phiRelNHalf = phHalf[0];
                                r.thetaRelND = thC[1]; r.thetaRelNDMin = thMin[1]; r.thetaRelNDMax = thMax[1]; r.phiRelND = phC[1]; r.phiRelNDHalf = phHalf[1];
                                // the block grid alone: the four slope corners with the neutron at its centre, and the same corners about the lab z axis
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
                        }
                    }
                    for (const std::size_t c : best) usedRun[evRunOf[c]] = 1;
                    rows.push_back(r);
                } // the tracks of the event
                for (std::size_t k = 0; k < nRunsEv; k++) if (enteredRun[k]) {
                    (ceRun[k] ? er.nCEPartEv : er.nOtherPartEv)++;
                    if (usedRun[k]) (ceRun[k] ? er.nCERecoEv : er.nOtherRecoEv)++;
                }
                er.nRecoEv = int(rows.size() - rowStart);
                // the rest of the tally (F8_TrackerFits.cpp). The plane of a hit is the plane of planeZ nearest to its z, as nChargedPlane; a plane no event hits still counts for the chain and the last tracker.
                const auto planeOf = [&](double z){
                    const auto it = std::lower_bound(planeZ.begin(), planeZ.end(), z);
                    std::size_t k = it - planeZ.begin();
                    if (k > 0 && (k == planeZ.size() || z - planeZ[k - 1] < planeZ[k] - z)) k--;
                    return (int)std::min(k, planeZ.size() - 1);
                };
                for (const int id : mixedCEIDs) if (!pureCEIDs.count(id) && trueTrack[id].first >= 2) er.nMixedCEEv++; // only the particles with 2+ hits, the reconstructable ones
                er.nPureEv = nPureTr; er.nMixedNoCEEv = nMixedNoCETr; er.nPureCEEv = (int)pureCEIDs.size(); er.nPureTrueEv = (int)pureIDs.size();
                er.trkClassEv = er.nPureCEEv > 0 ? 1 : (er.nMixedCEEv > 0 ? 2 : 0);
                for (const auto& [id, tt] : trueTrack) {
                    er.maxHitEv = std::max(er.maxHitEv, tt.first);
                    if (tt.first < 2) continue;
                    er.nTrueEv++; if (tt.second) er.nTrueCEEv++;
                    if (!usedIDs.count(id)) {er.nMissingEv++; if (tt.second) er.nMissingCEEv++;}
                }
                std::map<int, int> lastOf; // track ID -> its highest tracker plane index
                std::vector<int> cntPlane(planeZ.size(), 0);
                for (std::size_t c = 0; c < evPts.size(); c++) {
                    const int p = planeOf(hz[c]);
                    cntPlane[p]++;
                    auto it = lastOf.find(at(evPts[c]).trackID);
                    if (it == lastOf.end()) lastOf[at(evPts[c]).trackID] = p; else it->second = std::max(it->second, p);
                }
                int run1 = 0; // the longest run of trackers in a row with exactly 1 charged hit, any start
                for (const int n : cntPlane) {run1 = n == 1 ? run1 + 1 : 0; er.chainLenEv = std::max(er.chainLenEv, run1);}
                for (std::size_t p = 0; p < cntPlane.size(); p++) er.nHitPlane[p] = cntPlane[p];
                for (const auto& [id, p] : lastOf) {
                    const auto& tt = trueTrack[id];
                    if (tt.first < 2) continue;
                    er.trueLastPlane.push_back(p + 1); er.trueKind.push_back(!tt.second ? 0 : (pureCEIDs.count(id) ? 2 : 1));
                    if (er.maxHitEv >= 2 && tt.first == er.maxHitEv) er.maxHitLastEv = std::max(er.maxHitLastEv, p + 1);
                }
                shardEv[shard].push_back(er);
            }
            if (misOn) misFile->Write();
        }, ROOT::TSeqU(nShards));
        if (misOn) for (const auto& m : shardMis) misTotal.merge(m);

        // TTree::Fill is not thread-safe: every shard fills a TTree of its own in a file the TBufferMerger gives it, in parallel, and the merger appends them into AnglesRaw.
        // A file's rows come from the shards in the order they finish, nothing reads them by position.
        const auto tWrite0 = Clock::now();
        ROOT::TThreadExecutor writePool;
        writePool.Foreach([&](unsigned shard){
            auto outFile = merger.GetFile();
            TTree *tree = new TTree("AnglesRaw", "Reconstructed Angles, every recon track before any cut");
            // one branch per Row field; a row is a track (fEvent and trackNo). zdcKEAll / zdcKEAllD are the true and smeared KE summed over all particles at the ZDC, charged and neutral (-1 / NAN without the sim column),
            // r2 / r2D are not cut on,
            // firstXD / firstYD the block position (mm) of the first tracker hit (lowest z), lastXD / lastYD (block) and lastX / lastY (true) the position (mm) of the last tracker hit (highest z, the plane before the ZDC), resHalfRatioD the block residual of the hits after the first 2 over the first 2 (NAN with 2 or fewer),
            // nChargedParticle the tracks of the event that entered a tracker (any pdg), nTrackerHitsEv / nTrackerTracksEv from the sim EventSummary (all charged particles), nMaxChargedPerPlaneEv the most charged tracks
            // (TrackerHitsAll) that entered one tracker plane in the event, nPlanesHitEv the distinct tracker planes those tracks entered (the 5_avgTrackerHitsPerPlane denominator: a plane only a single-plane hit touched is not counted),
            // inCE: the event has a carbon CE (truth), isFromCE: the fit used a CE child hit (evClass 0 or 1)
            Row cur;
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
            // vertex tube: tubeBlock the index of the carbon block just upstream of the first tracker hit (-1 none), tubeZ0 / tubeZ1 its front and back face (mm).
            // The block line fit (x0DOut..) is weighted, graded by rank in z (WeightOfRank): 1, 1, 0.5, 0.25, 0.25, ... The tube centre at a face is x0DOut + bxDOut * tubeZ (tubeX0.. hold it),
            // tubeRadius the 2 sigma fit error (mm) of the block fit at the block centre
            tree->Branch("tubeBlock", &cur.tubeBlock);
            tree->Branch("tubeZ0", &cur.tubeZ0);
            tree->Branch("tubeZ1", &cur.tubeZ1);
            // initial neutron direction range of the tube, neutron from the beam origin (0, 0, 0): thetaNMin / thetaNMax (rad), phiNMid (centre, [0, 2 pi) rad) and phiNHalf (half width, pi = every phi, the tube covers the axis)
            tree->Branch("thetaNMin", &cur.thetaNMin);
            tree->Branch("thetaNMax", &cur.thetaNMax);
            tree->Branch("phiNMid", &cur.phiNMid);
            tree->Branch("phiNHalf", &cur.phiNHalf);
            // tubeX0 / tubeY0 and tubeX1 / tubeY1: the centre of the tube (the weighted line) at the front and back face of the block (mm)
            tree->Branch("tubeX0", &cur.tubeX0);
            tree->Branch("tubeY0", &cur.tubeY0);
            tree->Branch("tubeX1", &cur.tubeX1);
            tree->Branch("tubeY1", &cur.tubeY1);
            // proton angles (rad) in the frame of the estimated neutron (RelToDir): thetaRelN / phiRelN for the true-position fit (outTheta, outPhi), thetaRelND / phiRelND for the block fit (outDTheta, outDPhi),
            // the neutron estimate is the direction from the beam origin to the tube centre at the block middle; Min / Max the theta range and Half the phi half width over every neutron the start spread and the tube allow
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
            tree->Branch("nSharedPlanes", &cur.nSharedPlanes); // planes of the fit with more than 1 event hit (0 = clean track, the F9 7_megaCutClean cut)
            tree->Branch("nCEUsed", &cur.nCEUsed);
            tree->Branch("nOtherUsed", &cur.nOtherUsed);
            tree->Branch("evClass", &cur.evClass);
            tree->Branch("nProtonUsed", &cur.nProtonUsed);
            tree->Branch("nPionUsed", &cur.nPionUsed);
            tree->Branch("nKaonUsed", &cur.nKaonUsed);
            tree->Branch("nNucleusUsed", &cur.nNucleusUsed);
            // The event level values every macro cuts on, repeated on each track row of the event (the columns of the Events tree below, same names). The old way, Events as a friend of AnglesRaw indexed
            // on fEvent, broke above about 44.7M events (the index is 24 bytes per event and ROOT writes at most 1 GB per object) and cost 0.9 GB of RAM per RDataFrame slot, so nothing is joined any more.
            // Not here (Events only): nHitPlane<i> and the purity tally, which F8_TrackerFits.cpp and PErrorBudget.cpp read from Events directly.
            struct EvCols {
                int inCE = 0, nChargedParticle = 0, nZdcCharged = -1, nTrackerHitsEv = -1, nTrackerTracksEv = -1, nMaxChargedPerPlaneEv = 0, nPlanesHitEv = 0;
                int nChargedPlane[kMaxPlanes] = {};
                double zdcKEAll = -1.0, zdcKEAllD = NAN;
                int nCEPartEv = 0, nOtherPartEv = 0, nCERecoEv = 0, nOtherRecoEv = 0, nRecoEv = 0;
            } evc;
            tree->Branch("inCE", &evc.inCE); // the event has a carbon CE (truth)
            tree->Branch("nChargedParticle", &evc.nChargedParticle);
            tree->Branch("nZdcCharged", &evc.nZdcCharged);
            tree->Branch("nTrackerHitsEv", &evc.nTrackerHitsEv);
            tree->Branch("nTrackerTracksEv", &evc.nTrackerTracksEv);
            tree->Branch("nMaxChargedPerPlaneEv", &evc.nMaxChargedPerPlaneEv);
            tree->Branch("nPlanesHitEv", &evc.nPlanesHitEv);
            for (std::size_t i = 0; i < planeZ.size(); i++) tree->Branch(Form("nChargedPlane%d", (int)i), &evc.nChargedPlane[i]);
            tree->Branch("zdcKEAll", &evc.zdcKEAll);
            tree->Branch("zdcKEAllD", &evc.zdcKEAllD);
            tree->Branch("nCEPartEv", &evc.nCEPartEv);
            tree->Branch("nOtherPartEv", &evc.nOtherPartEv);
            tree->Branch("nCERecoEv", &evc.nCERecoEv);
            tree->Branch("nOtherRecoEv", &evc.nOtherRecoEv);
            tree->Branch("nRecoEv", &evc.nRecoEv);
            std::unordered_map<int, std::size_t> evIndex; // event number to its EvRow of this shard (a shard holds every track of its events)
            evIndex.reserve(shardEv[shard].size() * 2);
            for (std::size_t i = 0; i < shardEv[shard].size(); i++) evIndex[shardEv[shard][i].eventID] = i;
            for (const Row &r : shardRows[shard]) {
                cur = r;
                const EvRow &e = shardEv[shard][evIndex.at(r.eventID)];
                evc.inCE = e.inCE; evc.nChargedParticle = e.nChargedParticle; evc.nZdcCharged = e.nZdcCharged; evc.nTrackerHitsEv = e.nTrackerHitsEv; evc.nTrackerTracksEv = e.nTrackerTracksEv;
                evc.nMaxChargedPerPlaneEv = e.nMaxChargedPerPlaneEv; evc.nPlanesHitEv = e.nPlanesHitEv;
                for (std::size_t i = 0; i < planeZ.size(); i++) evc.nChargedPlane[i] = e.nChargedPlane[i];
                evc.zdcKEAll = e.zdcKEAll; evc.zdcKEAllD = e.zdcKEAllD;
                evc.nCEPartEv = e.nCEPartEv; evc.nOtherPartEv = e.nOtherPartEv; evc.nCERecoEv = e.nCERecoEv; evc.nOtherRecoEv = e.nOtherRecoEv; evc.nRecoEv = e.nRecoEv;
                tree->Fill();
            }
            outFile->Write();
            shardRows[shard].clear(); shardRows[shard].shrink_to_fit();
            // the Events tree: a row per event, every event level value (the columns the rows of AnglesRaw used to repeat) and the tally
            auto evFile = evMerger.GetFile();
            TTree *evTree = new TTree("Events", "One row per event: event level values and the tracker purity tally");
            EvRow ec;
            evTree->Branch("fEvent", &ec.eventID);
            evTree->Branch("inCE", &ec.inCE); // the event has a carbon CE (truth)
            evTree->Branch("nChargedParticle", &ec.nChargedParticle); // the tracks of the event that entered a tracker (any pdg)
            evTree->Branch("nZdcCharged", &ec.nZdcCharged); // nZdcCharged, nTrackerHitsEv, nTrackerTracksEv from the sim EventSummary (all charged particles), -1 without the sim column
            evTree->Branch("nTrackerHitsEv", &ec.nTrackerHitsEv);
            evTree->Branch("nTrackerTracksEv", &ec.nTrackerTracksEv);
            evTree->Branch("nMaxChargedPerPlaneEv", &ec.nMaxChargedPerPlaneEv); // the most charged tracks (TrackerHitsAll) that entered one tracker plane
            evTree->Branch("nPlanesHitEv", &ec.nPlanesHitEv); // the distinct tracker planes those tracks entered (the 5_avgTrackerHitsPerPlane denominator)
            for (std::size_t i = 0; i < planeZ.size(); i++) evTree->Branch(Form("nChargedPlane%d", (int)i), &ec.nChargedPlane[i]); // charged hits of the event on tracker plane i (z order, the last is the plane in front of the ZDC)
            for (std::size_t i = 0; i < planeZ.size(); i++) evTree->Branch(Form("nHitPlane%d", (int)i), &ec.nHitPlane[i]); // front face tracker hits (the finder's) of the event on plane i, F8_TrackerFits.cpp
            evTree->Branch("zdcKEAll", &ec.zdcKEAll); // true KE sum of every particle (charged and neutral) at the ZDC entry (MeV), -1 without the sim column
            evTree->Branch("zdcKEAllD", &ec.zdcKEAllD); // zdcKEAll smeared once with the ZDC resolution (MeV), NAN without it; the KE cut of F9_PlotReconNew.cpp
            evTree->Branch("nCEPartEv", &ec.nCEPartEv); // particles that entered a tracker, CE children / every other one
            evTree->Branch("nOtherPartEv", &ec.nOtherPartEv);
            evTree->Branch("nCERecoEv", &ec.nCERecoEv); // those with a hit in a fit of the event
            evTree->Branch("nOtherRecoEv", &ec.nOtherRecoEv);
            evTree->Branch("nRecoEv", &ec.nRecoEv); // the fits (AnglesRaw rows) of the event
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
            for (const EvRow &e : shardEv[shard]) {
                ec = e;
                evTree->Fill();
            }
            evFile->Write();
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
    // Events has no index: AnglesRaw carries the event columns the macros cut on itself (see the write above), and the macros that need the tally read Events directly
    TFile f("cuts/cut_events.root", "READ");
    TTree* ev = f.IsZombie() ? nullptr : (TTree*)f.Get("Events");
    if (!ev){Error("ReconAngleAll", "no Events tree in cuts/cut_events.root"); return;}
    printf(">>> ReconAngleAll Events: %lld events\n", (long long)ev->GetEntries());
}
