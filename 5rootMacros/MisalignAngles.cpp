#include <TFile.h>
#include <TChain.h>
#include <TTree.h>
#include <TH1D.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TRandom3.h>
#include <TDatabasePDG.h>
#include <TParticlePDG.h>
#include <ROOT/TBufferMerger.hxx>
#include <ROOT/RDataFrame.hxx>
#include <ROOT/TTreeProcessorMT.hxx>
#include <ROOT/TThreadExecutor.hxx>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <thread>
#include <string>
#include <vector>

#include "FitCore.h"
#include "SeedExtend.h"

// MisalignAngles: the theta and phi error of the proton direction caused by a tracker misalignment.
//
// It reproduces the track finding and the block position (D) fit of ReconAngleAll.cpp on the raw TrackerHitsAll tree (same hit selection, same SeedExtend finder, same weighted LineFit, same trackNo
// numbering) with the NOMINAL plane positions: that is the reference. Then, for seed s = 1..nSeed, every tracker plane k (the plane of StackZ(settings).planeZ nearest to the hit) gets one
// offset vector, offsetMm times an isotropic random unit vector (TRandom3 seeded from s and k, so a rerun gives the same numbers), and the tracks are refitted.
//
// HOW THE OFFSET IS APPLIED: the sim is the truth and sits at the nominal planes. The reconstruction is the one that is wrong: it believes plane k is at nominal + d_k. So the offset d_k is ADDED to the
// block position of every hit on that plane (xD += dx, yD += dy, zD += dz) and the refit uses these shifted coordinates as if they were the nominal geometry. The rank of a hit in the weights and the plane it belongs
// to are the nominal ones (the plane grouping key is the nominal z). The sign of the offset does not matter for the RMS, since the random vector is isotropic.
// The finder runs on the nominal hits only: the hit set of every track is the one of the reference, so a track keeps its trackNo and every row of the nominal analysis has a row in every seed. The refit
// moves only the fit, not the assignment of hits to tracks (a 1 mm shift does not move a hit out of the road of a 5 um .. 0.5 mm pitch grid in a way that matters for the angle).
// The fit of the true positions (x, y, z) of ReconAngleAll is not done: only the block fit gives outDTheta, outDPhi, and its finiteness is the same condition (2 or more planes with a z spread).
//
// Output: cuts/misalign_tracks.root, tree Misalign, one row per track and seed, key (fEvent, trackNo) = the same key as AnglesRaw (cuts/cut_angles_all.root) plus seed;
//   thetaDeg, phiDeg: the nominal block fit direction (outDTheta, outDPhi of AnglesRaw, in degrees, phi in [0, 360)); dThetaDeg = theta(misaligned) - theta(nominal), dPhiDeg = phi(misaligned) - phi(nominal) wrapped to [-180, 180].
// plots/11_errorBudget/misalignment.csv (item,quantity,value,error,note) and misalignment.pdf. No cut is applied: the title says "no cuts".
//
// Run from a run folder: root -l -b -q 'MisalignAngles.cpp(nSeed, offsetMm, maxEvents)' (defaults 20, 1.0, 0 = all events).
// ANA_FILES_PER_PASS (default 8) raw files are read at a time, like ReconAngleAll.

namespace misalign {

struct HitPt {int ev; double z, xD, yD, zD;}; // one tracker entry: z the entry z (front face test), (xD, yD, zD) the block position

struct MTrack { // the block points of one track
    std::vector<double> xD, yD, zD;
    std::vector<int> rank; // position of the plane among the planes hit in the event (nominal)
    std::size_t size() const {return zD.size();}
};

// Weights and line fit: a faithful copy of WeightOfRank / PointWeight / LineFit(block = true) of ReconAngleAll.cpp (static there, a macro cannot include it without running it twice).
static double WeightOfRank(std::size_t rank){return rank < 2 ? 1.0 : (rank == 2 ? 0.5 : 0.25);}
static double PointWeight(const MTrack& t, std::size_t i, std::size_t k){return WeightOfRank(t.rank.empty() ? k : (std::size_t)t.rank[i]);}
static void BlockLineFit(const MTrack& t, double& x0, double& y0, double& bx, double& by){
    const std::vector<double>& X = t.xD; const std::vector<double>& Y = t.yD; const std::vector<double>& Z = t.zD;
    thread_local std::vector<std::size_t> idx;
    idx.clear();
    for (std::size_t i = 0; i < t.size(); i++) {
        if (t.zD[i] == 0.0) {continue;}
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
// theta (rad) and phi (rad, [0, 2 pi)) of the block fit direction, as r.dTheta, r.dPhi of ReconAngleAll.cpp; false when the fit is not finite
static bool BlockAngles(const MTrack& t, double& theta, double& phi){
    double x0 = NAN, y0 = NAN, bx = NAN, by = NAN;
    BlockLineFit(t, x0, y0, bx, by);
    if (!std::isfinite(bx) || !std::isfinite(by)) return false;
    theta = std::atan2(std::hypot(bx, by), 1.0);
    phi = std::atan2(by, bx);
    if (phi < 0) phi += 2.0 * M_PI;
    return true;
}
static double WrapDeg(double d){while (d > 180.0) d -= 360.0; while (d < -180.0) d += 360.0; return d;}

// theta bins (deg) of the nominal block fit direction; bin 0 of the accumulators is every track
static const std::vector<double>& ThetaEdges(){static const std::vector<double> e = {0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 12, 90}; return e;}

// per seed and bin (index seed * nBinsTot + b) the count and the sums of dTheta and dPhi (deg) and their squares
struct Acc {
    std::vector<double> n, sT, qT, sP, qP;
    void init(std::size_t size){n.assign(size, 0.0); sT = qT = sP = qP = n;}
    void add(std::size_t i, double dT, double dP){n[i] += 1; sT[i] += dT; qT[i] += dT * dT; sP[i] += dP; qP[i] += dP * dP;}
    void merge(const Acc& o){for (std::size_t i = 0; i < n.size(); i++) {n[i] += o.n[i]; sT[i] += o.sT[i]; qT[i] += o.qT[i]; sP[i] += o.sP[i]; qP[i] += o.qP[i];}}
};

static void PrefetchFiles(const std::vector<std::string>& names, std::size_t lo, std::size_t hi){
    std::vector<char> buf(8u << 20);
    for (std::size_t i = lo; i < hi; i++){
        FILE* f = std::fopen(names[i].c_str(), "rb");
        if (!f) continue;
        while (std::fread(buf.data(), 1, buf.size(), f) == buf.size()) {}
        std::fclose(f);
    }
}

} // namespace misalign

void MisalignAngles(int nSeed = 20, double offsetMm = 1.0, long maxEvents = 0){
    using namespace misalign;
    if (nSeed < 1) nSeed = 1;
    ROOT::EnableImplicitMT(NThreads());
    ROOT::TTreeProcessorMT::SetTasksPerWorkerHint(4);

    const auto settings = ReadSettings();
    const StackLayout lay = StackZ(settings);
    const std::vector<double> planeZ = lay.planeZ;
    const std::size_t nPl = planeZ.size();
    const double hitSigmaMm = 400.0 / settings.at("nCols_blocks") / std::sqrt(12.0);
    const int trackerSkip = (settings.count("trackerEfficiency") && settings.at("trackerEfficiency") < 1.0) ? 1 : 0;

    // one offset vector (mm) per seed and plane: offsetMm times an isotropic unit vector (cos theta uniform, phi uniform), TRandom3 seeded from the seed and the plane
    std::vector<std::vector<double>> off(nSeed + 1, std::vector<double>(3 * nPl, 0.0));
    for (int s = 1; s <= nSeed; s++) for (std::size_t k = 0; k < nPl; k++) {
        TRandom3 rng(7919u * (unsigned)s + 104729u * (unsigned)(k + 1) + 12345u);
        const double c = 2.0 * rng.Rndm() - 1.0, ph = 2.0 * M_PI * rng.Rndm(), sn = std::sqrt(std::max(0.0, 1.0 - c * c));
        off[s][3 * k] = offsetMm * sn * std::cos(ph); off[s][3 * k + 1] = offsetMm * sn * std::sin(ph); off[s][3 * k + 2] = offsetMm * c;
    }
    // the plane of a z (mm): the nearest planeZ within 1 mm, else -1
    auto planeOf = [&](double z){
        const auto it = std::lower_bound(planeZ.begin(), planeZ.end(), z);
        std::size_t k = it - planeZ.begin();
        if (k > 0 && (k == planeZ.size() || z - planeZ[k - 1] < planeZ[k] - z)) k--;
        return (k < planeZ.size() && std::fabs(planeZ[k] - z) < 1.0) ? (int)k : -1;
    };

    const std::vector<double>& edges = ThetaEdges();
    const std::size_t nBins = edges.size() - 1, nBinsTot = nBins + 1;
    auto binOf = [&](double thDeg){ // 1 .. nBins
        const std::size_t b = std::upper_bound(edges.begin(), edges.end(), thDeg) - edges.begin();
        return (std::size_t)std::min(std::max<long>((long)b, 1), (long)nBins);
    };

    gSystem->mkdir("cuts", kTRUE);
    TTree::SetMaxTreeSize(4000000000000LL);
    ROOT::TBufferMerger merger("cuts/misalign_tracks.root", "RECREATE", 106);

    // histograms of all rows (all seeds)
    const int nHBinT = 400, nHBinP = 360;
    const double hRangeT = 0.5; // deg, dTheta
    TH1D hdT("hdT", "", nHBinT, -hRangeT, hRangeT), hdP("hdP", "", nHBinP, -180, 180);
    hdT.SetDirectory(nullptr); hdP.SetDirectory(nullptr);

    Acc total; total.init((std::size_t)nSeed * nBinsTot);
    double maxZeroDiff = 0.0; // the largest |d| of the self check: the same refit with the offset scaled by 0
    double maxAbsD = 0.0;     // the largest |dTheta|, |dPhi| of the run (used for the offsetMm = 0 check)
    long long nTracks = 0, nEventsSeen = 0;

    TChain rawFiles("TrackerHitsAll");
    rawFiles.Add("output0_t*.root");
    const unsigned filesPerPass = std::getenv("ANA_FILES_PER_PASS") ? std::max(1, std::atoi(std::getenv("ANA_FILES_PER_PASS"))) : 8;
    std::vector<std::string> rawNames;
    for (const TObject* rawFile : *rawFiles.GetListOfFiles()) rawNames.push_back(rawFile->GetTitle());
    if (rawNames.empty()) {Error("MisalignAngles", "no output0_t*.root (run in a run folder)"); return;}
    const unsigned nShards = NThreads();
    const auto isCharged = [](int pdg){
        const int a = pdg < 0 ? -pdg : pdg;
        if (a >= 1000000000) return (a / 10000) % 1000 > 0;
        const TParticlePDG* p = TDatabasePDG::Instance()->GetParticle(pdg);
        return p == nullptr || p->Charge() != 0.;
    };
    TDatabasePDG::Instance()->GetParticle(2212);

    for (size_t first = 0; first < rawNames.size(); first += filesPerPass) {
        std::thread prefetch;
        if (first + filesPerPass < rawNames.size()) prefetch = std::thread(PrefetchFiles, std::cref(rawNames), first + filesPerPass, std::min(rawNames.size(), first + 2 * (size_t)filesPerPass));
        TChain group("TrackerHitsAll");
        for (size_t i = first; i < std::min(rawNames.size(), first + filesPerPass); i++) group.Add(rawNames[i].c_str());
        ROOT::RDataFrame df(group);
        std::vector<std::vector<std::vector<HitPt>>> buckets(df.GetNSlots(), std::vector<std::vector<HitPt>>(nShards));
        // the hit selection of ReconAngleAll: entry rows (boundaryType 0) of a charged particle, on a plane (zD != 0) entered through the front face (z <= zD); typed lambdas, no JIT
        const long evLimit = maxEvents;
        df.Filter([isCharged, evLimit](int ev, int boundaryType, int pdg){return (evLimit <= 0 || ev < evLimit) && boundaryType == 0 && isCharged(pdg);}, {"fEvent", "boundaryType", "pdg"})
          .ForeachSlot([&](unsigned slot, int ev, double z, double xD, double yD, double zD){
              if (ev < 0 || zD == 0.0 || z > zD) return;
              buckets[slot][(unsigned)ev % nShards].push_back({ev, z, xD, yD, zD});
          }, {"fEvent", "fZ", "fDx", "fDy", "fDz"});

        std::vector<Acc> shardAcc(nShards);
        std::vector<TH1D> shardHT(nShards, hdT), shardHP(nShards, hdP);
        std::vector<double> shardZero(nShards, 0.0), shardMaxD(nShards, 0.0);
        std::vector<long long> shardTracks(nShards, 0), shardEvents(nShards, 0);
        ROOT::TThreadExecutor pool;
        pool.Foreach([&](unsigned shard){
            std::vector<HitPt> pts;
            for (auto& sb : buckets) {pts.insert(pts.end(), sb[shard].begin(), sb[shard].end()); sb[shard].clear(); sb[shard].shrink_to_fit();}
            std::stable_sort(pts.begin(), pts.end(), [](const HitPt& a, const HitPt& b){return a.ev < b.ev;});
            Acc& acc = shardAcc[shard]; acc.init((std::size_t)nSeed * nBinsTot);

            auto outFile = merger.GetFile();
            TTree* tree = new TTree("Misalign", "tracker misalignment, dTheta and dPhi per track and seed, no cuts");
            int fEvent = 0, trackNo = 0, seed = 0;
            float thetaDeg = 0, phiDeg = 0, dThetaDeg = 0, dPhiDeg = 0;
            tree->Branch("fEvent", &fEvent); tree->Branch("trackNo", &trackNo); tree->Branch("seed", &seed);
            tree->Branch("thetaDeg", &thetaDeg); tree->Branch("phiDeg", &phiDeg);
            tree->Branch("dThetaDeg", &dThetaDeg); tree->Branch("dPhiDeg", &dPhiDeg);

            MTrack t, tm;
            std::vector<int> tPlane;
            for (std::size_t i = 0, j; i < pts.size(); i = j) {
                for (j = i + 1; j < pts.size() && pts[j].ev == pts[i].ev; j++) {}
                const int ev = pts[i].ev;
                shardEvents[shard]++;
                std::vector<double> hx, hy, hz;
                for (std::size_t p = i; p < j; p++) {hx.push_back(pts[p].xD); hy.push_back(pts[p].yD); hz.push_back(pts[p].zD);}
                std::vector<long> evPlanes;
                for (double zz : hz) evPlanes.push_back(std::lround(zz * 1000.0));
                std::sort(evPlanes.begin(), evPlanes.end()); evPlanes.erase(std::unique(evPlanes.begin(), evPlanes.end()), evPlanes.end());
                if (evPlanes.size() < 2) continue;
                std::vector<char> taken(hx.size(), 0);
                for (int trackNo_ = 0; ; trackNo_++) { // the loop of ReconAngleAll: trackNo counts every track the finder makes, also one that is dropped
                    std::vector<double> rx, ry, rz; std::vector<std::size_t> hitOf;
                    for (std::size_t k = 0; k < hx.size(); k++) if (!taken[k]) {rx.push_back(hx[k]); ry.push_back(hy[k]); rz.push_back(hz[k]); hitOf.push_back(k);}
                    const std::vector<std::size_t> found = SeedExtend(rx, ry, rz, evPlanes, hitSigmaMm, trackerSkip);
                    if (found.empty()) break;
                    std::vector<std::size_t> best;
                    for (const std::size_t f : found) {taken[hitOf[f]] = 1; best.push_back(hitOf[f]);}
                    if (best.size() < 2) continue;
                    t.xD.clear(); t.yD.clear(); t.zD.clear(); t.rank.clear(); tPlane.clear();
                    for (const std::size_t c : best) {
                        t.xD.push_back(hx[c]); t.yD.push_back(hy[c]); t.zD.push_back(hz[c]);
                        t.rank.push_back((int)(std::lower_bound(evPlanes.begin(), evPlanes.end(), std::lround(hz[c] * 1000.0)) - evPlanes.begin()));
                        tPlane.push_back(planeOf(hz[c]));
                    }
                    double th0, ph0;
                    if (!BlockAngles(t, th0, ph0)) continue;
                    shardTracks[shard]++;
                    const double thDeg = th0 * 180.0 / M_PI, phDeg = ph0 * 180.0 / M_PI;
                    const std::size_t b = binOf(thDeg);
                    tm = t;
                    // self check: the same refit with the offset scaled by 0 must give the nominal angles exactly
                    {
                        for (std::size_t q = 0; q < t.size(); q++) {tm.xD[q] = t.xD[q] + 0.0; tm.yD[q] = t.yD[q] + 0.0; tm.zD[q] = t.zD[q] + 0.0;}
                        double th1, ph1;
                        if (BlockAngles(tm, th1, ph1)) shardZero[shard] = std::max(shardZero[shard], std::max(std::fabs(th1 - th0), std::fabs(ph1 - ph0)));
                        else shardZero[shard] = INFINITY;
                    }
                    for (int s = 1; s <= nSeed; s++) {
                        const std::vector<double>& o = off[s];
                        for (std::size_t q = 0; q < t.size(); q++) {
                            const int k = tPlane[q];
                            tm.xD[q] = t.xD[q] + (k >= 0 ? o[3 * k] : 0.0);
                            tm.yD[q] = t.yD[q] + (k >= 0 ? o[3 * k + 1] : 0.0);
                            tm.zD[q] = t.zD[q] + (k >= 0 ? o[3 * k + 2] : 0.0);
                        }
                        double th1, ph1;
                        if (!BlockAngles(tm, th1, ph1)) continue;
                        const double dT = (th1 - th0) * 180.0 / M_PI, dP = WrapDeg((ph1 - ph0) * 180.0 / M_PI);
                        fEvent = ev; trackNo = trackNo_; seed = s;
                        thetaDeg = (float)thDeg; phiDeg = (float)phDeg; dThetaDeg = (float)dT; dPhiDeg = (float)dP;
                        tree->Fill();
                        const std::size_t base = (std::size_t)(s - 1) * nBinsTot;
                        acc.add(base, dT, dP); acc.add(base + b, dT, dP);
                        shardHT[shard].Fill(dT); shardHP[shard].Fill(dP);
                        shardMaxD[shard] = std::max(shardMaxD[shard], std::max(std::fabs(dT), std::fabs(dP)));
                    }
                }
            }
            outFile->Write();
        }, ROOT::TSeqU(nShards));
        if (prefetch.joinable()) prefetch.join();
        for (unsigned s = 0; s < nShards; s++) {
            total.merge(shardAcc[s]); hdT.Add(&shardHT[s]); hdP.Add(&shardHP[s]);
            maxZeroDiff = std::max(maxZeroDiff, shardZero[s]); maxAbsD = std::max(maxAbsD, shardMaxD[s]);
            nTracks += shardTracks[s]; nEventsSeen += shardEvents[s];
        }
        printf(">>> MisalignAngles files %zu-%zu done, %lld tracks so far\n", first, std::min(rawNames.size(), first + filesPerPass) - 1, nTracks);
    }

    // ---- statistics per bin: pooled over seeds, and the spread of the per-seed values across seeds (the error)
    struct Stat {double n = 0, meanT = 0, rmsT = 0, meanP = 0, rmsP = 0, eMeanT = 0, eRmsT = 0, eMeanP = 0, eRmsP = 0;};
    std::vector<Stat> st(nBinsTot);
    for (std::size_t b = 0; b < nBinsTot; b++) {
        double N = 0, sT = 0, qT = 0, sP = 0, qP = 0;
        std::vector<double> rT, mT, rP, mP;
        for (int s = 0; s < nSeed; s++) {
            const std::size_t i = (std::size_t)s * nBinsTot + b;
            const double n = total.n[i];
            N += n; sT += total.sT[i]; qT += total.qT[i]; sP += total.sP[i]; qP += total.qP[i];
            if (n > 0) {rT.push_back(std::sqrt(total.qT[i] / n)); mT.push_back(total.sT[i] / n); rP.push_back(std::sqrt(total.qP[i] / n)); mP.push_back(total.sP[i] / n);}
        }
        auto sd = [](const std::vector<double>& v){
            if (v.size() < 2) return 0.0;
            double m = 0; for (double x : v) m += x; m /= v.size();
            double q = 0; for (double x : v) q += (x - m) * (x - m);
            return std::sqrt(q / (v.size() - 1));
        };
        Stat& r = st[b];
        r.n = nSeed > 0 ? N / nSeed : 0;
        if (N > 0) {r.meanT = sT / N; r.rmsT = std::sqrt(qT / N); r.meanP = sP / N; r.rmsP = std::sqrt(qP / N);}
        r.eMeanT = sd(mT); r.eRmsT = sd(rT); r.eMeanP = sd(mP); r.eRmsP = sd(rP);
    }

    // ---- self check
    const bool zeroOk = nTracks > 0 && (maxZeroDiff == 0.0) && (offsetMm != 0.0 || maxAbsD == 0.0);
    printf("SELFCHECK offset 0 refit: max |d angle| = %g rad, run max |dTheta|,|dPhi| = %g deg (offsetMm %g): %s\n", maxZeroDiff, maxAbsD, offsetMm, zeroOk ? "PASS" : "FAIL");
    printf(">>> MisalignAngles no cuts, offset %g mm, %d seeds, %lld tracks (%lld events): RMS dTheta = %.5g +- %.2g deg, RMS dPhi = %.5g +- %.2g deg (mean %.3g, %.3g)\n",
           offsetMm, nSeed, nTracks, nEventsSeen, st[0].rmsT, st[0].eRmsT, st[0].rmsP, st[0].eRmsP, st[0].meanT, st[0].meanP);

    // ---- csv
    gSystem->mkdir("plots/11_errorBudget", kTRUE);
    {
        FILE* f = std::fopen("plots/11_errorBudget/misalignment.csv", "w");
        if (!f) {Error("MisalignAngles", "cannot write plots/11_errorBudget/misalignment.csv"); return;}
        std::fprintf(f, "item,quantity,value,error,note\n");
        auto row = [&](const std::string& item, const char* q, double v, double e, const std::string& note){std::fprintf(f, "%s,%s,%.8g,%.8g,%s\n", item.c_str(), q, v, e, note.c_str());};
        for (std::size_t b = 0; b < nBinsTot; b++) {
            std::string item, note;
            char buf[96];
            if (b == 0) {item = "all"; note = "no cuts, all tracks";}
            else {std::snprintf(buf, sizeof buf, "theta_%g-%g", edges[b - 1], edges[b]); item = buf; std::snprintf(buf, sizeof buf, "no cuts, nominal theta bin %g-%g deg", edges[b - 1], edges[b]); note = buf;}
            const Stat& r = st[b];
            row(item, "rms_dTheta_deg", r.rmsT, r.eRmsT, note + "; error = sd of the per-seed RMS across seeds");
            row(item, "mean_dTheta_deg", r.meanT, r.eMeanT, note + "; error = sd of the per-seed mean across seeds");
            row(item, "rms_dPhi_deg", r.rmsP, r.eRmsP, note + "; error = sd of the per-seed RMS across seeds");
            row(item, "mean_dPhi_deg", r.meanP, r.eMeanP, note + "; error = sd of the per-seed mean across seeds");
            row(item, "n_tracks", r.n, 0, note + "; tracks per seed");
        }
        row("run", "offsetMm", offsetMm, 0, "length of the random offset vector of each tracker plane");
        row("run", "nSeed", nSeed, 0, "random misalignments");
        row("run", "n_events", (double)nEventsSeen, 0, "events with tracker hits read (maxEvents 0 = all)");
        std::fclose(f);
    }

    // ---- pdf
    gStyle->SetOptStat(1110);
    TCanvas c("cMis", "misalignment", 1200, 900);
    c.Divide(2, 2);
    char title[256];
    c.cd(1); gPad->SetLogy();
    std::snprintf(title, sizeof title, "d#theta, no cuts, %g mm offset, %d seeds;#theta_{mis} - #theta_{nom} (deg);tracks x seeds", offsetMm, nSeed);
    hdT.SetTitle(title); hdT.Draw("hist");
    c.cd(2); gPad->SetLogy();
    std::snprintf(title, sizeof title, "d#phi, no cuts, %g mm offset, %d seeds;#phi_{mis} - #phi_{nom} (deg);tracks x seeds", offsetMm, nSeed);
    hdP.SetTitle(title); hdP.Draw("hist");
    TGraphErrors gT, gP;
    for (std::size_t b = 1; b < nBinsTot; b++) {
        if (st[b].n <= 0) continue;
        const double cx = 0.5 * (edges[b - 1] + edges[b]), ex = 0.5 * (edges[b] - edges[b - 1]);
        const int a = gT.GetN();
        gT.SetPoint(a, cx, st[b].rmsT); gT.SetPointError(a, ex, st[b].eRmsT);
        gP.SetPoint(a, cx, st[b].rmsP); gP.SetPointError(a, ex, st[b].eRmsP);
    }
    c.cd(3);
    std::snprintf(title, sizeof title, "RMS d#theta vs #theta, no cuts, %g mm offset;#theta_{nom} (deg);RMS d#theta (deg)", offsetMm);
    gT.SetTitle(title); gT.SetMarkerStyle(20); gT.Draw("AP");
    c.cd(4);
    std::snprintf(title, sizeof title, "RMS d#phi vs #theta, no cuts, %g mm offset;#theta_{nom} (deg);RMS d#phi (deg)", offsetMm);
    gP.SetTitle(title); gP.SetMarkerStyle(20); gP.Draw("AP");
    c.SaveAs("plots/11_errorBudget/misalignment.pdf");
    printf(">>> MisalignAngles wrote cuts/misalign_tracks.root (Misalign), plots/11_errorBudget/misalignment.csv and .pdf\n");
}
