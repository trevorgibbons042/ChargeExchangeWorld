#pragma once
#include <TH1D.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TRandom3.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

// Tracker misalignment, run inside ReconAngleAll.cpp (the track finding and the block fit are shared with it).
//
// For seed s = 1..nSeed, every tracker plane k (the plane of StackZ(settings).planeZ nearest to the hit) gets one offset vector, offsetMm times an isotropic random unit vector
// (TRandom3 seeded from s and k, so a rerun gives the same numbers). The sim is the truth and sits at the nominal planes; the reconstruction believes plane k is at nominal + d_k, so d_k is ADDED to
// the block position of every hit on that plane (xD += dx, yD += dy, zD += dz) and the track is refitted with the same weighted block LineFit. The hit set and trackNo of a track are the nominal ones.
// The sign of the offset does not matter for the RMS, since the random vector is isotropic.
//
// ReconAngleAll writes cuts/misalign_tracks.root, tree Misalign, one row per track and seed, key (fEvent, trackNo) = the key of AnglesRaw (cuts/cut_angles_all.root) plus seed;
//   thetaDeg, phiDeg: the nominal block fit direction (degrees, phi in [0, 360)); dThetaDeg = theta(misaligned) - theta(nominal), dPhiDeg = phi(misaligned) - phi(nominal) wrapped to [-180, 180].
// WriteSummary then writes plots/11_errorBudget/misalignment.csv (item,quantity,value,error,note) and misalignment.pdf. No cut is applied.
//
// On with ANA_MISALIGN_NSEED=<n> (default 0 = off), offset ANA_MISALIGN_MM=<mm> (default 1.0).
// Functions only, no namespace-scope globals with initializers (they break the ACLiC load, see CLAUDE.md).

namespace misalign {

// ANA_MISALIGN_ZSCALE (default 1.0) multiplies the z component of every plane offset: 1 = isotropic 3D offset, 0 = xy only offsets (the random draws are the same, only dz is scaled).
// Branches dThetaNDeg, dPhiNDeg of the Misalign tree: the same shift in the est neutron frame (RelToDir, as thetaRelND, phiRelND of AnglesRaw), NaN when the track has no est neutron (no block hit).
struct Config {int nSeed; double offsetMm; double zScale;};
static Config ReadConfig(){
    Config c{0, 1.0, 1.0};
    if (std::getenv("ANA_MISALIGN_NSEED")) c.nSeed = std::max(0, std::atoi(std::getenv("ANA_MISALIGN_NSEED")));
    if (std::getenv("ANA_MISALIGN_MM")) c.offsetMm = std::atof(std::getenv("ANA_MISALIGN_MM"));
    if (std::getenv("ANA_MISALIGN_ZSCALE")) c.zScale = std::atof(std::getenv("ANA_MISALIGN_ZSCALE"));
    return c;
}

// one offset vector (mm) per seed (index 1..nSeed) and plane, 3 numbers each; the z number is multiplied by zScale.
// salt (default 0 = the tracker planes) changes the draws: the carbon blocks use their own salt, so a block offset is not the offset of the plane with the same index. The same offsetMm and zScale apply to the blocks.
static std::vector<std::vector<double>> MakeOffsets(int nSeed, double offsetMm, std::size_t nPl, double zScale = 1.0, unsigned salt = 0){
    std::vector<std::vector<double>> off(nSeed + 1, std::vector<double>(3 * nPl, 0.0));
    for (int s = 1; s <= nSeed; s++) for (std::size_t k = 0; k < nPl; k++) {
        TRandom3 rng(7919u * (unsigned)s + 104729u * (unsigned)(k + 1) + 12345u + salt);
        const double c = 2.0 * rng.Rndm() - 1.0, ph = 2.0 * M_PI * rng.Rndm(), sn = std::sqrt(std::max(0.0, 1.0 - c * c));
        off[s][3 * k] = offsetMm * sn * std::cos(ph); off[s][3 * k + 1] = offsetMm * sn * std::sin(ph); off[s][3 * k + 2] = offsetMm * c * zScale;
    }
    return off;
}

// the plane of a z (mm): the nearest planeZ within 1 mm, else -1
static int PlaneOf(const std::vector<double>& planeZ, double z){
    const auto it = std::lower_bound(planeZ.begin(), planeZ.end(), z);
    std::size_t k = it - planeZ.begin();
    if (k > 0 && (k == planeZ.size() || z - planeZ[k - 1] < planeZ[k] - z)) k--;
    return (k < planeZ.size() && std::fabs(planeZ[k] - z) < 1.0) ? (int)k : -1;
}

static double WrapDeg(double d){while (d > 180.0) d -= 360.0; while (d < -180.0) d += 360.0; return d;}

// theta bins (deg) of the nominal block fit direction; bin 0 of the accumulators is every track
static const std::vector<double>& ThetaEdges(){static const std::vector<double> e = {0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 12, 90}; return e;}
static std::size_t BinOf(double thDeg){
    const std::vector<double>& edges = ThetaEdges();
    const std::size_t nBins = edges.size() - 1;
    const std::size_t b = std::upper_bound(edges.begin(), edges.end(), thDeg) - edges.begin();
    return (std::size_t)std::min(std::max<long>((long)b, 1), (long)nBins);
}
static std::size_t NBinsTot(){return ThetaEdges().size();}

// per seed and bin (index (seed - 1) * NBinsTot() + b) the count and the sums of dTheta and dPhi (deg) and their squares
struct Acc {
    std::vector<double> n, sT, qT, sP, qP;
    void init(std::size_t size){n.assign(size, 0.0); sT = qT = sP = qP = n;}
    void add(std::size_t i, double dT, double dP){n[i] += 1; sT[i] += dT; qT[i] += dT * dT; sP[i] += dP; qP[i] += dP * dP;}
    void merge(const Acc& o){for (std::size_t i = 0; i < n.size(); i++) {n[i] += o.n[i]; sT[i] += o.sT[i]; qT[i] += o.qT[i]; sP[i] += o.sP[i]; qP[i] += o.qP[i];}}
};

// what one shard collects over a group of raw files, merged into one of the run after the group
struct Totals {
    Acc acc; TH1D hdT, hdP;
    double maxZeroDiff = 0.0; // the largest |d| of the self check: the same refit with the offset 0 against the nominal fit
    double maxAbsD = 0.0;     // the largest |dTheta|, |dPhi| of the run (for the offsetMm = 0 check)
    long long nTracks = 0, nEvents = 0;
    long long nRowsFilled = 0, nRowsBadFit = 0; // Misalign rows written: with a finite refit, and with a refit that failed (dTheta, dPhi NaN, the row is still written so the (fEvent, trackNo, seed) join is complete)
    Totals(int nSeed) : hdT("hdT", "", 400, -0.5, 0.5), hdP("hdP", "", 360, -180, 180) {
        acc.init((std::size_t)nSeed * NBinsTot());
        hdT.SetDirectory(nullptr); hdP.SetDirectory(nullptr);
    }
    void merge(const Totals& o){
        acc.merge(o.acc); hdT.Add(&o.hdT); hdP.Add(&o.hdP);
        maxZeroDiff = std::max(maxZeroDiff, o.maxZeroDiff); maxAbsD = std::max(maxAbsD, o.maxAbsD);
        nTracks += o.nTracks; nEvents += o.nEvents; nRowsFilled += o.nRowsFilled; nRowsBadFit += o.nRowsBadFit;
    }
};

// statistics per bin (pooled over seeds, the error is the spread of the per-seed values across seeds), self check, csv and pdf
static void WriteSummary(Totals& tot, int nSeed, double offsetMm){
    const std::vector<double>& edges = ThetaEdges();
    const std::size_t nBinsTot = NBinsTot();
    struct Stat {double n = 0, meanT = 0, rmsT = 0, meanP = 0, rmsP = 0, eMeanT = 0, eRmsT = 0, eMeanP = 0, eRmsP = 0;};
    std::vector<Stat> st(nBinsTot);
    for (std::size_t b = 0; b < nBinsTot; b++) {
        double N = 0, sT = 0, qT = 0, sP = 0, qP = 0;
        std::vector<double> rT, mT, rP, mP;
        for (int s = 0; s < nSeed; s++) {
            const std::size_t i = (std::size_t)s * nBinsTot + b;
            const double n = tot.acc.n[i];
            N += n; sT += tot.acc.sT[i]; qT += tot.acc.qT[i]; sP += tot.acc.sP[i]; qP += tot.acc.qP[i];
            if (n > 0) {rT.push_back(std::sqrt(tot.acc.qT[i] / n)); mT.push_back(tot.acc.sT[i] / n); rP.push_back(std::sqrt(tot.acc.qP[i] / n)); mP.push_back(tot.acc.sP[i] / n);}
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

    // self check: the refit with the offset scaled by 0 must give the nominal angles exactly
    const bool zeroOk = tot.nTracks > 0 && (tot.maxZeroDiff == 0.0) && (offsetMm != 0.0 || tot.maxAbsD == 0.0);
    printf("SELFCHECK offset 0 refit: max |d angle| = %g rad, run max |dTheta|,|dPhi| = %g deg (offsetMm %g): %s\n", tot.maxZeroDiff, tot.maxAbsD, offsetMm, zeroOk ? "PASS" : "FAIL");
    printf(">>> Misalign rows: %lld finite, %lld with a failed refit (NaN shifts, written so the join is complete), expected %lld = tracks x seeds\n", tot.nRowsFilled, tot.nRowsBadFit, tot.nTracks * (long long)nSeed);
    { // round 4 B7: the join is complete only when every track x seed row was written once; a mismatch is printed loudly (the Misalign tree is written fresh per run, so a duplicate can only come from a double count here)
        const long long nExp = tot.nTracks * (long long)nSeed, nGot = tot.nRowsFilled + tot.nRowsBadFit;
        printf(">>> Misalign join check: written %lld, expected %lld: %s (badFit branch = 1 marks the %lld failed refits)\n", nGot, nExp, nGot == nExp ? "PASS" : "FAIL, join overfilled or rows missing", tot.nRowsBadFit);
    }
    printf(">>> Misalign no cuts, offset %g mm, %d seeds, %lld tracks (%lld events): RMS dTheta = %.5g +- %.2g deg, RMS dPhi = %.5g +- %.2g deg (mean %.3g, %.3g)\n",
           offsetMm, nSeed, tot.nTracks, tot.nEvents, st[0].rmsT, st[0].eRmsT, st[0].rmsP, st[0].eRmsP, st[0].meanT, st[0].meanP);
    // linearity: the small angle shift scales with the offset, so rms dTheta / offsetMm must be the same at 0.05, 0.2 and 1.0 mm (compare these lines of the runs; ANA_MISALIGN_ZSCALE gives the z share)
    if (offsetMm > 0.0) printf(">>> Misalign linearity: offset %g mm, rms dTheta / offset = %.5g deg/mm, rms dPhi / offset = %.5g deg/mm (%d seeds; compare runs at 0.05, 0.2, 1.0 mm)\n",
                               offsetMm, st[0].rmsT / offsetMm, st[0].rmsP / offsetMm, nSeed);

    gSystem->mkdir("plots/11_errorBudget", kTRUE);
    {
        FILE* f = std::fopen("plots/11_errorBudget/misalignment.csv", "w");
        if (!f) {Error("Misalign", "cannot write plots/11_errorBudget/misalignment.csv"); return;}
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
        row("run", "n_events", (double)tot.nEvents, 0, "events with tracker hits read");
        std::fclose(f);
    }

    gStyle->SetOptStat(1110);
    TCanvas c("cMis", "misalignment", 1200, 900);
    c.Divide(2, 2);
    char title[256];
    c.cd(1); gPad->SetLogy();
    std::snprintf(title, sizeof title, "d#theta, no cuts, %g mm offset, %d seeds;#theta_{mis} - #theta_{nom} (deg);tracks x seeds", offsetMm, nSeed);
    tot.hdT.SetTitle(title); tot.hdT.Draw("hist");
    c.cd(2); gPad->SetLogy();
    std::snprintf(title, sizeof title, "d#phi, no cuts, %g mm offset, %d seeds;#phi_{mis} - #phi_{nom} (deg);tracks x seeds", offsetMm, nSeed);
    tot.hdP.SetTitle(title); tot.hdP.Draw("hist");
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
    printf(">>> Misalign wrote cuts/misalign_tracks.root (Misalign), plots/11_errorBudget/misalignment.csv and .pdf\n");
}

} // namespace misalign
