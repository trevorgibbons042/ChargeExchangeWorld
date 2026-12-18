#include <TFile.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TArrow.h>
#include <TLatex.h>
#include <TProfile.h>
#include <TTree.h>
#include <TSystem.h>
#include <TRandom3.h>
#include <TString.h>

#include <algorithm>
#include <atomic>
#include <numeric>
#include <cmath>
#include <fstream>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "FitCore.h"
#include "PhiErrFits.h"
#include "CutFiles.h"

// P error budget of one run: the statistical, systematic, bias and dilution items of /Users/trevorg04/Desktop/P_fit_error_sources.md that one sim run can give, written to
// plots/11_errorBudget/: P_result.csv (item,quantity,value,error,note, one row per number: P = P_fit +- sigma_stat +- delta_syst, sigma_*, delta_*, D_*, closure) and P_table.md, the same as a tree. The summary text is printed to the terminal only.
// The sample is the total recon fit of F9_PlotReconNew.cpp's 8_megaCutTube (every recon track after the KE 90%, theta 0 to 1 degree, no other hit on the track's own planes, at least 3 planes and tube radius at most kMegaTubeMax (FitCore.h) cuts, the block phi fit in the est neutron frame),
// so P_fit and errFit here equal pAll and errAll of plots/6_ReconNew_1/8_megaCutTube/scan_stats.csv. The variations (cuts, fit range) are refits of the same rows.
// Items that need another sim or another ReconAngleAll run (efficiency, P = 0, seed road, plane weights, kTubeSigmas, H/C target mix) are written as "not computed".
namespace {
constexpr double kRad = 180.0 / M_PI;
// Every row of AnglesRaw sits in memory (rows): 1.7e9 rows at 8 blocks and 0.8 m with 2 extra trackers per block, so the row is 64 bytes, not 136 (a 0.8 m 8 block run at 50 GeV ran out of the 250 GB of a node).
// Floats (relative 6e-8, far below the 1e-5 rad of the fits; the cuts compare zdcKEAllD and tubeRadius to a level that no row sits on) and small counts, the same as NewRow in F9_PlotReconNew.cpp.
struct Row {float thMin, thMax, phHalf, th2Min, th2Max, ph2Half, thetaRelND, phiRelND, zdcKEAllD, phiRelN, thetaRelN, tubeRadius = NAN; int eventID; int16_t trackNo, nTrackerHits, nRecoEv; int8_t evClass, nPlanesUsed, nPlanesHit, nSharedPlanes = 0;}; // tubeRadius: mm, the 2 sigma fit error of the block line at the block centre; nSharedPlanes: ReconAngleAll.cpp column, stays 0 when AnglesRaw has none (haveShared false)
static_assert(sizeof(Row) <= 64, "Row grew: 1.7e9 rows of it must fit in the memory of a node");
struct Cuts {double ke = 0.90, thLo = 0.0, thHi = 1.0, phiTrim = 0.0; bool even = false;}; // even: the even planes cut, not in the megaCut (F9)
 // ke: fraction of the beam KE, phiTrim: degrees cut off both ends of the phi fit range
struct Sel {double ph, thDeg, a, a1lo, a1hi, a2lo, a2hi, h1, h2, phN, thN, thHalf; bool r1, r2; int cls; long ceIdx; const Row* rw;}; // rw: the AnglesRaw row (fEvent, trackNo, theta ranges); ph: est neutron phi (deg), cls: evClass, ceIdx: row of the CE truth of the event (-1 none)
struct Result {PFit uf; AMean a; PhiRange q1, q2; size_t n = 0;};
struct MeanErr {double mean = 0, sd = 0, sem = 0, n = 0;};
MeanErr Stats(const std::vector<double>& v){
    MeanErr m; m.n = (double)v.size();
    if (v.empty()) return m;
    for (double x : v) m.mean += x;
    m.mean /= m.n;
    if (v.size() > 1){double s = 0; for (double x : v) s += (x - m.mean) * (x - m.mean); m.sd = std::sqrt(s / (m.n - 1)); m.sem = m.sd / std::sqrt(m.n);}
    return m;
}
double Dof(bool has, double h){return !has || h <= 1e-9 ? 1.0 : (h < M_PI ? std::sin(h) / h : 0.0);} // sin(h)/h of PhiRange::Add
// np CE cross section parameters A, alpha, g0, g1, c0, c1: the values of G4ChargeExchangeNP.cc (Lyubovitsky, Barton et al. 1976) and the default errors of Ddelta_CEXS
constexpr double kCEXSNom[6] = {1828.5, 0.20096, 0.03129, -0.0084418, 7.6817, -0.5507};
constexpr double kCEXSErr[6] = {27.73083269, 0.006177454, 0.354852944, 0.129440399, 2.640354537, 0.804150501};
constexpr bool kCEXSVary[6] = {true, true, false, false, false, true}; // g0, g1, c0 errors blow the cross section up to x0.46 to x2.68, so they stay at their nominal value
// the cross section of GetCrossSection without the Z factor (it cancels in a ratio), s in GeV^2, s0 = 10 GeV^2
double CEXSShape(const double* p, double s){
    const double sS0 = s / 10.0, lg = std::log(sS0);
    const double G = std::max(0.0, 1 + p[2] + p[3] * lg), C = std::max(1e-16, 1 + p[4] + p[5] * lg);
    return p[0] * std::pow(sS0, 2 * p[1] - 2) * (1 + G) / C;
}
}

void PErrorBudget(){
    TTree* t = OpenCut("cuts/cut_angles_all.root", "AnglesRaw"); // with the Events tree as a friend: the event columns by name
    if (!t){Error("PErrorBudget", "no cuts/cut_angles_all.root (run ReconAngleAll.cpp)"); return;}
    if (!EventsTree()){Error("PErrorBudget", "no cuts/cut_events.root (rerun ReconAngleAll.cpp)"); return;}
    ROOT::EnableImplicitMT(NThreads());
    // one pass that fills each Row by its entry number (no column vectors next to rows, and the rows in the order of AnglesRaw)
    std::vector<Row> rows((size_t)t->GetEntries());
    std::vector<std::string> rowCols = {"thetaRelNDMin", "thetaRelNDMax", "phiRelNDHalf", "thetaRelNDBMin", "thetaRelNDBMax", "phiRelNDBHalf", "thetaRelND", "phiRelND", "zdcKEAllD", "fEvent", "evClass", "nPlanesUsed", "nPlanesHitEv", "nTrackerHitsEv", "nRecoEv", "phiRelN", "thetaRelN", "trackNo"};
    rowCols.push_back("tubeRadius");
    if (!t->GetBranch("nSharedPlanes")){Error("PErrorBudget", "no nSharedPlanes column in AnglesRaw (the own plane rule of the megaCut needs it, rerun ReconAngleAll.cpp)"); return;}
    rowCols.push_back("nSharedPlanes");
    ForEachRowMT(t, rowCols, "", [&](ULong64_t entry, const ROOT::RVecD& v){
        size_t k = 0;
        Row& x = rows[(size_t)entry];
        x.thMin = v[k++] * kRad; x.thMax = v[k++] * kRad; x.phHalf = v[k++]; x.th2Min = v[k++] * kRad; x.th2Max = v[k++] * kRad; x.ph2Half = v[k++];
        x.thetaRelND = v[k++]; x.phiRelND = v[k++]; x.zdcKEAllD = v[k++];
        x.eventID = (int)v[k++]; x.evClass = (int)v[k++]; x.nPlanesUsed = (int)v[k++]; x.nPlanesHit = (int)v[k++]; x.nTrackerHits = (int)v[k++]; x.nRecoEv = (int)v[k++]; x.phiRelN = v[k++]; x.thetaRelN = v[k++]; x.trackNo = (int)v[k++]; x.tubeRadius = v[k++]; x.nSharedPlanes = (int)v[k++]; // nRecoEv: the fits (rows) of the event, from the Events tree
    });
    const auto settings = ReadSettings();
    const double apScale = settings.at("APScale"), beamKE = settings.at("BeamKE"), pTrue = settings.at("PPValue");
    const int maxPlanes = MaxTrackerHits();

    // the true CE of each event (ChargeExchange_values, the carbon CE rows): true phi and theta in the true neutron frame (deg), LastAP, LastT (model t), LastTheta (lab theta)
    TTree* ceT = OpenCut("cuts/cut_CE.root", "ChargeExchange_values");
    gROOT->cd();
    if (!ceT){Error("PErrorBudget", "no cuts/cut_CE.root"); return;}
    const auto ce = Columns(ceT, {"fEvent", "CEPhiNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "CEThetaNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "LastAP", "LastT", "LastTheta", "fZ", "CENDirX", "CENDirY", "CENDirZ", "fX", "fY", "TrackID"});
    std::map<long long, size_t> byEvent;
    for (size_t i = 0; i < ce[0].size(); i++) byEvent.emplace((long long)ce[0][i], i);

    // select() runs 8 times (the baseline and 7 variations). The rows that pass the loosest cut set of those (KE 85%, theta to 1.2 degree, 3+ planes, no other hit on the track's own planes, phi untrimmed, no tube cut) are listed once in the order of rows,
    // so each call scans that list and not every row. Keep it at least as loose as every Cuts used below.
    EventCut looseCut; looseCut.ke = 0.85 * beamKE; looseCut.theta = true; looseCut.thHi = 1.2;
    std::vector<const Row*> loose;
    for (const Row& x : rows){
        if (x.evClass < 0 || x.evClass > 2 || x.nPlanesUsed < 3 || x.nSharedPlanes != 0) continue;
        if (!PassEventCut(looseCut, x.zdcKEAllD, x.nPlanesUsed, x.nRecoEv, x.thetaRelND * kRad, x.nPlanesHit, x.nTrackerHits)) continue;
        loose.push_back(&x);
    }
    // the rows of a cut set (F9_PlotReconNew.cpp passes + inFit): every recon track, evClass 0 to 2
    const auto select = [&](const Cuts& c){
        std::vector<Sel> s;
        EventCut ec; ec.ke = c.ke * beamKE; ec.even = c.even; ec.maxPlanes = maxPlanes; ec.theta = true; ec.thLo = c.thLo; ec.thHi = c.thHi; ec.cleanTrack = true; ec.tubeMax = kMegaTubeMax; ec.minPlanes = MegaTubeMinPlanes(settings);
        for (const Row* xp : loose){
            const Row& x = *xp;
            if (x.evClass < 0 || x.evClass > 2) continue;
            const double th = x.thetaRelND * kRad;
            if (!PassEventCut(ec, x.zdcKEAllD, x.nPlanesUsed, x.nRecoEv, th, x.nPlanesHit, x.nTrackerHits, x.nSharedPlanes, x.tubeRadius)) continue; // F9 megaCut: no 2 plane tracks, no other hit on the track's own planes, tube radius at most the level
            const double ph = x.phiRelND * kRad;
            if (!(ph > kBlockPhiLo + c.phiTrim && ph < kBlockPhiHi - c.phiTrim)) continue;
            if (!BlockPhiKept(ph)) continue; // the same rule as F9 and FitCore.h: exactly 0 and 360 are left out, 180 is kept (round 3 dropped it too, undone on the user's request)
            Sel q;
            const AEffIn e = AEffInOf(th, x.thMin, x.thMax, x.th2Min, x.th2Max, apScale);
            q.ph = ph; q.thDeg = th; q.a = e.a; q.r1 = e.r1; q.r2 = e.r2; q.a1lo = e.a1lo; q.a1hi = e.a1hi; q.a2lo = e.a2lo; q.a2hi = e.a2hi;
            q.h1 = x.phHalf; q.h2 = x.ph2Half; q.phN = x.phiRelN * kRad; q.thN = x.thetaRelN * kRad; q.thHalf = 0.5 * (x.thMax - x.thMin); q.cls = x.evClass; q.rw = &x;
            const auto it = byEvent.find((long long)x.eventID);
            q.ceIdx = it == byEvent.end() ? -1 : (long)it->second;
            s.push_back(q);
        }
        return s;
    };
    // the signed A_eff bias of the recon theta: CE recon rows, A at the recon theta minus A at the true CE theta (F9 smearBias), with the error of that mean
    const auto smearCE = [&](const std::vector<Sel>& s){
        std::vector<double> d;
        for (const Sel& q : s) if (q.cls == 0 && q.ceIdx >= 0) d.push_back(q.a - AEffOfTheta(ce[2][q.ceIdx], apScale));
        return Stats(d);
    };
    // round 2 (review/round2/fix_1.md, B3 B5 B11 A1): the ONE smear and the ONE D_actual of the budget are A weighted means over the CE rows (evClass 0, clsMax 0): class 1 and 2 rows are not the CE proton, so their mismatch is the contamination that 1 / f0 already removes (clsMax 2 gives every row with a CE truth row, used for the per class info rows), mean = sum(w x) / sum(w) with w = A of the row,
    // sem of that ratio from the per row terms w (x - mean). cosine false: x = A(recon theta) - A(true CE theta); true: x = cos(est n phi - true n phi) of the rows with an est n phi range. The CE rows only numbers (smearCE, mCos) stay as rows.
    const auto wMean = [&](const std::vector<Sel>& s, bool cosine, int clsMax = 0){ // clsMax 0: CE rows (evClass 0) only, the bias values of the budget; 2: every class (the per class info rows)
        std::vector<double> xs, ws;
        double sw = 0, swx = 0;
        for (const Sel& q : s){
            if (q.ceIdx < 0 || q.cls > clsMax || (cosine && !q.r1)) continue;
            const double x = cosine ? std::cos((q.ph - ce[1][q.ceIdx]) / kRad) : q.a - AEffOfTheta(ce[2][q.ceIdx], apScale);
            xs.push_back(x); ws.push_back(q.a); sw += q.a; swx += q.a * x;
        }
        MeanErr m; m.n = (double)xs.size();
        if (xs.empty() || sw == 0) return m;
        m.mean = swx / sw;
        if (xs.size() > 1){
            double z2 = 0;
            for (size_t i = 0; i < xs.size(); i++){const double z = ws[i] * (xs[i] - m.mean); z2 += z * z;}
            m.sem = std::sqrt(z2 * m.n / (m.n - 1.0)) / std::fabs(sw); m.sd = m.sem * std::sqrt(m.n);
        }
        return m;
    };
    const auto smearOf = [&](const std::vector<Sel>& s){return wMean(s, false);}; // used by the baseline, the cut variations and the misalignment fits: one definition
    const auto fit = [&](const std::vector<Sel>& s, int maxCls, double smear, double trim){
        Result r;
        std::vector<double> ph;
        for (const Sel& q : s){
            if (q.cls > maxCls) continue;
            ph.push_back(q.ph); r.a.Add(q.a, q.a1lo, q.a1hi, q.a2lo, q.a2hi);
            if (q.r1) r.q1.Add(q.h1);
            if (q.r2) r.q2.Add(q.h2);
        }
        r.a.smearBias = smear; r.n = ph.size();
        if (ph.size() >= 10) r.uf = UnbinnedP(ph, r.a, kBlockPhiLo + trim, kBlockPhiHi - trim, nullptr, true, &r.q1, &r.q2);
        return r;
    };

    // ---------- baseline: the 8_megaCutTube total recon fit ----------
    const Cuts base{};
    const std::vector<Sel> s0 = select(base);
    const MeanErr sm0 = smearOf(s0); // all rows A weighted: the one smear of the budget (round 2)
    const MeanErr smCE = smearCE(s0); // the CE recon rows only value, rows of P_result.csv and the CE worked examples of A_table.md
    const Result B = fit(s0, 2, sm0.mean, 0.0);
    const PFit& u = B.uf;
    if (!u.ok){Error("PErrorBudget", "baseline fit failed, %zu rows", B.n); return;}
    const double P = u.p, A = B.a.Mean(), N = (double)B.n;

    const std::string dir = "plots/11_errorBudget";
    gSystem->mkdir(dir.c_str(), true);
    const auto fmt = [](const char* f, auto... a){return std::string(Form(f, a...));}; // every argument is a double
    // P_result.csv: item,quantity,value,error,note, one row per number of the budget (commas in a note become semicolons, error empty when none)
    std::string csvRows;
    const auto csvRow = [&](const std::string& item, const std::string& q, double v, double e, std::string note){
        std::replace(note.begin(), note.end(), ',', ';');
        csvRows += item + "," + q + "," + std::string(Form("%.6g", v)) + "," + (std::isnan(e) ? std::string() : std::string(Form("%.6g", e))) + "," + note + "\n";
    };
    const auto row = [&](const std::string& item, const std::string& q, double v, const std::string& note = ""){csvRow(item, q, v, NAN, note);};
    const auto rowE = [&](const std::string& item, const std::string& q, double v, double e, const std::string& note = ""){csvRow(item, q, v, e, note);};
    const auto rowNote = [&](const std::string& item, std::string note){std::replace(note.begin(), note.end(), ',', ';'); csvRows += item + ",status,,," + note + "\n";};

    // ---------- statistical ----------
    const double sigFit = u.errFit;
    // bootstrap of the fit rows
    const int nBoot = 200;
    std::vector<double> bp;
    {
        // the 200 resamples are independent (each has its own seed, 20260101 + b) and UnbinnedP(..., parallel = false) is serial, so they run on all the threads; the results come back in b order
        std::vector<unsigned> ids(nBoot);
        std::iota(ids.begin(), ids.end(), 0u);
        ROOT::TThreadExecutor ex(NThreads());
        const auto boots = ex.Map([&](unsigned b){
            TRandom3 rng(20260101 + b);
            const size_t np = s0.size();
            std::vector<double> ph(np);
            AMean a; PhiRange q1, q2;
            for (size_t i = 0; i < np; i++){
                const Sel& q = s0[(size_t)(rng.Rndm() * np)];
                ph[i] = q.ph; a.Add(q.a, q.a1lo, q.a1hi, q.a2lo, q.a2hi);
                if (q.r1) q1.Add(q.h1);
                if (q.r2) q2.Add(q.h2);
            }
            a.smearBias = sm0.mean;
            return UnbinnedP(ph, a, kBlockPhiLo, kBlockPhiHi, nullptr, false, &q1, &q2);
        }, ids);
        for (const PFit& v : boots) if (v.ok) bp.push_back(v.p);
    }
    const MeanErr bs = Stats(bp);
    // purity
    double nCls[3] = {0, 0, 0};
    for (const Sel& q : s0) for (int k = q.cls; k < 3; k++) nCls[k]++;
    const double f0 = nCls[0] / nCls[2], f1 = nCls[1] / nCls[2];

    // ---------- systematic ----------
    // round 2 B2: errARange2 (the block grid theta range) is in PFit.errA and in F9's pSyst (FitCore.h), so it is in delta_syst here too, in quadrature with dRange
    const double dModel = u.errAModel, dBeam = u.errABeam, dRange = u.errARange, dRange2 = u.errARange2;
    // t mismatch: CE rows of the fit sample, A_eff of the analysis (transverse t at the true CE theta) against the model AP of the CE (LastAP)
    std::vector<double> aCode, aModel, tModel, tCode;
    for (const Sel& q : s0) if (q.cls == 0 && q.ceIdx >= 0){
        const double thN = ce[2][q.ceIdx];
        aCode.push_back(AEffOfTheta(thN, apScale)); aModel.push_back(ce[3][q.ceIdx]);
        tModel.push_back(ce[4][q.ceIdx]); tCode.push_back(TFromAngle(kBeamMomentum, thN / kRad));
    }
    const MeanErr mAC = Stats(aCode), mAM = Stats(aModel), mTM = Stats(tModel), mTC = Stats(tCode);
    const double rT = mAC.mean != 0 ? mAM.mean / mAC.mean : 1.0; // P_code = P_true * A_model / A_code
    const double dTmis = std::fabs(P) * std::fabs(rT - 1.0);
    // the error on that ratio from the per-track difference A_model,i - A_analysis,i (the two means use the same tracks, so their separate errors overstate it): ratio - 1 = mean(d) / mean(A_analysis)
    std::vector<double> aDiff;
    for (size_t i = 0; i < aCode.size(); i++) aDiff.push_back(aModel[i] - aCode[i]);
    const MeanErr mD = Stats(aDiff);
    const double sigRatio = mAC.mean != 0 ? mD.sem / std::fabs(mAC.mean) : 0.0;
    // the same with t from the block theta in the est neutron frame (what the fit really uses) against the model AP of the CE: this holds the t definition and the theta smear together
    std::vector<double> aBlk;
    for (const Sel& q : s0) if (q.cls == 0 && q.ceIdx >= 0) aBlk.push_back(q.a);
    const MeanErr mAB = Stats(aBlk);
    const double rTB = mAB.mean != 0 ? mAM.mean / mAB.mean : 1.0;
    // cut and fit range variations: refit the same rows with one setting changed. sd = sqrt(|err_var^2 - err_base^2|) is the statistical size of the shift (nested samples); delta = the largest sqrt(max(0, shift^2 - sd^2)), the shift beyond statistics
    struct Var {const char* label; Cuts c;};
    const auto variation = [&](const char* name, const char* what, std::vector<Var> vars){
        double dMax = 0;
        rowE(name, "base P", P, u.err); row(name, "base N", N);
        for (const Var& v : vars){
            const std::vector<Sel> sv = select(v.c);
            const Result r = fit(sv, 2, smearOf(sv).mean, v.c.phiTrim);
            const double dP = r.uf.p - P, sd = std::sqrt(std::fabs(r.uf.err * r.uf.err - u.err * u.err));
            const double sig = std::sqrt(std::max(0.0, dP * dP - sd * sd)); // the part of the shift beyond its statistical size
            if (r.uf.ok) dMax = std::max(dMax, sig);
            row(name, std::string(v.label) + " N", (double)r.n); rowE(name, std::string(v.label) + " P", r.uf.p, r.uf.err); row(name, std::string(v.label) + " P - P_base", dP);
            row(name, std::string(v.label) + " statistical size of the shift", sd); row(name, std::string(v.label) + " shift beyond statistics", sig);
        }
        row(name, "value on P", dMax, "largest shift beyond statistics");
        return dMax;
    };
    Cuts c;
    c = base; c.ke = 0.85; Cuts ke85 = c; c = base; c.ke = 0.95; Cuts ke95 = c;
    const double dKE = variation("delta_KEcut", "KE cut 85% and 95% of the beam KE instead of 90%", {{"KE 85%", ke85}, {"KE 95%", ke95}});
    c = base; c.thHi = 0.8; Cuts th08 = c; c = base; c.thHi = 1.2; Cuts th12 = c;
    const double dTh = variation("delta_theta_cut", "theta cut 0 to 0.8 and 0 to 1.2 degree instead of 0 to 1", {{"theta 0 to 0.8", th08}, {"theta 0 to 1.2", th12}});
    c = base; c.even = true; Cuts noEven = c;
    const double dPl = variation("delta_planes_cut", "even planes cut added", {{"even planes cut", noEven}});
    c = base; c.phiTrim = 1.0; Cuts trim1 = c;
    const double dFr = variation("delta_fit_range", "phi fit range 1 to 359 degree instead of 0 to 360", {{"phi 1 to 359", trim1}});
    const char* notComputed[][2] = {
        {"delta_efficiency", "tracker efficiency 0.95 needs another sim (/detector/trackerEfficiency 0.95) and the same analysis"},
        {"delta_false_asym", "the false asymmetry needs a P = 0 sim and +0.7 and -0.7 sims (half sum = false asymmetry, half difference = P)"},
        {"delta_seed_road", "the 5 mrad scatter road (kSeedScatterRad, SeedExtend.h) needs ReconAngleAll.cpp rerun with the road changed"},
        {"delta_plane_weights", "the plane weights 1, 1, 0.5, 0.25 need ReconAngleAll.cpp rerun with other weights"},
        {"delta_kTubeSigmas", "kTubeSigmas = 2 (tube holds 92% of the CE vertices) needs ReconAngleAll.cpp rerun with 1 and 3"},
        {"delta_target_HC", "the CH2 target (CE on H with t slope 14.5 and on C with 76) needs a sim with the target material split or a CE target column"}};
    for (const auto& nc : notComputed) rowNote(nc[0], std::string("not computed: ") + nc[1]);

    // ---------- bias and dilution ----------
    const double Dblk = B.q2.D();
    std::vector<double> d2v;
    for (const Sel& q : s0) d2v.push_back(Dof(q.r2, q.h2));
    const MeanErr d2 = Stats(d2v);
    std::vector<double> d1v;
    for (const Sel& q : s0) d1v.push_back(Dof(q.r1, q.h1));
    const MeanErr d1 = Stats(d1v);
    // actual dilution: CE recon rows, est neutron phi against the true neutron frame phi of the CE
    std::vector<double> cosD;
    for (const Sel& q : s0) if (q.cls == 0 && q.ceIdx >= 0 && q.r1) cosD.push_back(std::cos((q.ph - ce[1][q.ceIdx]) / kRad));
    const MeanErr mCos = Stats(cosD);
    // review/round1/C_referee.md finding 11: D_actual and smearBias on all rows of the P sample (every evClass 0 to 2 that has a CE truth row), A weighted: sum(A_i D_i) / sum(A_i). The CE only numbers above stay as rows.
    // round 2: the same two numbers now come from wMean (above), with their errors; the loop here only counts the rows
    double nAllTruth = 0;
    for (const Sel& q : s0) if (q.ceIdx >= 0) nAllTruth++;
    const MeanErr dAll = wMean(s0, true);
    const double smearAll = sm0.mean, DactAll = dAll.n > 0 ? dAll.mean : mCos.mean;
    // per evClass (0 CE, 1 CE + CE mix, 2 other): rows of a class 1 or 2 are not the CE proton of the event, so their smear and D_actual measure a track mismatch (review/round2/B_systematics.md finding 6, A finding 9). Rows only, the budget keeps the all rows value.
    MeanErr smCls[3], dCls[3];
    for (int k = 0; k < 3; k++){std::vector<Sel> sk; for (const Sel& q : s0) if (q.cls == k) sk.push_back(q); smCls[k] = wMean(sk, false, 2); dCls[k] = wMean(sk, true, 2);}

    // ---------- totals, in the structure of the error list: P fit uncertainty (sigma_P, delta_P), Dilution (D), Bias ----------
    // Dtrack: the true tracks (2+ tracker hits) that sit in a pure reconstructed track over all true tracks with 2+ tracker hits, no cuts (the tally columns of the Events tree, ReconAngleAll.cpp, made from the sim output)
    // Dtrack is the CE child protons only (nPureTrueCE of nTrueTracksCE); the all particle ratio (nPureTrue of nTrueTr) is only in the D_track rows of P_result.csv
    double nPureTrue = 0, nTrueTr = 0, nPureTrueCE = 0, nTrueTrCE = 0;
    { // the sums of the tally columns of the Events tree (ReconAngleAll.cpp), no cuts
        const auto tally = ColumnsUnordered(EventsTree(), {"nPureTrueEv", "nTrueEv", "nPureCEEv", "nTrueCEEv"});
        for (size_t i = 0; i < tally[0].size(); i++){nPureTrue += tally[0][i]; nTrueTr += tally[1][i]; nPureTrueCE += tally[2][i]; nTrueTrCE += tally[3][i];}
    }
    const bool haveTrk = nTrueTrCE > 0;
    const double Dtrk = haveTrk ? nPureTrueCE / nTrueTrCE : 0.0, sigTrk = haveTrk ? std::sqrt(Dtrk * (1 - Dtrk) / nTrueTrCE) : 0.0; // binomial error
    // sigma_phi: statistics of the actual phi dilution. delta_phi: the est n frame phi dilution really present, counted once here (D_actual) and not again as Ddelta_nphi
    const double Dact = mCos.mean;
    const double sigPhi1 = d1.mean != 0 ? std::fabs(P) * d1.sem / std::fabs(d1.mean) : 0.0; // std(D_range)/sqrt(N) of the est n frame phi range, the same way
    const double sigPhi = d2.mean != 0 ? std::fabs(P) * d2.sem / std::fabs(d2.mean) : 0.0; // std(D_block)/sqrt(N) over the fit tracks, like sigma_theta
    // delta_phi: half the P span of the est n frame phi range, every fit track's phi moved by -h and by +h (h = phiRelNDHalf), refit, like delta_theta is half the A_eff span of the theta range
    const auto phiShift = [&](double sgn){
        std::vector<double> ph;
        for (const Sel& q : s0) ph.push_back(q.ph + (q.r1 ? sgn * q.h1 * kRad : 0.0));
        return UnbinnedP(ph, B.a, kBlockPhiLo, kBlockPhiHi, nullptr, false, &B.q1, &B.q2);
    };
    const PFit pPhiLo = phiShift(-1.0), pPhiHi = phiShift(+1.0);
    const double dPhiSpan = pPhiLo.ok && pPhiHi.ok ? std::fabs(pPhiHi.p - pPhiLo.p) / 2 : 0.0; // the rigid +-h shift is near zero by construction (review/round1/C_referee.md finding 3), kept as a row
    // delta_phi: the P difference between the est n frame phi dilution the fit model assumes (d1.mean, the range model) and the one measured on the CE rows (Dact = mean cos(est phi - true phi))
    // round 3: the headline uses the all rows D_actual (DactAll, the one P_all_fixed corrects); the CE only value stays as a row (dPhiCE)
    // dPhi, dPhiCE: the phi dilution bias still in P. P already has the applied range dilution u.dil divided out, the dilution really there is D_actual, so the shift left is P (u.dil / D_actual - 1). A bias: shown in the bias rows, not in delta_syst.
    const double dPhi = DactAll > 0 ? std::fabs(P * (u.dil / DactAll - 1.0)) : 0.0;
    const double dPhiCE = Dact > 0 ? std::fabs(P * (u.dil / Dact - 1.0)) : 0.0;
    // delta_phi of the block grid phi range (D_block): the same with the block phi half-width h2 of every track that has one, half the P span
    const auto phiShiftBlock = [&](double sgn){
        std::vector<double> ph;
        for (const Sel& q : s0) ph.push_back(q.ph + (q.r2 ? sgn * q.h2 * kRad : 0.0));
        return UnbinnedP(ph, B.a, kBlockPhiLo, kBlockPhiHi, nullptr, false, &B.q1, &B.q2);
    };
    const PFit pPhiBLo = phiShiftBlock(-1.0), pPhiBHi = phiShiftBlock(+1.0);
    const double dPhiBlkShift = pPhiBLo.ok && pPhiBHi.ok ? std::fabs(pPhiBHi.p - pPhiBLo.p) / 2 : 0.0; // the rigid +-h2 shift: near zero by construction (review/round2/C_referee.md B4), a row only
    // round 2 B4: delta_phi of the block grid is the spread of D_block over the fit tracks, |P| std(D_block) / D_block (an unmodelled per track dilution of that size moves P by this much), not the rigid shift
    const double dPhiBlk = d2.mean != 0 ? std::fabs(P) * d2.sd / std::fabs(d2.mean) : 0.0; // round 3: equals sigPhi * sqrt(N), so it is not an uncertainty; information only, not in delta_phi or delta_syst
    const double dPhiTot = dPhi; // delta_phi (syst): the est n frame phi range; round 3: the block grid term (dPhiBlk) is left out, it is information only
    // delta_theta of the block theta - true theta smear: the P shift of the signed A_eff smear bias (smearBias), A / (A - smearBias)
    const double dSmear = std::fabs(P * (A / (A - sm0.mean) - 1.0));
    // round 2 B5: a bias applied in the value is not also an error. The smear is a bias: applied or not, only the error of its correction (sem of the smear) is in delta_syst; the full shift (dSmear) is in the bias rows.
    // P_all_fixed corrects smear and D_actual, so it uses dSmearErr and dPhiCorrErr (the errors of the corrections) and drops the shifts (dSmear, dPhi, dPhiBlk) from its syst.
    const double dSmearErr = std::fabs(A - sm0.mean) > 0 ? std::fabs(P) * sm0.sem / std::fabs(A - sm0.mean) : 0.0;
    const double dSmearUse = dSmearErr; // a bias is never an error: only the error of its correction (the model dependence is not computed yet)
    const double dPhiCorrErr = DactAll != 0 ? std::fabs(P) * dAll.sem / std::fabs(DactAll) : 0.0;
    // the chi2 fit of P in phi bins with the phi and theta error of every track (ChiSqP, FitCore.h), beside the unbinned fit: A and the est neutron phi and theta range of each fit track
    ChiFit chi;
    {
        std::vector<double> cPh, cA, cLo, cHi, cH;
        for (const Sel& q : s0){cPh.push_back(q.ph); cA.push_back(q.a); cLo.push_back(q.r1 ? q.a1lo : q.a); cHi.push_back(q.r1 ? q.a1hi : q.a); cH.push_back(q.r1 ? q.h1 : 0.0);}
        chi = ChiSqP(cPh, cA, cLo, cHi, cH, 36, kBlockPhiLo, kBlockPhiHi);
    }
    const double sigTheta = u.errAStat;
    // sigma_stat = errFit (+) sigma_phi (+) sigma_theta. delta_syst = delta_phi, delta_theta, the AP model and beam terms. The AP spread, t mismatch, cut variations and R stay in their own rows of P_result.csv, not in the sums.
    const double sigStat = sigFit; // errFit alone: sigma_phi and sigma_AP are exact per-track values, not random errors (information rows); the bootstrap sd is the cross-check
    // ---------- delta_align: tracker misalignment (cuts/misalign_tracks.root, written by ReconAngleAll.cpp with ANA_MISALIGN_NSEED set, Misalign.h) ----------
    // For each seed the block theta and phi of every selected track move by dThetaDeg and dPhiDeg (misaligned minus nominal block fit, joined on fEvent and trackNo; a track with no row is not shifted),
    // A_eff is recomputed per track (AEffInOf, theta ranges as in the nominal row) and P is refit like phiShift. delta_align = sample sd of P over the seeds; theta only and phi only the same with one shift.
    // The deltas are the lab frame block fit differences, added to the est n frame theta and phi of the fit (small angle approximation). The mean shift of P is a note and not in the error.
    // round 2 B1: the shifts used are the est neutron frame ones (dThetaNDeg, dPhiNDeg of the Misalign tree; NaN, a track with no est neutron, is kept unshifted and counted); the same numbers with the lab frame shifts (dThetaDeg, dPhiDeg, the old definition) stay as the *Lab rows
    struct Align {bool ok = false; int nSeed = 0; size_t nJoin = 0; double rmsTh = 0, rmsPh = 0, d = 0, dErr = 0, dTh = 0, dPh = 0, pShift = 0, pShiftTh = 0, pShiftPh = 0, aSd = 0;
                  bool haveN = false; size_t nFinN = 0, nDup = 0, nBad = 0, nDupMis = 0; double rmsThN = 0, rmsPhN = 0, dThErr = 0, dPhErr = 0, dLab = 0, dLabErr = 0, dThLab = 0, dPhLab = 0, pShiftLab = 0, pShiftThLab = 0, pShiftPhLab = 0;};
    Align al;
    {
        const char* fMis = "cuts/misalign_tracks.root";
        TFile* fm = gSystem->AccessPathName(fMis) ? nullptr : TFile::Open(fMis);
        TTree* tm = fm ? static_cast<TTree*>(fm->Get("Misalign")) : nullptr;
        gROOT->cd();
        if (!tm || tm->GetEntries() < 1) printf(">>> PErrorBudget: no usable %s (tree Misalign), delta_align skipped\n", fMis);
        else {
            const int nSeed = (int)tm->GetMaximum("seed");
            const size_t nSel = s0.size();
            // 1 seed gives one realisation of the plane offsets: delta_align is then |P shift| with no spread (errors empty), 2 or more give the sd over the seeds
            if (nSeed < 1 || nSel == 0) printf(">>> PErrorBudget: %s has %d seed(s), delta_align needs 1 or more, skipped\n", fMis, nSeed);
            else {
                // join: selected rows sorted by key fEvent * 4096 + trackNo, each Misalign row is found by binary search (read only, so safe on all threads) and writes its own slot [seed][selected index]
                std::vector<std::pair<long long, unsigned>> keys;
                keys.reserve(nSel);
                for (size_t i = 0; i < nSel; i++) keys.emplace_back((long long)s0[i].rw->eventID * 4096 + s0[i].rw->trackNo, (unsigned)i);
                std::sort(keys.begin(), keys.end());
                // round 2 B1 B8: the est neutron frame shifts are read when the tree has them; a missing or NaN one stays 0 (unshifted) and is counted, as are keys that occur twice in the selection
                const bool haveN = tm->GetBranch("dThetaNDeg") && tm->GetBranch("dPhiNDeg");
                if (!haveN) printf(">>> PErrorBudget: %s has no dThetaNDeg / dPhiNDeg (older ReconAngleAll.cpp), delta_align uses the lab frame shifts\n", fMis);
                std::vector<std::vector<float>> dTh((size_t)nSeed, std::vector<float>(nSel, 0.f)), dPh((size_t)nSeed, std::vector<float>(nSel, 0.f)), dThN((size_t)nSeed, std::vector<float>(nSel, 0.f)), dPhN((size_t)nSeed, std::vector<float>(nSel, 0.f));
                std::atomic<size_t> nJoin(0), nFinN(0), nBad(0), nDupMis(0);
                // round 4 B7: one flag per (seed, selected index) slot, so a second Misalign row with the same key and seed (a rerun that appended) is counted and not written over the first
                std::unique_ptr<std::atomic<unsigned char>[]> seen(new std::atomic<unsigned char>[(size_t)nSeed * nSel]);
                for (size_t i = 0; i < (size_t)nSeed * nSel; i++) seen[i].store(0);
                std::vector<std::string> cols = {"fEvent", "trackNo", "seed", "dThetaDeg", "dPhiDeg"};
                if (haveN){cols.push_back("dThetaNDeg"); cols.push_back("dPhiNDeg");}
                ForEachRowMT(tm, cols, "", [&](ULong64_t, const ROOT::RVecD& v){
                    const long long key = (long long)v[0] * 4096 + (long long)v[1];
                    const auto it = std::lower_bound(keys.begin(), keys.end(), std::make_pair(key, 0u));
                    if (it == keys.end() || it->first != key) return;
                    const int sd = (int)v[2];
                    if (sd < 1 || sd > nSeed) return;
                    // round 4 B7: a failed refit is written as a row with NaN shifts (ReconAngleAll.cpp nRowsBadFit): counted apart from the finite rows and skipped, the track stays unshifted
                    if (!std::isfinite(v[3]) || !std::isfinite(v[4])){nBad++; return;}
                    if (seen[(size_t)(sd - 1) * nSel + it->second].exchange(1) != 0){nDupMis++; return;}
                    if (std::isfinite(v[3])) dTh[(size_t)sd - 1][it->second] = (float)v[3];
                    if (std::isfinite(v[4])) dPh[(size_t)sd - 1][it->second] = (float)v[4];
                    if (haveN){
                        if (std::isfinite(v[5])) dThN[(size_t)sd - 1][it->second] = (float)v[5];
                        if (std::isfinite(v[6])) dPhN[(size_t)sd - 1][it->second] = (float)v[6];
                        if (std::isfinite(v[5]) && std::isfinite(v[6])) nFinN++;
                    }
                    nJoin++;
                });
                if (!haveN){dThN = dTh; dPhN = dPh;}
                al.nJoin = nJoin.load(); al.nSeed = nSeed; al.haveN = haveN; al.nFinN = haveN ? nFinN.load() : al.nJoin;
                for (size_t i = 1; i < keys.size(); i++) if (keys[i].first == keys[i - 1].first) al.nDup++;
                al.nBad = nBad.load(); al.nDupMis = nDupMis.load();
                // round 4 B7: nJoin is now the finite rows only. The finite count must equal the expected tracks x seeds (a failed refit adds to nBad, a missing row to neither); any mismatch or duplicate Misalign key is printed
                if (al.nJoin != nSel * (size_t)nSeed) printf(">>> PErrorBudget WARNING delta_align: %zu finite Misalign rows joined against %zu expected (selected tracks x seeds), %zu failed refits (NaN rows), %zu missing; those tracks are unshifted (%.2f%%)\n", al.nJoin, nSel * (size_t)nSeed, al.nBad, nSel * (size_t)nSeed - std::min(nSel * (size_t)nSeed, al.nJoin + al.nBad), 100.0 * (1.0 - (double)al.nJoin / (double)(nSel * (size_t)nSeed)));
                if (al.nDupMis > 0) printf(">>> PErrorBudget WARNING delta_align: %zu Misalign rows repeat a (fEvent, trackNo, seed) key already read (a rerun that appended to cuts/misalign_tracks.root?), the first one is kept\n", al.nDupMis);
                if (haveN && al.nFinN < al.nJoin) printf(">>> PErrorBudget: %zu of %zu joined rows have a NaN est n frame shift (no est neutron), unshifted (%.2f%%)\n", al.nJoin - al.nFinN, al.nJoin, 100.0 * (1.0 - (double)al.nFinN / (double)al.nJoin));
                if (al.nDup > 0) printf(">>> PErrorBudget WARNING delta_align: %zu selected tracks share a key (fEvent * 4096 + trackNo) with another, only the first one is read\n", al.nDup);
                { // RMS of dTheta and dPhi over every row of the tree (no selection); the est n frame ones over the rows where both are finite
                    ROOT::RDataFrame dfAll(*tm);
                    auto df = dfAll.Filter("std::isfinite(dThetaDeg) && std::isfinite(dPhiDeg)"); // failed refits are NaN rows (round 4), one of them must not make the rms NaN
                    auto cnt = df.Count();
                    auto sTh = df.Define("d2th", "double(dThetaDeg) * dThetaDeg").Sum<double>("d2th");
                    auto sPh = df.Define("d2ph", "double(dPhiDeg) * dPhiDeg").Sum<double>("d2ph");
                    const double nAll = (double)*cnt;
                    al.rmsTh = nAll > 0 ? std::sqrt(*sTh / nAll) : 0.0; al.rmsPh = nAll > 0 ? std::sqrt(*sPh / nAll) : 0.0;
                    if (haveN){
                        auto dfN = df.Filter("std::isfinite(dThetaNDeg) && std::isfinite(dPhiNDeg)");
                        auto cntN = dfN.Count();
                        auto sThN = dfN.Define("d2thn", "double(dThetaNDeg) * dThetaNDeg").Sum<double>("d2thn");
                        auto sPhN = dfN.Define("d2phn", "double(dPhiNDeg) * dPhiNDeg").Sum<double>("d2phn");
                        const double nN = (double)*cntN;
                        al.rmsThN = nN > 0 ? std::sqrt(*sThN / nN) : 0.0; al.rmsPhN = nN > 0 ? std::sqrt(*sPhN / nN) : 0.0;
                    }
                }
                // mode 0 theta and phi, 1 theta only, 2 phi only; one task per (mode, seed), each a serial unbinned fit
                // round 2 B1: group g = 0 to 2 the est n frame shifts (delta_align), g = 3 to 5 the same modes with the lab frame shifts (old definition, rows only)
                const auto shiftFit = [&](int mode, int sd, bool lab){
                    const std::vector<std::vector<float>>& sT = lab ? dTh : dThN;
                    const std::vector<std::vector<float>>& sP = lab ? dPh : dPhN;
                    std::vector<double> ph; ph.reserve(nSel);
                    AMean a;
                    for (size_t i = 0; i < nSel; i++){
                        const Sel& q = s0[i];
                        const double dth = mode != 2 ? (double)sT[(size_t)sd][i] : 0.0, dph = mode != 1 ? (double)sP[(size_t)sd][i] : 0.0;
                        const double x = q.ph + dph;
                        ph.push_back(x - 360.0 * std::floor(x / 360.0));
                        if (dth == 0.0) a.Add(q.a, q.a1lo, q.a1hi, q.a2lo, q.a2hi);
                        else {const AEffIn e = AEffInOf(std::fabs(q.thDeg + dth), q.rw->thMin, q.rw->thMax, q.rw->th2Min, q.rw->th2Max, apScale); a.Add(e.a, e.a1lo, e.a1hi, e.a2lo, e.a2hi);}
                    }
                    a.smearBias = sm0.mean;
                    const PFit f = UnbinnedP(ph, a, kBlockPhiLo, kBlockPhiHi, nullptr, false, &B.q1, &B.q2);
                    return std::make_pair(f.ok ? f.p : (double)NAN, a.Mean());
                };
                std::vector<unsigned> ids((size_t)6 * nSeed);
                std::iota(ids.begin(), ids.end(), 0u);
                ROOT::TThreadExecutor exA(NThreads());
                const auto res = exA.Map([&](unsigned id){const int g = (int)(id / nSeed); return shiftFit(g % 3, (int)(id % nSeed), g >= 3);}, ids);
                MeanErr mP[6], mA[6];
                for (int m = 0; m < 6; m++){
                    std::vector<double> pv, av;
                    for (int sd = 0; sd < nSeed; sd++){const auto& r = res[(size_t)m * nSeed + sd]; if (std::isfinite(r.first)){pv.push_back(r.first); av.push_back(r.second);}}
                    mP[m] = Stats(pv); mA[m] = Stats(av);
                }
                { // per seed check: P with the phi shift only and the mean cos(phi) change it makes (a coherent shift of the small theta tracks fakes a cos phi asymmetry, which the fit reads as P)
                    for (int sd = 0; sd < nSeed; sd++){
                        double sc = 0, sc0 = 0;
                        for (size_t i = 0; i < nSel; i++){
                            const double x = s0[i].ph, y = x + (double)dPhN[(size_t)sd][i];
                            sc += std::cos(y * M_PI / 180.0); sc0 += std::cos(x * M_PI / 180.0);
                        }
                        printf(">>> delta_align seed %2d: P phi only %+.4f, P theta only %+.4f, mean cos(phi) change %+.5f\n", sd + 1, res[(size_t)2 * nSeed + sd].first, res[(size_t)nSeed + sd].first, (sc - sc0) / (double)nSel);
                    }
                }
                al.ok = mP[0].n >= 1;
                al.pShift = mP[0].mean - P; al.pShiftTh = mP[1].mean - P; al.pShiftPh = mP[2].mean - P;
                al.pShiftLab = mP[3].mean - P; al.pShiftThLab = mP[4].mean - P; al.pShiftPhLab = mP[5].mean - P;
                // rms about the nominal P, sqrt(sd^2 + shift^2), the same quantity for one or many seeds (review/round1/C_referee.md finding 6). round 2 B7: the squared mean shift has the noise sd^2 / n taken out,
                // and the error of d follows from d^2 = sd^2 + shift^2 (sd of sd and error of the mean in quadrature): sqrt(2 sd^4 / (n - 1) + 4 shift^2 sd^2 / n) / (2 d). One seed: the size of the P shift, no error.
                const auto rmsOf = [](const MeanErr& m, double shift, double& err){
                    err = 0.0;
                    if (m.n < 2) return std::fabs(shift);
                    const double d = std::sqrt(m.sd * m.sd + std::max(0.0, shift * shift - m.sd * m.sd / m.n));
                    if (d > 0) err = std::sqrt(2.0 * std::pow(m.sd, 4) / (m.n - 1.0) + 4.0 * shift * shift * m.sd * m.sd / m.n) / (2.0 * d);
                    return d;
                };
                double eLoc = 0;
                al.d = rmsOf(mP[0], al.pShift, al.dErr); al.dTh = rmsOf(mP[1], al.pShiftTh, al.dThErr); al.dPh = rmsOf(mP[2], al.pShiftPh, al.dPhErr);
                al.dLab = rmsOf(mP[3], al.pShiftLab, al.dLabErr); al.dThLab = rmsOf(mP[4], al.pShiftThLab, eLoc); al.dPhLab = rmsOf(mP[5], al.pShiftPhLab, eLoc);
                al.aSd = mP[0].n < 2 ? 0.0 : mA[0].sd;
                printf(">>> delta_align (est n frame shifts%s): %d seeds, %zu of %zu selected tracks x seeds joined, rms dTheta %.5f deg, rms dPhi %.5f deg; rms of P about nominal: both %.5f, theta only %.5f, phi only %.5f; mean P shift %+.5f (theta %+.5f, phi %+.5f)\n",
                       haveN ? "" : ", NOT available, lab frame used", nSeed, al.nJoin, nSel * (size_t)nSeed, haveN ? al.rmsThN : al.rmsTh, haveN ? al.rmsPhN : al.rmsPh, al.d, al.dTh, al.dPh, al.pShift, al.pShiftTh, al.pShiftPh);
                // round 4 B6: error of the rms (sd of sd) printed, and a note when few seeds make it large (relative error of an sd over n seeds is about 1 / sqrt(2 (n - 1))). It stays out of the quadrature sum (a convention).
                // P scaling: the theta part of delta_align is a shift of A_eff and scales with P; the phi part (a false cos phi) is additive and does not, so the ratio to P is only information
                printf(">>> delta_align = %.5f +- %.5f (sd of sd over %d seeds%s), %.1f%% of P = %.4f%s\n", al.d, al.dErr, nSeed, nSeed < 5 ? ", FEW SEEDS, error is large" : "", std::fabs(P) > 0.05 ? 100.0 * al.d / std::fabs(P) : 0.0, P, std::fabs(P) > 0.05 ? "" : " (|P| < 0.05, ratio not meaningful)");
                printf(">>> delta_align lab frame shifts (old definition): rms dTheta %.5f deg, rms dPhi %.5f deg; rms of P about nominal: both %.5f, theta only %.5f, phi only %.5f; mean P shift %+.5f\n", al.rmsTh, al.rmsPh, al.dLab, al.dThLab, al.dPhLab, al.pShiftLab);
            }
        }
        if (fm){fm->Close(); delete fm;}
        gROOT->cd();
    }
    // delta_cuts (review/round1/C_referee.md finding 10): the cut and fit range shifts beyond statistics measured above, in quadrature (each is already the largest shift beyond statistics of its variation)
    // delta_cuts (dCuts) is measured and printed but is NOT in delta_syst: the KE and planes shifts are purity changes of the sample, not uncertainties (user decision, round 3).
    const double dCuts = std::sqrt(dKE * dKE + dTh * dTh + dPl * dPl + dFr * dFr);
    std::vector<std::pair<std::string, double>> deltas = {{"delta_phi error of the D_actual correction (sem of D_actual; the phi bias itself is in the bias rows)", dPhiCorrErr}, {"delta_theta est n frame theta range", dRange}, {"delta_theta block grid theta range (errARange2)", dRange2}, {"delta_theta error of the smear correction (sem of smearBias; the bias itself is in the bias rows)", dSmearUse}, {"delta_model A, k", dModel}, {"delta_beam beam mean momentum uncertainty (the mean p known to +-sigma_p)", dBeam}};
    double dSq0 = 0;
    for (const auto& d : deltas) dSq0 += d.second * d.second;
    const double dSystBefore = std::sqrt(dSq0); // without delta_align
    if (al.ok) deltas.push_back({"delta_align tracker misalignment", al.d});
    double dSq = 0;
    for (const auto& d : deltas) dSq += d.second * d.second;
    const double dSyst = std::sqrt(dSq), sigTot = std::sqrt(sigStat * sigStat + dSq);
    const double pull = sigTot > 0 ? (P - pTrue) / sigTot : 0.0;
    // round 2 B5: the syst of P_all_fixed. Its factor corrects D_actual and the smear, so the shifts of those biases (delta_phi n frame, delta_phi block, delta_theta smear) leave it and the errors of the two corrections (sem of D_actual, sem of the smear) enter.
    const double dSystFix = std::sqrt(dSq); // dSq already holds the errors of the two corrections (dPhiCorrErr, dSmearErr) and no bias shift
    const double sigCon = std::sqrt(f0 * (1 - f0) / nCls[2]);
    // Ddelta_CEXS: sigma at the beam s over all 2^6 corners of the parameter errors, smallest and biggest sigma as ratios r to the nominal, the CE + CE mix count scaled by r, half the f1 span
    const double mN = 0.939565, mP = 0.938272, sBeam = mP * mP + 2 * (beamKE / 1000.0 + mN) * mP + mN * mN;
    const double sigNom = CEXSShape(kCEXSNom, sBeam);
    double rMin = 1, rMax = 1, pLo[6], pHi[6];
    std::copy(kCEXSNom, kCEXSNom + 6, pLo); std::copy(kCEXSNom, kCEXSNom + 6, pHi);
    for (int m = 0; m < 64; m++){
        double p[6];
        bool skip = false;
        for (int i = 0; i < 6; i++){
            if (!kCEXSVary[i] && ((m >> i) & 1)) skip = true;
            p[i] = kCEXSVary[i] ? kCEXSNom[i] + ((m >> i) & 1 ? kCEXSErr[i] : -kCEXSErr[i]) : kCEXSNom[i];
        }
        if (skip) continue;
        const double r = CEXSShape(p, sBeam) / sigNom;
        if (r < rMin){rMin = r; std::copy(p, p + 6, pLo);}
        if (r > rMax){rMax = r; std::copy(p, p + 6, pHi);}
    }
    const double nOther = nCls[2] - nCls[0];
    const auto f0At = [&](double r){return r * nCls[0] / (r * nCls[0] + nOther);};
    const double dCEXS = std::fabs(f0At(rMax) - f0At(rMin)) / 2, dNCE = nCls[0] * (rMax - rMin) / 2;
    const bool atBound = std::fabs(u.pRaw) > 0.9999;
    // finding 12: bootstrap sd against errFit, flagged when they differ by more than 20 percent
    const double bootRel = sigFit > 0 ? std::fabs(bs.sd - sigFit) / sigFit : 0.0;
    const bool bootDiffers = bootRel > 0.20;
    // A5: the truth P is PPValue only; read the other polarization keys written by 1cc/7run.cc (defaults PPSigma 0, IPAxis 0 1 0, PrecessDeg 0, AnglePrecess 0) and note when any is not default
    const auto setOr = [&](const char* k, double d){const auto it = settings.find(k); return it == settings.end() ? d : it->second;};
    const double tPPSigma = setOr("PPSigma", 0), tIPX = setOr("IPAxisX", 0), tIPY = setOr("IPAxisY", 1), tIPZ = setOr("IPAxisZ", 0), tPrecDeg = setOr("PrecessDeg", 0), tAnglePrec = setOr("AnglePrecess", 0);
    const bool truthNote = tPPSigma != 0 || tIPX != 0 || tIPY != 1 || tIPZ != 0 || tPrecDeg != 0 || tAnglePrec != 0;

    std::string sum = fmt("P_summary, run %.0f blocks, %.0f neutrons, true P = %.3f, beam KE %.0f MeV\nsample: total recon, 8_megaCutTube (KE %.0f%%, theta 0 to 1 degree, no other hit on own planes, 3+ planes, tube radius cut), N = %.0f fit tracks\n\n", settings.at("nBlocks"), settings.at("TotalNeutrons"), pTrue, beamKE, 100 * base.ke, N);
    sum += fmt("P = %.4f  +-  %.4f (stat)  +-  %.4f (syst)\n", P, sigStat, dSyst);
    if (atBound) sum += fmt("WARNING the fit is at the +-1 bound (P before correction = %.4f): the likelihood maximum is outside [-1, 1], so errFit and the bootstrap (%.4f) are not Gaussian errors, and the corrected P can exceed 1\n", u.pRaw, bs.sd);
    sum += "\nP FIT UNCERTAINTY\n";
    sum += fmt("1. sigma_P (stat) = %.4f = errFit; bootstrap %.4f\n", sigStat, bs.sd);
    sum += fmt("   information, not in the stat: sigma_phi %.5f (std(D_block)/sqrt(N), N = %.0f) and sigma_AP %.5f (std(A)/sqrt(N), N = %.0f), exact per-track values and not random errors\n", sigPhi, d2.n, sigTheta, N);
    sum += fmt("2. delta_P (syst) = %.4f, each on P (quadrature):\n", dSyst);
    for (const auto& d : deltas) sum += fmt("   %.5f  ", d.second) + d.first + "\n";
    if (al.ok){
        sum += fmt("   delta_align theta only %.5f, phi only %.5f (rms about the nominal P over %.0f seeds; rms dTheta %.5f deg, rms dPhi %.5f deg); mean P shift %+.5f (included in the rms)\n", al.dTh, al.dPh, (double)al.nSeed, al.rmsTh, al.rmsPh, al.pShift);
        sum += fmt("   syst before align %.5f (%.2f%% of P), after align %.5f (%.2f%% of P)\n", dSystBefore, 100.0 * dSystBefore / std::fabs(P), dSyst, 100.0 * dSyst / std::fabs(P));
    } else sum += fmt("   delta_align not computed (no cuts/misalign_tracks.root); syst %.5f (%.2f%% of P)\n", dSyst, 100.0 * dSyst / std::fabs(P));
    if (al.ok) sum += fmt("   delta_align uses the %s frame shifts; the same with the lab frame shifts (old definition) %.5f (theta only %.5f, phi only %.5f), mean P shift %+.5f; %.0f of %.0f joined rows have a finite est n shift, %.0f duplicate keys\n", al.haveN ? "est n" : "lab (no est n columns in the tree)", al.dLab, al.dThLab, al.dPhLab, al.pShiftLab, (double)al.nFinN, (double)al.nJoin, (double)al.nDup);
    sum += fmt("   delta_cuts %.5f = KE %.5f, theta %.5f, planes %.5f, fit range %.5f in quadrature (shifts beyond statistics)\n", dCuts, dKE, dTh, dPl, dFr);
    if (bootDiffers) sum += fmt("WARNING bootstrap sd %.4f and errFit %.4f differ by %.0f%% (more than 20%%): the likelihood error is not reliable at this N\n", bs.sd, sigFit, 100.0 * bootRel);
    sum += fmt("   D_actual %.4f (CE rows) / %.4f +- %.4f (CE rows, A weighted, N %.0f, the one used); smearBias %+.5f (CE rows) / %+.5f +- %.5f (CE rows, A weighted, the one used everywhere in this budget)\n", Dact, DactAll, dAll.sem, dAll.n, smCE.mean, smearAll, sm0.sem);
    sum += fmt("   by evClass 0 / 1 / 2: D_actual %.4f / %.4f / %.4f, smearBias %+.5f / %+.5f / %+.5f (rows %.0f / %.0f / %.0f); <A> CE block %.5f, all rows %.5f, f0 %.4f, f0 <A>_CE / <A>_all %.4f\n", dCls[0].mean, dCls[1].mean, dCls[2].mean, smCls[0].mean, smCls[1].mean, smCls[2].mean, smCls[0].n, smCls[1].n, smCls[2].n, mAB.mean, A, f0, A != 0 ? f0 * mAB.mean / A : 0.0);
    if (sigStat > 1.1 * bs.sd) sum += fmt("WARNING sigma_stat %.4f exceeds the bootstrap sd %.4f by more than 10%% (errFit overestimates the resampled spread)\n", sigStat, bs.sd);
    if (truthNote) sum += fmt("NOTE the truth P = %.3f is the PPValue only: PPSigma %.3f, IPAxis (%.3f, %.3f, %.3f), PrecessDeg %.3f, AnglePrecess %.3f differ from the defaults, so the true polarization along the fit axis may not be PPValue (pull unchanged)\n", pTrue, tPPSigma, tIPX, tIPY, tIPZ, tPrecDeg, tAnglePrec);
    sum += "   not computed (need other runs) efficiency, seed road, plane weights, kTubeSigmas, H/C target mix\n";
    sum += "\nBIASES and DILUTION (known shifts, shown apart from the +-; only the error of a correction is in the +-)\n";
    sum += fmt("1. Dcon: CE only fraction f0 = %.4f, CE + CE mix f1 = %.4f (not corrected)\n", f0, f1);
    sum += fmt("   a. Dsigma_con = %.4f (binomial error of f0)\n", sigCon);
    sum += fmt("   b. Ddelta_con = Ddelta_CEXS (A, alpha, c1) = %.4f (sigma x %.3f to x %.3f, CE only count %.0f +- %.0f)\n", dCEXS, rMin, rMax, nCls[0], dNCE);
    if (haveTrk){
        sum += fmt("2. Dtrack = %.4f (CE protons with a pure reconstructed track %.0f of %.0f with 2+ tracker hits, not corrected)\n", Dtrk, nPureTrueCE, nTrueTrCE);
        sum += fmt("   a. Dsigma_track = %.4f (binomial)\n", sigTrk);
    } else sum += "2. Dtrack: not computed (no true tracks with 2+ tracker hits in cuts/cut_events.root, rerun ReconAngleAll.cpp)\n";
    sum += "3. Dphi\n";
    sum += fmt("   Ddelta_phi block grid phi range D_block = %.4f, shift of P %+.4f (not applied)\n", Dblk, u.biasPhi2);
    sum += fmt("   Ddelta_nphi est n frame phi - true n frame phi, D_actual = %.4f +- %.4f (not applied)\n", Dact, mCos.sem);
    sum += fmt("   total applied dilution D = %.4f\n", u.dil);
    sum += fmt("   phi bias left in P, P (D / D_actual - 1) = %+.4f (D_actual %.4f, CE rows); the error of this correction %.5f is in delta_syst\n", DactAll > 0 ? P * (u.dil / DactAll - 1.0) : 0.0, DactAll, dPhiCorrErr);
    sum += fmt("4. DAP, Dtheta: P before any correction = %.4f\n", u.pRaw);
    sum += fmt("   Ddelta_ntheta est n frame theta - true n frame theta (smearBias) %+.5f, would shift P by %+.4f (not applied)\n", sm0.mean, P * (A / (A - sm0.mean) - 1.0));
    sum += fmt("   delta_phi block grid phi range, spread of D_block %.4f (information, not in delta_syst); the theta smear shift of P %+.4f is a bias, not in delta_syst (the error of its correction, %.5f, is)\n", dPhiBlk, u.biasSmear, dSmearErr);
    if (chi.ok) sum += fmt("\nchi2 fit of P in 36 phi bins, the phi and theta error of every track in the bin errors: P = %.4f +- %.4f (stat), chi2 / ndf = %.1f / %d\n", chi.p, chi.err, chi.chi2, chi.ndf);
    sum += fmt("\nCLOSURE: P - P_true = %+.4f, pull = %+.3f (total error %.4f)\n", P - pTrue, pull, sigTot);

    // P_table.md, the same numbers as a markdown table
    // errors on A_eff first (the AP terms, A_eff units and relative), then the errors on P; "-" where a term acts on P only
    const double aSigTh = B.a.StatErr(), aRng = B.a.RangeErr(), aRng2 = B.a.RangeErr2(), aMod = std::fabs(A) * kModelAFrac, aBeam = B.a.BeamErr();
    const double aSm = sm0.sem; // the error of the smear correction on A_eff; the bias itself (sm0.mean, an A_eff shift) is in the bias section
    const double aT = std::sqrt(aRng * aRng + aRng2 * aRng2 + aSm * aSm + aBeam * aBeam), pT = std::sqrt(dRange * dRange + dRange2 * dRange2 + dSmearUse * dSmearUse + dBeam * dBeam); // delta_t (syst): the delta_theta terms and delta_beam; the stat part sigma_t is sigma_theta
    const double aTot = std::sqrt(aT * aT + aMod * aMod);
    const double pAP = std::sqrt(pT * pT + dModel * dModel);
    const auto aCell = [&](double a){return std::string(Form("%.5f (%.2f%%)", a, 100.0 * a / std::fabs(A)));};
    // three sections (P fit uncertainty on A_eff and on P, Dilution, Bias), each a tree in a code block: a label with its branch characters and one value
    using Rows = std::vector<std::pair<std::string, std::string>>;
    const auto pv = [&](double v){return std::string(Form("%.4f", v));};
    const auto width = [](const std::string& s){size_t n = 0; for (unsigned char ch : s) if ((ch & 0xC0) != 0x80) n++; return n;}; // characters of a UTF-8 string
    const auto block = [&](const Rows& r){
        size_t w = 0;
        for (const auto& x : r) w = std::max(w, width(x.first));
        std::string s = "```\n";
        for (const auto& x : r) s += x.first + (x.second.empty() ? std::string() : std::string(w + 3 - width(x.first), ' ') + x.second) + "\n";
        return s + "```\n\n";
    };
    std::string md = std::string("# P error tree, ") + gSystem->BaseName(gSystem->pwd()) + fmt(" (%.0f neutrons, P_true %.2f, %.0f blocks, %.0f MeV)\n\n", settings.at("TotalNeutrons"), pTrue, settings.at("nBlocks"), beamKE);
    md += fmt("**P = %.3f ± %.3f (stat) ± %.3f (syst)**, pull %+.2f.", P, sigStat, dSyst, pull);
    if (atBound) md += " The raw fit sits at the +1 or -1 bound, so errFit and the total are not Gaussian at this N.";
    // P with the dilutions fixed: / f0 (Dcon); then also / D_block (Dphi) and the A_eff smear shift A / (A - smearBias) (DAP). stat and syst scale with P; the D errors (Dsigma_con, Ddelta_con, Dsigma_track, relative) are added to syst in quadrature
    const double fCon = f0 > 0 ? 1.0 / f0 : 1.0;
    const double rCon = f0 > 0 ? std::sqrt(sigCon * sigCon + dCEXS * dCEXS) / f0 : 0.0;
    // Dtrack counts CE protons lost from pure tracks, a loss of N and not a dilution of P: f0 already is the dilution (review/round1/C_referee.md finding 2; DtrackCheck.cpp: Dtrack 0.9996 on the P sample, f1 - f0 = 0.0006). It stays printed, it is not in the factor.
    const bool useTrk = false;
    // round 2 A1 B5: the phi factor is u.dil / D_actual (all rows A weighted): P already has the applied range dilution (u.dil) divided out, D_actual (est n phi against the true n phi of the CE, block grid and range together) is the dilution really there, so D_block must not be divided out again. The smear factor is 1 when P already has it (kApplySmearBias).
    const double fAll = fCon * (useTrk ? 1.0 / Dtrk : 1.0) * (DactAll > 0 ? u.dil / DactAll : 1.0) * (kApplySmearBias || A == smearAll ? 1.0 : A / (A - smearAll)); // smearAll: A weighted over all rows with a CE truth (finding 11)
    const double rAll = std::sqrt(rCon * rCon + (useTrk ? (sigTrk / Dtrk) * (sigTrk / Dtrk) : 0.0));
    const double pCon = P * fCon, sCon = sigStat * fCon, yCon = std::sqrt(dSyst * dSyst * fCon * fCon + pCon * pCon * rCon * rCon);
    const double pFix = P * fAll, sFix = sigStat * fAll, yFix = std::sqrt(dSystFix * dSystFix * fAll * fAll + pFix * pFix * rAll * rAll);
    const auto pullOf = [&](double p, double s, double y){return s > 0 || y > 0 ? (p - pTrue) / std::sqrt(s * s + y * y) : 0.0;};
    md += "\n\n";
    md += fmt("With Dcon fixed (P / f0, f0 = %.3f): **P = %.3f ± %.3f (stat) ± %.3f (syst)**, pull %+.2f.\n\n", f0, pCon, sCon, yCon, pullOf(pCon, sCon, yCon));
    md += fmt("With Dcon, Dφ and DAP fixed (P / f0, the applied φ range dilution replaced by D_actual of all rows, and the A_eff smear shift of all rows, factor %.3f on P; the corrected biases are not in its syst, only the errors of the corrections): **P = %.3f ± %.3f (stat) ± %.3f (syst)**, pull %+.2f.", fAll, pFix, sFix, yFix, pullOf(pFix, sFix, yFix));
    if (!useTrk) md += " Dtrack is not a dilution of P (CE protons lost from pure tracks lower N, not P) and is left out of the factor.";
    md += " The Dσ_con, Dδ_CEXS and Dσ_track errors are in the syst.";
    md += "\n\nA parent is the quadrature of its children.\n\n";

    md += fmt("## 1. P fit uncertainty\n\n### On P\n\nP = %.4f. Absolute error, the relative error in brackets.\n\n", P);
    const auto pCell = [&](double v){return std::string(Form("%.4f (%.2f%%)", v, 100.0 * v / std::fabs(P)));};
    Rows pTree = {{"σ_P (stat)  [on P]", pCell(sigStat)},
                 {"└─ errFit (likelihood)", pCell(sigFit)},
                 {"δ_P (syst)  [on P]", pCell(dSyst)},
                 {"├─ δ_cuts  cut and fit range variations (information, not in δ_syst)", pCell(dCuts)},
                 {"├─ δ_φ  error of the D_actual correction (sem of D_actual)", pCell(dPhiCorrErr)},
                 {"└─ δ_AP  [on P, |P| × the relative A_eff error]", pCell(pAP)},
                 {"   ├─ δ_t", pCell(pT)},
                 {"   │  ├─ δ_θ  est n frame θ range", pCell(dRange)},
                 {"   │  ├─ δ_θ  block grid θ range (errARange2)", pCell(dRange2)},
                 {"   │  ├─ δ_θ  error of the smear correction (sem of smearBias)", pCell(dSmearUse)},
                 {"   │  └─ δ_beam  beam mean momentum uncertainty", pCell(dBeam)},
                 {"   └─ δ_model  A, k", pCell(dModel)}};
    if (al.ok){
        size_t k = 0;
        while (k < pTree.size() && pTree[k].first.rfind("└─ δ_AP", 0) != 0) k++;
        const Rows ins = {{"├─ δ_align  tracker misalignment, rms of P about the nominal over the seeds (est n frame shifts)", pCell(al.d)}, {"│  ├─ δ_align  θ shift only", pCell(al.dTh)}, {"│  └─ δ_align  φ shift only", pCell(al.dPh)}};
        pTree.insert(pTree.begin() + k, ins.begin(), ins.end());
    }
    md += block(pTree);
    if (chi.ok) md += fmt("The χ² fit of P (36 φ bins, each bin error carries the φ and θ error of its tracks), beside the unbinned fit: **P = %.4f ± %.4f (stat)**, χ² / ndf = %.1f / %d.\n\n", chi.p, chi.err, chi.chi2, chi.ndf);
    md += fmt("### On A_eff\n\nA_eff = %.5f ± %.5f (stat) ± %.5f (syst). Absolute error, the relative error in brackets.\n\n", A, aSigTh, aTot);
    Rows aTree = {{"AP  [on A_eff]", fmt("± %.5f (stat) ± %.5f (syst)", aSigTh, aTot)},
                 {"├─ σ_AP (stat)", aCell(aSigTh)},
                 {"│  └─ σ_t", aCell(aSigTh)},
                 {"│     └─ σ_θ  stat of θ over the tracks", aCell(aSigTh)},
                 {"└─ δ_AP (syst)", aCell(aTot)},
                 {"   ├─ δ_t", aCell(aT)},
                 {"   │  ├─ δ_θ  est n frame θ range", aCell(aRng)},
                 {"   │  ├─ δ_θ  block grid θ range (errARange2)", aCell(aRng2)},
                 {"   │  ├─ δ_θ  error of the smear correction (sem of smearBias)", aCell(aSm)},
                 {"   │  └─ δ_beam  beam mean momentum uncertainty", aCell(aBeam)},
                 {"   └─ δ_model  A, k", aCell(aMod)}};
    if (al.ok){
        size_t k = 0;
        while (k < aTree.size() && aTree[k].first.rfind("└─ δ_AP", 0) != 0) k++;
        aTree.insert(aTree.begin() + k, {"├─ δ_align  tracker misalignment, sd of A_eff over the seeds (its effect on P is in δ_P)", aCell(al.aSd)});
    }
    md += block(aTree);
    md += "- δ_AP and its terms are the same in both trees: P carries the relative A_eff error. σ_AP is σ_t, the spread of θ over the tracks, std(A)/√N: it is the error of A_eff as a quantity, not an error on P (A_eff is exact for the fitted tracks), so it is not in σ_P and is listed under information in section 3. δ_AP is the syst side, δ_t and δ_model in quadrature.\n";
    md += "- δ_φ is the error of the D_actual correction (the sem of the A weighted mean of cos(est φ − true φ) over the CE rows); the φ dilution bias itself is in section 2. δ_θ smear is the error of the smear correction, the smear shift itself is in section 2. δ_t is δ_θ and δ_beam in quadrature (both act through t). δ_θ is half the A_eff span of the θ range, δ_model the A, k envelope (no covariance), δ_beam the beam mean momentum uncertainty, the mean p moved by ±1σ_p for every track at once (the spread within the beam averages out and is not an error).\n";
    md += "- Not computed: efficiency, seed road, plane weights, kTubeSigmas, H/C target mix.\n\n";

    md += "## 2. Biases (known shifts, not in the ± sums)\n\nA bias is corrected in the value or shown with its shift on P; only the error of its correction is in the ± of section 1. The relative error in brackets: Dσ_con and Dδ_CEXS against f0, Dσ_track against |Dtrack|.\n\n";
    const auto rCell = [&](double v, double base, const char* f){return std::string(Form(f, v)) + Form(" (%.2f%%)", 100.0 * std::fabs(v) / std::fabs(base));};
    md += block({{fmt("θ smear  smearBias = %+.5f on A_eff (CE rows), shift of P %+.4f, %s", sm0.mean, u.biasSmear, kApplySmearBias ? "applied" : "not applied"), ""},
                 {"└─ error of the correction (sem of smearBias, model dependence not computed)", pCell(dSmearErr)},
                 {fmt("φ dilution  D_actual = %.4f (CE rows), P (D / D_actual - 1) = %+.4f left in P after the applied D = %.4f", DactAll, DactAll > 0 ? P * (u.dil / DactAll - 1.0) : 0.0, u.dil), ""},
                 {"└─ error of the correction (sem of D_actual, model dependence not computed)", pCell(dPhiCorrErr)},
                 {fmt("φ block grid  D_block = %.4f, shift of P %+.4f, %s", Dblk, u.biasPhi2, kApplyBlockPhiDilution ? "applied" : "not applied"), ""},
                 {"└─ spread of D_block (information)", pCell(dPhiBlk)},
                 {fmt("Dcon  f0 = %.3f (CE only), f1 = %.3f (CE + CE mix), not applied", f0, f1), ""},
                 {"└─ Dσ_con  binomial error of f0", rCell(sigCon, f0, "%.4f")},
                 {haveTrk ? fmt("Dtrack  = fraction of true CE protons in a pure track, a loss of N and not a dilution of P, not applied (1 / Dtrack would be %.4f)", 1.0 / Dtrk) : std::string("Dtrack  not applied"), haveTrk ? pv(Dtrk) : std::string("not computed")},
                 {"├─ Dσ_track", haveTrk ? rCell(sigTrk, Dtrk, "%.4f") : std::string("not computed")},
                 {fmt("D_N  N of the CE recon tracks, factor on P 1 / f0 = %.4f, not applied", f0 > 0 ? 1.0 / f0 : 1.0), pv(f0)},
                 {"└─ Dδ_CEXS  A, α, c1", rCell(dCEXS, f0, "%.4f")}});
    md += haveTrk ? fmt("- Dtrack = CE child protons with a pure reconstructed track (all hits one track ID) over the CE child protons with 2 or more tracker hits, no cuts (F8_TrackerFits.cpp), %.0f of %.0f; Dσ_track is binomial.\n", nPureTrueCE, nTrueTrCE) : std::string("- Dtrack not computed: no true tracks with 2+ tracker hits in cuts/cut_events.root, rerun ReconAngleAll.cpp.\n");
    md += fmt("- Dδ_CEXS is half the f0 span when the CE only count is scaled by σ_min/σ = %.3f and σ_max/σ = %.3f, the np CE cross section over all 8 corners of A, α, c1 at their errors (g0, g1, c0 held at nominal), at the beam s. CE only recon N = %.0f ± %.0f.\n", rMin, rMax, nCls[0], dNCE);

    md += fmt("- Dδ_θ would shift P by %+.4f; it is measured and not applied (kApplySmearBias in FitCore.h).\n", P * (A / (A - sm0.mean) - 1.0));
    md += "\n## 3. Information (exact per-track values, not in any ±)\n\n";
    md += block({{"σ_φ  std(D_range)/√N, est n frame φ range", pCell(sigPhi1)},
                 {"σ_φ  std(D_block)/√N, block grid φ range", pCell(sigPhi)},
                 {"σ_AP  std(A)/√N over the fit tracks", pCell(sigTheta)},
                 {"bootstrap sd of P (200 resamples), the cross-check of errFit", pCell(bs.sd)}});
    { std::ofstream o(dir + "/P_table.md"); o << md; }
    { // A_table.md: the same errors on A_avg alone, as a tree and per theta bin of the baseline tracks (the megaCut total recon sample, all evClass)
        const double pGeV = kBeamMomentum / 1000.0;
        const auto shape = [&](double a, double k){return a * (1 - std::exp(-k * pGeV));};
        const double aOnlyA = std::fabs(A) * (shape(kAPA + kAPAErr, kAPk) - shape(kAPA - kAPAErr, kAPk)) / (2 * shape(kAPA, kAPk)); // A alone at its error, k fixed
        const double aOnlyK = std::fabs(A) * (shape(kAPA, kAPk + kAPkErr) - shape(kAPA, kAPk - kAPkErr)) / (2 * shape(kAPA, kAPk)); // k alone at its error, A fixed
        std::string at = std::string("# A_avg error tree, ") + gSystem->BaseName(gSystem->pwd()) + fmt(" (%.0f tracks, beam %.0f MeV/c, spread %.0f MeV/c, A = %.4f ± %.4f, k = %.4f ± %.4f)\n\n", (double)B.a.n, kBeamMomentum, kBeamMomentumSD, kAPA, kAPAErr, kAPk, kAPkErr);
        at += fmt("**A_avg = %.5f ± %.5f (stat) ± %.5f (syst)**. A_avg = mean over the tracks of A_i = −A (1 − e^(−k p)) √t_i, t_i = (p sin θ_i)², θ_i the recon θ of the track. Absolute error, the relative error in brackets.\n\n", A, aSigTh, aTot);
        at += block({{"A_avg", fmt("%.5f", A)},
                     {"σ_AP (stat)  θ scatter of the tracks / sqrt(N)", aCell(aSigTh)},
                     {"δ_AP (syst)", aCell(aTot)},
                     {"├─ δ_t", aCell(aT)},
                     {"│  ├─ δ_θ  est n frame θ range", aCell(aRng)},
                     {"│  ├─ δ_θ  block grid θ range (errARange2)", aCell(aRng2)},
                     {"│  ├─ δ_θ  error of the smear correction (sem of smearBias)", aCell(aSm)},
                     {"│  └─ δ_beam  beam mean momentum uncertainty", aCell(aBeam)},
                     {"└─ δ_model  A, k together (both at their ends)", aCell(aMod)},
                     {"   ├─ A alone (± sA, k fixed)", aCell(aOnlyA)},
                     {"   └─ k alone (± sk, A fixed)", aCell(aOnlyK)}});
        at += "## Per θ bin (est n frame θ of the track)\n\n| θ bin (deg) | N | ⟨A_i⟩ | σ_AP stat | δ_θ range | δ_beam | δ_model | share of A_avg |\n|---|---|---|---|---|---|---|---|\n";
        const int nTb = 10; const double tLo = 0.0, tHi = 1.0;
        std::vector<AMean> perBin(nTb);
        for (const Sel& q : s0){const int j = (int)std::floor((q.thDeg - tLo) / (tHi - tLo) * nTb); if (j >= 0 && j < nTb) perBin[j].Add(q.a, q.a1lo, q.a1hi, q.a2lo, q.a2hi);}
        for (int j = 0; j < nTb; j++){
            const AMean& m = perBin[j];
            if (m.n < 1){at += fmt("| %.1f to %.1f | 0 | | | | | | |\n", tLo + j * (tHi - tLo) / nTb, tLo + (j + 1) * (tHi - tLo) / nTb); continue;}
            at += fmt("| %.1f to %.1f | %.0f | %.5f | %.5f | %.5f | %.5f | %.5f | %.5f |\n", tLo + j * (tHi - tLo) / nTb, tLo + (j + 1) * (tHi - tLo) / nTb, m.n, m.Mean(), m.StatErr(), m.RangeErr(), m.BeamErr(), m.ModelErr(), B.a.n > 0 ? m.Mean() * m.n / B.a.n : 0.0);
        }
        at += "\nδ_θ range of a bin is half the spread of A_i between the two ends of the est n frame θ range of its tracks, averaged over the tracks. The bins add up to A_avg in the share column.\n";
        { // worked examples with real tracks of the sample: the track closest to theta 0.5 deg for the range, the CE track closest to recon theta 0.3 deg for the smear, and one bin
            const Sel* qR = nullptr; const Sel* qS = nullptr;
            for (const Sel& q : s0){
                if (!qR || std::fabs(q.thDeg - 0.5) < std::fabs(qR->thDeg - 0.5)) qR = &q;
                if (q.cls == 0 && q.ceIdx >= 0 && (!qS || std::fabs(q.thDeg - 0.3) < std::fabs(qS->thDeg - 0.3))) qS = &q;
            }
            at += "\n## Examples\n\n";
            at += fmt("A_i = −%.4f (1 − e^(−%.3f × %.3f)) × %.3f GeV × sin θ_i = %.4f × sin θ_i, so dA/dθ = %.4f per degree at 0.5 deg.\n\n", kAPA, kAPk, pGeV, pGeV, kAPA * (1 - std::exp(-kAPk * pGeV)) * pGeV, kAPA * (1 - std::exp(-kAPk * pGeV)) * pGeV * TMath::Pi() / 180 * std::cos(0.5 * TMath::Pi() / 180));
            if (qR && qR->r1) at += fmt("**δ_θ est n frame θ range, one track.** A track at θ = %.4f deg has A = %.5f. Its est n θ range gives A = %.5f at one end and %.5f at the other, half the difference is %.5f. That is the range error of this track; the mean of it over all %.0f tracks is %.5f.\n\n", qR->thDeg, qR->a, qR->a1lo, qR->a1hi, std::fabs(qR->a1hi - qR->a1lo) / 2, (double)B.a.n, aRng);
            if (qS) at += fmt("**δ_θ smear, one CE track.** True θ = %.4f deg gives A = %.5f, the recon θ = %.4f deg gives A = %.5f, the difference is %+.5f. The mean of that difference over the %.0f CE recon tracks is %+.5f (the tree shows %.5f, the all rows A weighted value).\n\n", ce[2][qS->ceIdx], AEffOfTheta(ce[2][qS->ceIdx], apScale), qS->thDeg, qS->a, qS->a - AEffOfTheta(ce[2][qS->ceIdx], apScale), (double)smCE.n, smCE.mean, aSm);
            const int jx = 4; const AMean& mx = perBin[jx];
            if (mx.n > 0) at += fmt("**One θ bin, %.1f to %.1f deg.** ⟨A_i⟩ = %.5f over N = %.0f tracks, share of A_avg = %.5f × %.0f / %.0f = %.5f. The ten shares add up to A_avg = %.5f.\n", tLo + jx * (tHi - tLo) / nTb, tLo + (jx + 1) * (tHi - tLo) / nTb, mx.Mean(), mx.n, mx.Mean(), mx.n, B.a.n, mx.Mean() * mx.n / B.a.n, A);
        }
        { // 20 tracks, spread over theta, with every error of the tree for that one track, then the mean over all the tracks, which is the number in the tree
            std::vector<const Sel*> ceT;
            for (const Sel& q : s0) if (q.cls == 0 && q.ceIdx >= 0) ceT.push_back(&q);
            std::sort(ceT.begin(), ceT.end(), [](const Sel* a, const Sel* b){return a->thDeg < b->thDeg;});
            at += "\n## 20 tracks and how they are averaged\n\nCE recon tracks of the baseline sample sorted by θ, every 1/19 of the way along. All errors are in A_avg units, one value per track.\n\n| # | θ recon (deg) | A_i | δ_θ range | δ_θ smear A(recon) − A(true) | δ_beam | δ_model |\n|---|---|---|---|---|---|---|\n";
            const size_t nC = ceT.size();
            for (int k = 0; nC > 0 && k < 20; k++){
                const Sel& q = *ceT[(size_t)k * (nC - 1) / 19];
                at += fmt("| %.0f | %.4f | %.5f | %.5f | %+.5f | %.5f | %.5f |\n", (double)(k + 1), q.thDeg, q.a, q.r1 ? std::fabs(q.a1hi - q.a1lo) / 2 : 0.0, q.a - AEffOfTheta(ce[2][q.ceIdx], apScale), std::fabs(q.a) * kBeamAFrac, std::fabs(q.a) * kModelAFrac);
            }
            at += fmt("| **mean of all %.0f** (smear: the %.0f CE tracks) | | %.5f | %.5f | %+.5f | %.5f | %.5f |\n\n", (double)B.a.n, (double)smCE.n, A, aRng, smCE.mean, aBeam, aMod);
            at += "How each column is averaged over the tracks (the last row, the same numbers as the tree):\n\n"
                  "- **A_i** is added up, A_avg = Σ A_i / N.\n"
                  "- **δ_θ range** is the half difference of A at the two ends of the track's est n θ range. The mean is |Σ (A_hi − A_lo)| / (2 N), over all the tracks.\n"
                  "- **δ_θ smear** is A at the recon θ minus A at the true θ of that CE track. The mean is the plain average over the CE recon tracks, a signed bias. The tree shows its absolute value.\n"
                  "- **δ_beam** is |A_i| × the relative effect of the beam mean momentum uncertainty (all tracks moved together by ±σ_p). The mean is |A_avg| × the same factor, since the factor is the same for every track.\n"
                  "- **δ_model** is |A_i| × the relative A and k error. The mean is |A_avg| × the same factor.\n"
                  "- σ_AP (stat) is the one that is not a mean: sd(A_i) / √N.\n";
        }
        std::ofstream o(dir + "/A_table.md"); o << at;
    }
    // P_result.csv: every number of the budget; the rows of the totals first, then the variations and the not computed items collected above. F9_PlotReconNew.cpp reads the item P rows (P +- stat +- syst on the total recon fit plot of 8_megaCutTube)
    const std::string earlyRows = csvRows;
    csvRows.clear();
    row("P", "P", P); row("P", "sigma_stat", sigStat); row("P", "delta_syst", dSyst); row("P", "sigma_total", sigTot); row("P", "P_true", pTrue); row("P", "P - P_true", P - pTrue); row("P", "pull", pull); row("P", "P_before_correction", u.pRaw);
    row("P_Dcon_fixed", "P", pCon, "P / f0"); row("P_Dcon_fixed", "sigma_stat", sCon); row("P_Dcon_fixed", "delta_syst", yCon, "includes Dsigma_con and Ddelta_con"); row("P_Dcon_fixed", "pull", pullOf(pCon, sCon, yCon));
    row("P_all_fixed", "P", pFix, "P / f0; the applied phi range dilution replaced by D_actual of all rows (P * dil / D_actual; the old factor was 1 / D_block) and the A_eff smear shift of all rows; Dtrack is not a dilution of P"); row("P_all_fixed", "factor on P", fAll); row("P_all_fixed", "sigma_stat", sFix); row("P_all_fixed", "delta_syst", yFix, "includes Dsigma_con and Ddelta_con and the errors of the D_actual and smear corrections; the shifts delta_phi and delta_phi_block and delta_theta_smear are corrected in P and not in it"); row("P_all_fixed", "delta_syst before Dcon scaling", dSystFix, "delta_syst without the corrected biases"); row("P_all_fixed", "error of D_actual correction on P", dPhiCorrErr); row("P_all_fixed", "error of smear correction on P", dSmearErr); row("P_all_fixed", "pull", pullOf(pFix, sFix, yFix));
    if (chi.ok){row("P_chi2", "P", chi.p, "chi2 fit in 36 phi bins, phi and theta error of every track in the bin errors"); row("P_chi2", "sigma_stat", chi.err); row("P_chi2", "chi2", chi.chi2); row("P_chi2", "ndf", chi.ndf);}
    row("P_stat", "errFit", sigFit); row("P_stat", "sigma_phi est n range", sigPhi1, "information, not in sigma_stat"); row("P_stat", "sigma_phi block grid", sigPhi, "information, not in sigma_stat"); row("P_stat", "sigma_AP", sigTheta, "information, not in sigma_stat"); row("P_stat", "bootstrap sd", bs.sd, "200 resamples");
    row("P_syst", "delta_phi", dPhiCorrErr, "error of the D_actual correction (sem); the phi bias itself is in the bias_phi_dilution row"); row("P_syst", "delta_phi_nframe", dPhi, "the phi bias left in P, P (D / D_actual - 1) with D_actual of the CE rows; a bias, not in delta_syst"); row("P_syst", "delta_phi_nframe_CE_rows", dPhiCE, "CE only D_actual; row only, not in delta_syst"); row("P_syst", "delta_phi_block", dPhiBlk, "spread of D_block over the fit tracks; information, equals sigma_phi*sqrt(N), not in delta_syst"); row("P_syst", "delta_phi_block_rigid_shift", dPhiBlkShift, "the old rigid +-h2 shift; not in delta_syst"); row("P_syst", "delta_AP", pAP); row("P_syst", "delta_t", pT); row("P_syst", "delta_theta", dRange); row("P_syst", "delta_theta_block_range", dRange2, "errARange2; in delta_syst"); row("P_syst", "delta_theta_smear", dSmear, "full shift of P from the smear bias"); row("P_syst", "delta_theta_smear_in_syst", dSmearUse, "the error of the smear correction (sem); the shift is a bias, not in delta_syst"); row("P_syst", "delta_beam", dBeam); row("P_syst", "delta_model", dModel);
    row("P_syst", "delta_cuts", dCuts, "root sum of the cut and fit range shifts beyond statistics; shown for information, not in delta_syst");
    row("P_stat", "bootstrap sd / errFit", sigFit > 0 ? bs.sd / sigFit : 0.0, bootDiffers ? "differs by more than 20 percent" : "within 20 percent");
    row("P_stat", "sigma_stat / bootstrap sd", bs.sd > 0 ? sigStat / bs.sd : 0.0, sigStat > 1.1 * bs.sd ? "sigma_stat exceeds the bootstrap sd by more than 10 percent (sigma_phi and sigma_AP overlap errFit)" : "within 10 percent");
    rowE("Dphi", "D_actual all rows A weighted", DactAll, NAN, "sum A_i D_i / sum A_i over rows with a CE truth; CE only value in the Ddelta_nphi row"); row("Dtheta", "smearBias all rows A weighted", smearAll, "applied in the P_all_fixed factor; CE only value in the smearBias row"); row("Dtheta", "rows with CE truth, all classes", nAllTruth);
    rowE("Dtheta", "smearBias all rows A weighted, the one smear of the budget", sm0.mean, sm0.sem); rowE("Dtheta", "smearBias CE rows only", smCE.mean, smCE.sem); rowE("Dphi", "D_actual all rows A weighted with error", DactAll, dAll.sem); rowE("Dphi", "D_actual CE rows only", Dact, mCos.sem);
    for (int k = 0; k < 3; k++){rowE("Dtheta", std::string(Form("smearBias evClass %d", k)), smCls[k].mean, smCls[k].sem, std::string(Form("rows %.0f", smCls[k].n))); rowE("Dphi", std::string(Form("D_actual evClass %d", k)), dCls[k].mean, dCls[k].sem, std::string(Form("rows %.0f", dCls[k].n)));}
    row("Dcon", "<A> CE rows block theta", mAB.mean); row("Dcon", "<A> all rows", A); row("Dcon", "f0 * <A>_CE / <A>_all", A != 0 ? f0 * mAB.mean / A : 0.0, "f0 is the count fraction; this is the amplitude dilution if A differs between the classes (review/round2/A_physics.md finding 3, not applied)");
    if (truthNote){
        row("P_true_note", "PPSigma", tPPSigma, "truth P is PPValue only; a non default polarization setting means the true P along the fit axis may differ"); row("P_true_note", "IPAxisX", tIPX); row("P_true_note", "IPAxisY", tIPY); row("P_true_note", "IPAxisZ", tIPZ); row("P_true_note", "PrecessDeg", tPrecDeg); row("P_true_note", "AnglePrecess", tAnglePrec);
    }
    row("A_eff", "A_eff", A); row("A_eff", "sigma_AP", aSigTh); row("A_eff", "sigma_t", aSigTh); row("A_eff", "sigma_theta", aSigTh); row("A_eff", "delta_AP", aTot); row("A_eff", "delta_t", aT); row("A_eff", "delta_theta", aRng); row("A_eff", "delta_beam", aBeam); row("A_eff", "delta_model", aMod);
    if (al.ok){
        rowE("delta_align", "value on P", al.d, al.dErr, "rms of P about the nominal over the seeds (sqrt(sd^2 + mean shift^2)); est n frame shifts dThetaNDeg dPhiNDeg; theta and phi shifted; in delta_syst; was the sample sd of P over the seeds");
        rowE("delta_align_theta", "value on P", al.dTh, al.dThErr, "theta shift only; rms of P about the nominal over the seeds"); rowE("delta_align_phi", "value on P", al.dPh, al.dPhErr, "phi shift only; rms of P about the nominal over the seeds");
        row("delta_align_Pshift_mean", "P_mean - P_nominal", al.pShift, "included in delta_align (rms about the nominal)"); row("delta_align_Pshift_mean", "theta only", al.pShiftTh); row("delta_align_Pshift_mean", "phi only", al.pShiftPh);
        row("delta_align", "finite rows joined", (double)al.nJoin, "Misalign rows with finite shifts joined to the selection; expected selected tracks x seeds"); row("delta_align", "failed refit rows (NaN)", (double)al.nBad); row("delta_align", "duplicate Misalign keys", (double)al.nDupMis);
        if (std::fabs(P) > 0.05) row("delta_align_rel_P", "delta_align / |P|", al.d / std::fabs(P), "information only; the theta part scales with P, the phi part is additive (does not), so this is not a scaling law");
        row("delta_align", "rms dTheta deg", al.rmsTh, "all rows of the Misalign tree"); row("delta_align", "rms dPhi deg", al.rmsPh, "all rows of the Misalign tree");
        row("delta_align", "rms dTheta deg est n frame", al.haveN ? al.rmsThN : NAN, "rows with both est n shifts finite"); row("delta_align", "rms dPhi deg est n frame", al.haveN ? al.rmsPhN : NAN, "rows with both est n shifts finite");
        rowE("delta_align_labframe", "value on P", al.dLab, al.dLabErr, "the old definition: lab frame shifts dThetaDeg dPhiDeg; not in delta_syst"); row("delta_align_labframe", "theta only", al.dThLab); row("delta_align_labframe", "phi only", al.dPhLab); row("delta_align_labframe", "P_mean - P_nominal", al.pShiftLab);
        row("delta_align", "joined rows with a finite est n frame shift", (double)al.nFinN, al.haveN ? "the other joined rows are unshifted" : "no est n columns in the tree; lab frame used"); row("delta_align", "selected tracks sharing a key", (double)al.nDup, "only the first is read");
        row("delta_align", "seeds", (double)al.nSeed); row("delta_align", "selected tracks x seeds joined", (double)al.nJoin); row("delta_align", "sd of A_eff over the seeds", al.aSd);
        row("syst_before_align", "relative on P", dSystBefore / std::fabs(P), std::string(Form("absolute %.6g", dSystBefore))); row("syst_after_align", "relative on P", dSyst / std::fabs(P), std::string(Form("absolute %.6g", dSyst)));
    }
    row("sigma_P_fit", "errFit", sigFit); row("sigma_P_fit", "N", N); row("sigma_P_fit", "check sqrt(2/N)/|A_eff|", std::sqrt(2.0 / N) / std::fabs(A));
    row("sigma_theta", "value on A_eff", B.a.StatErr()); row("sigma_theta", "value on P", sigTheta);
    row("delta_AP_model", "relative on A_eff", kModelAFrac); row("delta_AP_model", "value on P", dModel);
    row("delta_AP_beam", "beam momentum spread MeV/c", kBeamMomentumSD); row("delta_AP_beam", "beam momentum MeV/c", kBeamMomentum); row("delta_AP_beam", "relative on A_eff", kBeamAFrac); row("delta_AP_beam", "value on P", dBeam);
    row("delta_AP_range", "value on A_eff", B.a.RangeErr()); row("delta_AP_range", "value on P", dRange); row("delta_AP_range", "block grid range, value on A_eff", aRng2); row("delta_AP_range", "block grid range, value on P", dRange2, "errARange2; in delta_syst");
    row("delta_AP_tmismatch_block", "CE recon rows", mAB.n); rowE("delta_AP_tmismatch_block", "A_eff block theta", mAB.mean, mAB.sem); rowE("delta_AP_tmismatch_block", "A_eff model (LastAP)", mAM.mean, mAM.sem);
    row("delta_AP_tmismatch_block", "ratio A_model / A_block", rTB); row("delta_AP_tmismatch_block", "t-only ratio", rT); row("delta_AP_tmismatch_block", "value on P", std::fabs(P) * std::fabs(rTB - 1.0));
    row("delta_AP_tmismatch", "CE recon rows", mAC.n); rowE("delta_AP_tmismatch", "A_eff analysis", mAC.mean, mAC.sem); rowE("delta_AP_tmismatch", "A_eff model (LastAP)", mAM.mean, mAM.sem);
    row("delta_AP_tmismatch", "mean t model", mTM.mean); row("delta_AP_tmismatch", "mean t analysis", mTC.mean); row("delta_AP_tmismatch", "ratio A_model / A_analysis", rT); row("delta_AP_tmismatch", "value on P", dTmis);
    row("delta_AP_tmismatch", "error on the ratio", sigRatio); row("delta_AP_tmismatch", "error on the ratio on P", std::fabs(P) * sigRatio);
    row("delta_phi", "P at -h", pPhiLo.p); row("delta_phi", "P at +h", pPhiHi.p); row("delta_phi", "value on P", dPhi, "P * |D_actual / D_range - 1|"); row("delta_phi", "half P span of the rigid +-h shift (old value)", dPhiSpan); row("delta_phi", "half P span of the rigid +-h2 block shift (old block value)", dPhiBlkShift); row("delta_phi", "block grid spread, |P| std(D_block) / D_block", dPhiBlk); row("delta_phi", "sigma_phi on P", sigPhi); rowE("delta_phi", "D_block", d2.mean, d2.sem); row("delta_phi", "N", d2.n);
    rowE("D_block", "D", Dblk, d2.sem, "block grid phi range dilution; not applied"); row("D_block", "shift of P", u.biasPhi2);
    // the bias rows: the size of each known shift on P, with the error of its correction (the only part in the +-)
    rowE("bias_theta_smear", "size_on_P", u.biasSmear, dSmearErr, kApplySmearBias ? "applied in P; error is the error of the correction (sem; model dependence not computed)" : "not applied in P; error is the error of the correction (sem; model dependence not computed)");
    rowE("bias_phi_dilution", "size_on_P", DactAll > 0 ? P * (u.dil / DactAll - 1.0) : 0.0, dPhiCorrErr, "left in P after the applied range dilution D; D_actual from the CE rows; error is the error of the correction (sem; model dependence not computed)");
    rowE("bias_phi_block", "size_on_P", u.biasPhi2, dPhiBlk, kApplyBlockPhiDilution ? "applied in P; error column is the spread of D_block (information)" : "not applied in P; error column is the spread of D_block (information)");
    rowE("bias_contamination", "f0", f0, dCEXS, "CE only fraction; P_true is about P / f0; not applied in P; error is the CE cross section model Ddelta_CEXS");
    if (haveTrk){
        rowE("D_track", "D CE protons", Dtrk, sigTrk, "binomial; pure track over CE protons with 2+ tracker hits"); row("D_track", "CE protons with a pure track", nPureTrueCE); row("D_track", "CE protons with 2+ tracker hits", nTrueTrCE);
        row("D_track", "D all particles", nTrueTr > 0 ? nPureTrue / nTrueTr : 0.0); row("D_track", "particles with a pure track", nPureTrue); row("D_track", "particles with 2+ tracker hits", nTrueTr);
    } else rowNote("D_track", "not computed: no true tracks with 2+ tracker hits in cuts/cut_events.root");
    row("delta_CEXS", "beam KE MeV", beamKE); row("delta_CEXS", "s GeV^2", sBeam); row("delta_CEXS", "sigma_min / sigma", rMin); row("delta_CEXS", "sigma_max / sigma", rMax);
    row("delta_CEXS", "CE only N", nCls[0]); row("delta_CEXS", "N at sigma_min", nCls[0] * rMin); row("delta_CEXS", "N at sigma_max", nCls[0] * rMax); row("delta_CEXS", "N error", dNCE);
    row("delta_CEXS", "f0", f0); row("delta_CEXS", "f0 at sigma_min", f0At(rMin)); row("delta_CEXS", "f0 at sigma_max", f0At(rMax)); row("delta_CEXS", "value (half the f0 span)", dCEXS);
    const char* cexsName[6] = {"A", "alpha", "g0", "g1", "c0", "c1"};
    for (int i = 0; i < 6; i++){row("delta_CEXS", std::string("param at sigma_min ") + cexsName[i], pLo[i]); row("delta_CEXS", std::string("param at sigma_max ") + cexsName[i], pHi[i]);}
    row("Dcon", "f0", f0, "CE only fraction"); row("Dcon", "f1", f1, "CE + CE mix fraction"); row("Dcon", "Dsigma_con", sigCon, "binomial error of f0"); row("Dcon", "Ddelta_con", dCEXS);
    row("Dphi", "Ddelta_phi D_block", Dblk, "not applied"); row("Dphi", "Ddelta_phi shift of P", u.biasPhi2); rowE("Dphi", "Ddelta_nphi D_actual", Dact, mCos.sem, "not applied"); row("Dphi", "total applied D", u.dil);
    row("Dtheta", "smearBias", sm0.mean, "A_eff shift of the recon theta smear, all rows A weighted (was the CE rows value); not applied in P"); row("Dtheta", "smearBias CE rows", smCE.mean, "the old value"); row("Dtheta", "would shift P by", P * (A / (A - sm0.mean) - 1.0));
    { std::ofstream o(dir + "/P_result.csv"); o << "item,quantity,value,error,note\n" << csvRows << earlyRows; }
    if (al.ok){ // misalignment_P.csv: the tracker misalignment uncertainty on P, on its own
        csvRows.clear();
        row("misalignment", "sigma_theta_deg", al.rmsTh, "rms dTheta of the Misalign tree");
        row("misalignment", "sigma_phi_deg", al.rmsPh, "rms dPhi of the Misalign tree");
        rowE("misalignment", "delta_P_theta", al.dTh, al.dThErr, "rms of P about the nominal over the seeds, est n frame theta shift only");
        rowE("misalignment", "delta_P_phi", al.dPh, al.dPhErr, "rms of P about the nominal over the seeds, est n frame phi shift only");
        rowE("misalignment", "delta_P_total", al.d, al.dErr, "rms of P about the nominal over the seeds, est n frame theta and phi shifted; added to delta_syst"); rowE("misalignment", "delta_P_total_labframe", al.dLab, al.dLabErr, "the same with the lab frame shifts (old definition); not in delta_syst");
        row("misalignment", "P_mean - P_nominal", al.pShift, "included in delta_P_total (rms about the nominal)");
        row("misalignment", "syst_before_align", dSystBefore, "absolute"); row("misalignment", "syst_after_align", dSyst, "absolute");
        row("misalignment", "syst_before_align_rel", dSystBefore / std::fabs(P), "relative to |P|"); row("misalignment", "syst_after_align_rel", dSyst / std::fabs(P), "relative to |P|");
        { std::ofstream o(dir + "/misalignment_P.csv"); o << "item,quantity,value,error,note\n" << csvRows; }
        csvRows.clear();
    }
    printf("%s", sum.c_str());
    if (chi.ok){ // the chi2 fit of P: the counts of the 36 phi bins with the error of every bin (sqrt(N), the phi migration and the theta range) and the expected count of the fit
        { // the CE recon tracks (theta 0 to 1 deg, no other cut), one point per track at its est n frame phi (x) and theta (y). Two horizontal bars, each the miss of that track alone, no fit and no average: green the est n frame phi range of the track (phiRelNDHalf, half width, deg), blue |block phi - true position fit phi| in the est n frame (phiRelND - phiRelN, deg, wrapped)
            std::vector<double> xs, ys, e1, e2, f1, f2; // e: the horizontal bars (phi), f: the vertical bars (theta)
            const auto wrapAbs = [](double d){d = std::fmod(d, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; return std::fabs(d);};
            for (const Sel& q : s0){ // the megaCut tracks (the baseline rows of the fit), CE only
                if (q.cls != 0 || q.ceIdx < 0 || !std::isfinite(q.phN)) continue;
                xs.push_back(q.ph); ys.push_back(q.thDeg); e1.push_back(q.h1 * 180 / TMath::Pi()); e2.push_back(wrapAbs(q.ph - q.phN)); f1.push_back(q.thHalf); f2.push_back(std::fabs(q.thDeg - q.thN));
            }
            const size_t nAll = xs.size();
            // audit: every plotted track must have a green and a blue bar, horizontal and vertical. A bar that is zero or not finite cannot be drawn, so it is counted here
            size_t nOk = 0, nBad[4] = {0, 0, 0, 0};
            for (size_t i = 0; i < nAll; i++){
                const double b[4] = {e1[i], e2[i], f1[i], f2[i]}; bool ok = true;
                for (int k = 0; k < 4; k++) if (!std::isfinite(b[k]) || !(b[k] > 0)){nBad[k]++; ok = false;}
                nOk += ok;
            }
            printf(">>> track_points audit, %zu tracks, all four bars drawable %zu, missing (zero or not finite) green phi %zu, blue phi %zu, green theta %zu, blue theta %zu\n", nAll, nOk, nBad[0], nBad[1], nBad[2], nBad[3]);
            TGraphErrors gP, gB; // every track, the thin lines and dots keep them readable
            for (size_t i = 0; i < nAll; i++){
                gP.SetPoint((int)i, xs[i], ys[i]); gP.SetPointError((int)i, e1[i], f1[i]);
                gB.SetPoint((int)i, xs[i], ys[i]); gB.SetPointError((int)i, e2[i], f2[i]);
            }
            gP.SetMarkerStyle(20); gP.SetMarkerSize(0.02); gP.SetLineWidth(1); gP.SetLineColor(kGreen + 1); gP.SetMarkerColor(kGreen + 1);
            gB.SetMarkerStyle(20); gB.SetMarkerSize(0.02); gB.SetLineWidth(1); gB.SetLineColor(kBlue); gB.SetMarkerColor(kBlue);
            // two panels so the two bars do not hide each other: left the est n range (green), right |block - true pos| (blue), every track in both
            const float lineScaleOld = gStyle->GetLineScalePS(); gStyle->SetLineScalePS(0.1); // the pdf line width factor (default 3): thin bars, every one of the 10369 tracks has two
            std::vector<TH1D*> frames; // the axis frames of the pdfs below, deleted at the end
            { // printed check: how far apart the three angles of a CE track are, per block theta bin (deg): block - physics list, block - true position fit, true position fit - physics list; p50 / p90 / p99 of |difference|
                const double lo[7] = {0, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0};
                std::vector<double> v[6][6]; // bin, then phi: bp, bt, tp; theta: bp, bt, tp
                const auto wrap = [](double d){d = std::fmod(d, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; return std::fabs(d);};
                for (const Sel& q : s0){
                    if (q.cls != 0 || q.ceIdx < 0 || !std::isfinite(q.phN) || !std::isfinite(q.thN)) continue;
                    for (int k = 0; k < 6; k++) if (q.thDeg >= lo[k] && q.thDeg < lo[k + 1]){
                        v[k][0].push_back(wrap(q.ph - ce[1][q.ceIdx])); v[k][1].push_back(wrap(q.ph - q.phN)); v[k][2].push_back(wrap(q.phN - ce[1][q.ceIdx]));
                        v[k][3].push_back(std::fabs(q.thDeg - ce[2][q.ceIdx])); v[k][4].push_back(std::fabs(q.thDeg - q.thN)); v[k][5].push_back(std::fabs(q.thN - ce[2][q.ceIdx]));
                    }
                }
                const auto pc = [](std::vector<double>& x, double f){if (x.empty()) return 0.0; std::sort(x.begin(), x.end()); return x[(size_t)(f * (x.size() - 1))];};
                printf(">>> angle gaps of the CE tracks, |difference| p50 / p90 / p99 in degrees, per block theta bin\n>>>   bin: phi block-physics | phi block-truepos | phi truepos-physics || theta block-physics | theta block-truepos | theta truepos-physics\n");
                for (int k = 0; k < 6; k++){
                    printf(">>>   %.2f-%.2f n=%zu:", lo[k], lo[k + 1], v[k][0].size());
                    for (int c = 0; c < 6; c++) printf(" %.4g/%.4g/%.4g%s", pc(v[k][c], 0.5), pc(v[k][c], 0.9), pc(v[k][c], 0.99), c == 2 ? " ||" : " |");
                    printf("\n");
                }
            }
            { // printed check of the tail: the CE tracks with a true position fit - physics list gap of more than 20 deg in phi or 0.05 deg in theta against the others, per class: count, mean block theta, median est n range half width (phi deg, theta deg), share of tracks whose gap is inside the range, mean planes used, mean KE fraction
                struct Acc {size_t n = 0; double th = 0, nPl = 0, ke = 0; size_t inP = 0, inT = 0; std::vector<double> hP, hT, gP, gT;};
                Acc a[3]; // 0 all, 1 phi outliers, 2 theta outliers
                const auto wrap = [](double d){d = std::fmod(d, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; return std::fabs(d);};
                for (const Sel& q : s0){
                    if (q.cls != 0 || q.ceIdx < 0 || !std::isfinite(q.phN) || !std::isfinite(q.thN)) continue;
                    const double gP = wrap(q.phN - ce[1][q.ceIdx]), gT = std::fabs(q.thN - ce[2][q.ceIdx]), hP = q.h1 * kRad, hT = q.thHalf;
                    for (int c = 0; c < 3; c++) if (c == 0 || (c == 1 && gP > 20.0) || (c == 2 && gT > 0.05)){
                        a[c].n++; a[c].th += q.thDeg; a[c].nPl += q.rw->nPlanesUsed; a[c].ke += q.rw->zdcKEAllD; a[c].inP += gP <= hP; a[c].inT += gT <= hT;
                        a[c].hP.push_back(hP); a[c].hT.push_back(hT); a[c].gP.push_back(gP); a[c].gT.push_back(gT);
                    }
                }
                const auto med = [](std::vector<double>& x){if (x.empty()) return 0.0; std::sort(x.begin(), x.end()); return x[x.size() / 2];};
                const char* nm[3] = {"all CE tracks", "phi gap > 20 deg", "theta gap > 0.05 deg"};
                printf(">>> tail of the true position fit - physics list gap (CE tracks)\n");
                for (int c = 0; c < 3; c++){
                    const double n = std::max<size_t>(a[c].n, 1);
                    printf(">>>   %s: n=%zu, mean block theta %.3f, planes used %.2f, zdc KE %.0f MeV, range half width median phi %.3f deg theta %.5f deg, gap median phi %.3f deg theta %.5f deg, gap inside the range phi %.1f%% theta %.1f%%\n", nm[c], a[c].n, a[c].th / n, a[c].nPl / n, a[c].ke / n, med(a[c].hP), med(a[c].hT), med(a[c].gP), med(a[c].gT), 100.0 * a[c].inP / n, 100.0 * a[c].inT / n);
                }
            }
            { // printed check of the scatter idea: the gap against the CE vertex z (ce[6], mm). A CE deeper in the target leaves less material to scatter in only if the target is behind it, so the five equal count groups of fZ show whether the gap follows the vertex depth
                struct T {double fz, gP, gT;};
                std::vector<T> tv;
                const auto wrap = [](double d){d = std::fmod(d, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; return std::fabs(d);};
                for (const Sel& q : s0) if (q.cls == 0 && q.ceIdx >= 0 && std::isfinite(q.phN) && std::isfinite(q.thN)) tv.push_back({ce[6][q.ceIdx], wrap(q.phN - ce[1][q.ceIdx]), std::fabs(q.thN - ce[2][q.ceIdx])});
                std::sort(tv.begin(), tv.end(), [](const T& a, const T& b){return a.fz < b.fz;});
                printf(">>> gap against the CE vertex z (five equal count groups, CE tracks): fZ range mm | median phi gap deg | median theta gap deg | share with phi gap > 20 deg\n");
                for (int g = 0; g < 5; g++){
                    const size_t i0 = tv.size() * g / 5, i1 = tv.size() * (g + 1) / 5; if (i1 <= i0) continue;
                    std::vector<double> x, y; size_t big = 0;
                    for (size_t i = i0; i < i1; i++){x.push_back(tv[i].gP); y.push_back(tv[i].gT); big += tv[i].gP > 20.0;}
                    std::sort(x.begin(), x.end()); std::sort(y.begin(), y.end());
                    printf(">>>   fZ %.1f to %.1f: %.3f | %.5f | %.1f%%\n", tv[i0].fz, tv[i1 - 1].fz, x[x.size() / 2], y[y.size() / 2], 100.0 * big / (i1 - i0));
                }
            }
            { // printed list of the worst tracks: the 15 CE tracks at block theta above 0.3 deg with the largest phi gap (true position fit - physics list), to look at by event number
                struct W {double gP, gT; const Sel* q;};
                std::vector<W> wv;
                const auto wrap = [](double d){d = std::fmod(d, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; return std::fabs(d);};
                for (const Sel& q : s0) if (q.cls == 0 && q.ceIdx >= 0 && q.thDeg > 0.3 && std::isfinite(q.phN) && std::isfinite(q.thN)) wv.push_back({wrap(q.phN - ce[1][q.ceIdx]), q.thN - ce[2][q.ceIdx], &q});
                std::sort(wv.begin(), wv.end(), [](const W& a, const W& b){return a.gP > b.gP;});
                printf(">>> worst CE tracks at block theta > 0.3 deg by phi gap: event track | block theta, true pos theta, physics theta (deg) | block phi, true pos phi, physics phi (deg) | planes used, hit planes, tracker hits, recon tracks of the event | CE lab theta (rad), CE vertex z (mm)\n");
                for (size_t i = 0; i < wv.size() && i < 15; i++){
                    const Sel& q = *wv[i].q;
                    printf(">>>   %d %d | %.3f %.3f %.3f | %.1f %.1f %.1f | %d %d %d %d | %.5f %.1f\n", q.rw->eventID, q.rw->trackNo, q.thDeg, q.thN, ce[2][q.ceIdx], q.ph, q.phN, ce[1][q.ceIdx], q.rw->nPlanesUsed, q.rw->nPlanesHit, q.rw->nTrackerHits, q.rw->nRecoEv, ce[5][q.ceIdx], ce[6][q.ceIdx]);
                }
            }
            { // printed check of the neutron: the angle (deg) between the true neutron direction at the CE (CENDir) and the straight line from the beam origin to the CE vertex (fX, fY, fZ), which is what the est n frame assumes; all CE tracks against the tracks with a phi gap > 20 deg
                const auto wrap = [](double d){d = std::fmod(d, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; return std::fabs(d);};
                std::vector<double> ang[2];
                for (const Sel& q : s0){
                    if (q.cls != 0 || q.ceIdx < 0 || !std::isfinite(q.phN)) continue;
                    const double nx = ce[7][q.ceIdx], ny = ce[8][q.ceIdx], nz = ce[9][q.ceIdx], vx = ce[10][q.ceIdx], vy = ce[11][q.ceIdx], vz = ce[6][q.ceIdx];
                    const double dn = std::sqrt(nx * nx + ny * ny + nz * nz), dv = std::sqrt(vx * vx + vy * vy + vz * vz);
                    if (!(dn > 0) || !(dv > 0)) continue;
                    const double a = std::acos(std::min(1.0, std::max(-1.0, (nx * vx + ny * vy + nz * vz) / (dn * dv)))) * kRad;
                    ang[0].push_back(a); if (wrap(q.phN - ce[1][q.ceIdx]) > 20.0) ang[1].push_back(a);
                }
                const auto pc = [](std::vector<double>& x, double f){if (x.empty()) return 0.0; std::sort(x.begin(), x.end()); return x[(size_t)(f * (x.size() - 1))];};
                printf(">>> true neutron direction at the CE against the origin to vertex line (deg), p50 / p90 / p99\n");
                const char* nm[2] = {"all CE tracks", "phi gap > 20 deg"};
                for (int c = 0; c < 2; c++) printf(">>>   %s: n=%zu: %.5f / %.5f / %.5f\n", nm[c], ang[c].size(), pc(ang[c], 0.5), pc(ang[c], 0.9), pc(ang[c], 0.99));
            }
            { // printed check of the deflector: the CE neutron is the beam neutron itself (TrackID 1, CECreator primary) or a secondary neutron made by an earlier interaction (TrackID > 1). Share of secondaries and the phi gap > 20 deg share in each class
                const auto wrap = [](double d){d = std::fmod(d, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; return std::fabs(d);};
                size_t n[2] = {0, 0}, big[2] = {0, 0}, bigT[2] = {0, 0}; // 0 TrackID 1, 1 TrackID > 1; phi gap > 20 deg, theta gap > 0.05 deg
                std::vector<double> angT; // the angle of the true neutron to the origin to vertex line of the tracks with a theta gap > 0.05 deg
                for (const Sel& q : s0){
                    if (q.cls != 0 || q.ceIdx < 0 || !std::isfinite(q.phN) || !std::isfinite(q.thN)) continue;
                    const int c = ce[12][q.ceIdx] > 1.5 ? 1 : 0;
                    n[c]++; big[c] += wrap(q.phN - ce[1][q.ceIdx]) > 20.0;
                    if (std::fabs(q.thN - ce[2][q.ceIdx]) > 0.05){
                        bigT[c]++;
                        const double nx = ce[7][q.ceIdx], ny = ce[8][q.ceIdx], nz = ce[9][q.ceIdx], vx = ce[10][q.ceIdx], vy = ce[11][q.ceIdx], vz = ce[6][q.ceIdx];
                        const double dn = std::sqrt(nx * nx + ny * ny + nz * nz), dv = std::sqrt(vx * vx + vy * vy + vz * vz);
                        if (dn > 0 && dv > 0) angT.push_back(std::acos(std::min(1.0, std::max(-1.0, (nx * vx + ny * vy + nz * vz) / (dn * dv)))) * kRad);
                    }
                }
                std::sort(angT.begin(), angT.end());
                printf(">>> CE neutron class (TrackID 1 = the beam neutron, > 1 = a secondary neutron): TrackID 1: n=%zu, phi gap > 20 deg %.1f%%, theta gap > 0.05 deg %.1f%% | TrackID > 1: n=%zu, phi gap > 20 deg %.1f%%, theta gap > 0.05 deg %.1f%% | of the %zu phi tails %.1f%% and of the %zu theta tails %.1f%% are TrackID > 1 | theta tails: neutron to origin-vertex line median %.4f deg, p90 %.4f deg\n", n[0], n[0] ? 100.0 * big[0] / n[0] : 0.0, n[0] ? 100.0 * bigT[0] / n[0] : 0.0, n[1], n[1] ? 100.0 * big[1] / n[1] : 0.0, n[1] ? 100.0 * bigT[1] / n[1] : 0.0, big[0] + big[1], big[0] + big[1] ? 100.0 * big[1] / (big[0] + big[1]) : 0.0, bigT[0] + bigT[1], bigT[0] + bigT[1] ? 100.0 * bigT[1] / (bigT[0] + bigT[1]) : 0.0, angT.empty() ? 0.0 : angT[angT.size() / 2], angT.empty() ? 0.0 : angT[(size_t)(0.9 * (angT.size() - 1))]);
            }
            if (ceT->GetBranch("CEHistMaxDef")){ // printed check of the deflector (sims since the neutron history columns, 9stepping.cc): the earlier non-transport steps of the CE neutron. Share of CE tracks with at least one earlier step, the largest single step deflection of those, and per process of that largest step the share of tracks and its median deflection, for all CE tracks, the phi gap > 20 deg tails and the theta gap > 0.05 deg tails
                const auto hist = Columns(ceT, {"CEHistNElastic", "CEHistNOther", "CEHistMaxDef", "CEHistMaxDefZ", "CEHistMaxProc"}); // 0 hadElastic steps, 1 other steps, 2 largest step deflection (deg), 3 its z (mm), 4 its process
                const auto wrap = [](double d){d = std::fmod(d, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; return std::fabs(d);};
                const auto procName = [](int p){return p == 1 ? "hadElastic" : p == 2 ? "neutronInelastic" : p == 3 ? "nCapture" : "other";};
                struct H {size_t n = 0, nAny = 0; std::map<int, std::vector<double>> byProc; std::vector<double> allDef;};
                H hc[3]; // 0 all, 1 phi gap > 20 deg, 2 theta gap > 0.05 deg
                for (const Sel& q : s0){
                    if (q.cls != 0 || q.ceIdx < 0 || !std::isfinite(q.phN) || !std::isfinite(q.thN) || (size_t)q.ceIdx >= hist[0].size()) continue;
                    const bool any = hist[0][q.ceIdx] + hist[1][q.ceIdx] > 0.5;
                    const bool inC[3] = {true, wrap(q.phN - ce[1][q.ceIdx]) > 20.0, std::fabs(q.thN - ce[2][q.ceIdx]) > 0.05};
                    for (int c = 0; c < 3; c++){
                        if (!inC[c]) continue;
                        hc[c].n++; hc[c].nAny += any;
                        if (any){hc[c].allDef.push_back(hist[2][q.ceIdx]); hc[c].byProc[(int)std::lround(hist[4][q.ceIdx])].push_back(hist[2][q.ceIdx]);}
                    }
                }
                const char* nm[3] = {"all CE tracks", "phi gap > 20 deg", "theta gap > 0.05 deg"};
                printf(">>> CE neutron history (earlier non-transport steps of the CE neutron, CEHist columns)\n");
                for (int c = 0; c < 3; c++){
                    std::sort(hc[c].allDef.begin(), hc[c].allDef.end());
                    printf(">>>   %s: n=%zu, with an earlier step %.1f%%, largest deflection of those median %.4f deg p90 %.4f deg\n", nm[c], hc[c].n, hc[c].n ? 100.0 * hc[c].nAny / hc[c].n : 0.0,
                        hc[c].allDef.empty() ? 0.0 : hc[c].allDef[hc[c].allDef.size() / 2], hc[c].allDef.empty() ? 0.0 : hc[c].allDef[(size_t)(0.9 * (hc[c].allDef.size() - 1))]);
                    for (auto& kv : hc[c].byProc){
                        auto& v = kv.second; std::sort(v.begin(), v.end());
                        printf(">>>     largest step is %s: %zu tracks (%.1f%%), its deflection median %.4f deg\n", procName(kv.first), v.size(), 100.0 * v.size() / hc[c].n, v[v.size() / 2]);
                    }
                }
                { // the tails with no earlier step logged against the other CE tracks with none: what else moves the neutron? Per group: count, share of secondary neutrons (TrackID > 1), true neutron to origin-vertex line angle p50 / p90 (deg), median block theta (deg), median CE vertex z (mm)
                    struct G {size_t n = 0, sec = 0; std::vector<double> ang, th, vz, thP, tr;}; // thP physics theta (deg), tr the sideways shift of the true position fit angle from the physics angle, |phi gap| (rad) x physics theta (deg), beam neutrons only (TrackID 1)
                    G g[3]; // 0 phi tail no step, 1 theta tail no step, 2 no tail and no step
                    for (const Sel& q : s0){
                        if (q.cls != 0 || q.ceIdx < 0 || !std::isfinite(q.phN) || !std::isfinite(q.thN) || (size_t)q.ceIdx >= hist[0].size()) continue;
                        if (hist[0][q.ceIdx] + hist[1][q.ceIdx] > 0.5) continue;
                        const bool pT = wrap(q.phN - ce[1][q.ceIdx]) > 20.0, tT = std::fabs(q.thN - ce[2][q.ceIdx]) > 0.05;
                        const double nx = ce[7][q.ceIdx], ny = ce[8][q.ceIdx], nz = ce[9][q.ceIdx], vx = ce[10][q.ceIdx], vy = ce[11][q.ceIdx], vz = ce[6][q.ceIdx];
                        const double dn = std::sqrt(nx * nx + ny * ny + nz * nz), dv = std::sqrt(vx * vx + vy * vy + vz * vz);
                        const double a = dn > 0 && dv > 0 ? std::acos(std::min(1.0, std::max(-1.0, (nx * vx + ny * vy + nz * vz) / (dn * dv)))) * kRad : 0.0;
                        for (int k = 0; k < 3; k++) if ((k == 0 && pT) || (k == 1 && tT) || (k == 2 && !pT && !tT)){
                            g[k].n++; g[k].sec += ce[12][q.ceIdx] > 1.5; g[k].ang.push_back(a); g[k].th.push_back(q.thDeg); g[k].vz.push_back(vz);
                            if (ce[12][q.ceIdx] < 1.5){g[k].thP.push_back(ce[2][q.ceIdx]); g[k].tr.push_back(wrap(q.phN - ce[1][q.ceIdx]) / kRad * ce[2][q.ceIdx]);}
                        }
                    }
                    const auto md = [](std::vector<double>& x, double f){if (x.empty()) return 0.0; std::sort(x.begin(), x.end()); return x[(size_t)(f * (x.size() - 1))];};
                    const char* gn[3] = {"phi gap > 20 deg, no earlier step", "theta gap > 0.05 deg, no earlier step", "no tail, no earlier step"};
                    printf(">>> CE tracks with no earlier step logged\n");
                    for (int k = 0; k < 3; k++)
                        printf(">>>   %s: n=%zu, secondary neutron %.1f%%, neutron to origin-vertex line p50 %.5f p90 %.5f deg, block theta median %.3f deg, vertex z median %.1f mm | beam neutrons only (n=%zu): physics theta p10 / p50 / p90 %.3f / %.3f / %.3f deg, sideways shift phi gap x theta p50 / p90 %.4f / %.4f deg\n", gn[k], g[k].n, g[k].n ? 100.0 * g[k].sec / g[k].n : 0.0, md(g[k].ang, 0.5), md(g[k].ang, 0.9), md(g[k].th, 0.5), md(g[k].vz, 0.5), g[k].tr.size(), md(g[k].thP, 0.1), md(g[k].thP, 0.5), md(g[k].thP, 0.9), md(g[k].tr, 0.5), md(g[k].tr, 0.9));
                }
                { // why the tracks with an earlier step are so bad. The est n frame takes the neutron to fly along the origin to vertex line. After an earlier scatter it does not: the true neutron direction differs from that line by about the scatter deflection, so every proton angle is measured against an axis that is off by d (angle of the true neutron to the line, deg). When d is as big as the proton theta (typical 0.28 deg), theta and above all phi are wrong by order one.
                    // Model check: each track gets the same offset d at a random azimuth, est vector = physics vector + d in the plane of the sky (small angles), and the predicted phi / theta gaps are set against the measured ones, per physics theta bin
                    struct B {size_t n = 0, nPhi20 = 0; std::vector<double> d, defl, gP, gT, pP, pT; size_t pPhi20 = 0, pN = 0;};
                    const double tb[6] = {0.0, 0.05, 0.1, 0.2, 0.4, 10.0};
                    B bs[5], bc[5]; // bs: tracks with an earlier step, bc: the tracks without one and not secondary (control), per physics theta bin
                    std::mt19937 rng(12345); std::uniform_real_distribution<double> uni(0.0, 2.0 * TMath::Pi());
                    for (const Sel& q : s0){
                        if (q.cls != 0 || q.ceIdx < 0 || !std::isfinite(q.phN) || !std::isfinite(q.thN) || (size_t)q.ceIdx >= hist[0].size() || ce[12][q.ceIdx] > 1.5) continue;
                        const double thP = ce[2][q.ceIdx], phP = ce[1][q.ceIdx];
                        int b = -1; for (int i = 0; i < 5; i++) if (thP >= tb[i] && thP < tb[i + 1]) b = i;
                        if (b < 0) continue;
                        const bool step = hist[0][q.ceIdx] + hist[1][q.ceIdx] > 0.5;
                        const double nx = ce[7][q.ceIdx], ny = ce[8][q.ceIdx], nz = ce[9][q.ceIdx], vx = ce[10][q.ceIdx], vy = ce[11][q.ceIdx], vz = ce[6][q.ceIdx];
                        const double dn = std::sqrt(nx * nx + ny * ny + nz * nz), dv = std::sqrt(vx * vx + vy * vy + vz * vz);
                        const double d = dn > 0 && dv > 0 ? std::acos(std::min(1.0, std::max(-1.0, (nx * vx + ny * vy + nz * vz) / (dn * dv)))) * kRad : 0.0;
                        B& t = step ? bs[b] : bc[b];
                        const double gP = wrap(q.phN - phP), gT = std::fabs(q.thN - thP);
                        t.n++; t.nPhi20 += gP > 20.0; t.d.push_back(d); t.defl.push_back(hist[2][q.ceIdx]); t.gP.push_back(gP); t.gT.push_back(gT);
                        for (int r = 0; r < 20; r++){ // 20 random azimuths of the offset d
                            const double al = uni(rng), ex = thP * std::cos(phP / kRad) + d * std::cos(al), ey = thP * std::sin(phP / kRad) + d * std::sin(al);
                            const double pe = std::atan2(ey, ex) * kRad, pg = wrap(pe - phP), pt = std::fabs(std::hypot(ex, ey) - thP);
                            t.pP.push_back(pg); t.pT.push_back(pt); t.pPhi20 += pg > 20.0; t.pN++;
                        }
                    }
                    const auto m2 = [](std::vector<double>& x){if (x.empty()) return 0.0; std::sort(x.begin(), x.end()); return x[x.size() / 2];};
                    printf(">>> why the earlier step tracks are so bad: per physics theta bin, beam neutron CE tracks. measured | model (same offset d, random azimuth)\n");
                    for (int pass = 0; pass < 2; pass++){
                        printf(">>>   %s\n", pass == 0 ? "with an earlier step:" : "control, no earlier step:");
                        for (int i = 0; i < 5; i++){
                            B& t = pass == 0 ? bs[i] : bc[i];
                            if (t.n == 0) continue;
                            printf(">>>     theta %.2f to %.2f deg: n=%zu, d median %.4f deg, step deflection median %.4f deg | phi gap median %.2f deg, > 20 deg %.1f%%, theta gap median %.4f deg | model: phi gap median %.2f deg, > 20 deg %.1f%%, theta gap median %.4f deg\n", tb[i], tb[i + 1] > 5 ? 99.0 : tb[i + 1], t.n, m2(t.d), m2(t.defl), m2(t.gP), 100.0 * t.nPhi20 / t.n, m2(t.gT), m2(t.pP), t.pN ? 100.0 * t.pPhi20 / t.pN : 0.0, m2(t.pT));
                        }
                    }
                    // the neutron to line angle d against the step deflection and the scatter depth: d should be near deflection x z_scatter / z_vertex
                    std::vector<double> ratio, zr;
                    for (const Sel& q : s0){
                        if (q.cls != 0 || q.ceIdx < 0 || (size_t)q.ceIdx >= hist[0].size() || ce[12][q.ceIdx] > 1.5 || hist[0][q.ceIdx] + hist[1][q.ceIdx] < 0.5 || !(hist[2][q.ceIdx] > 0)) continue;
                        const double nx = ce[7][q.ceIdx], ny = ce[8][q.ceIdx], nz = ce[9][q.ceIdx], vx = ce[10][q.ceIdx], vy = ce[11][q.ceIdx], vz = ce[6][q.ceIdx];
                        const double dn = std::sqrt(nx * nx + ny * ny + nz * nz), dv = std::sqrt(vx * vx + vy * vy + vz * vz);
                        if (!(dn > 0) || !(dv > 0)) continue;
                        ratio.push_back(std::acos(std::min(1.0, std::max(-1.0, (nx * vx + ny * vy + nz * vz) / (dn * dv)))) * kRad / hist[2][q.ceIdx]);
                        zr.push_back((vz - hist[3][q.ceIdx]) / 1000.0);
                    }
                    printf(">>>   step tracks: neutron to line angle / largest step deflection median %.3f (n=%zu); CE vertex minus scatter z median %.2f m\n", m2(ratio), ratio.size(), m2(zr));
                }
            }
            { // printed count of the CE tracks with a large percent error of the block angle against the physics list angle (the angle the CE really has): theta |block - physics| / physics, phi |block - physics| (wrapped) / block phi as in dphi_percent.pdf. At least 20, 50 and 80 percent, with how many of those have an earlier neutron step logged (CEHist columns, - if the run has none)
                const auto wrapD = [](double d){d = std::fmod(d, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; return std::fabs(d);};
                const bool hasH = ceT->GetBranch("CEHistMaxDef") != nullptr;
                std::vector<std::vector<double>> hh; if (hasH) hh = Columns(ceT, {"CEHistNElastic", "CEHistNOther"});
                const double lim[3] = {20.0, 50.0, 80.0};
                size_t n = 0, nT[3] = {0, 0, 0}, nP[3] = {0, 0, 0}, nTh[3] = {0, 0, 0}, nPh[3] = {0, 0, 0}, nEither80 = 0;
                for (const Sel& q : s0){
                    if (q.cls != 0 || q.ceIdx < 0 || !(ce[2][q.ceIdx] > 0) || !(q.ph > 0)) continue;
                    n++;
                    const double pT = 100.0 * std::fabs(q.thDeg - ce[2][q.ceIdx]) / ce[2][q.ceIdx], pP = 100.0 * wrapD(q.ph - ce[1][q.ceIdx]) / q.ph;
                    const bool step = hasH && (size_t)q.ceIdx < hh[0].size() && hh[0][q.ceIdx] + hh[1][q.ceIdx] > 0.5;
                    for (int k = 0; k < 3; k++){nT[k] += pT >= lim[k]; nP[k] += pP >= lim[k]; nTh[k] += pT >= lim[k] && step; nPh[k] += pP >= lim[k] && step;}
                    nEither80 += pT >= 80.0 || pP >= 80.0;
                }
                printf(">>> large percent error of block against physics list angle, %zu CE tracks (theta: %% of physics theta, phi: %% of block phi)\n", n);
                for (int k = 0; k < 3; k++)
                    printf(">>>   >= %.0f%%: theta %zu (%.1f%%, %s of them with an earlier step), phi %zu (%.1f%%, %s of them with an earlier step)\n", lim[k], nT[k], n ? 100.0 * nT[k] / n : 0.0, hasH ? std::to_string(nTh[k]).c_str() : "-", nP[k], n ? 100.0 * nP[k] / n : 0.0, hasH ? std::to_string(nPh[k]).c_str() : "-");
                printf(">>>   theta or phi >= 80%%: %zu (%.1f%%)\n", nEither80, n ? 100.0 * nEither80 / n : 0.0);
            }
            // track_points_block.pdf: the same plot with only the measurement miss as the bar, |block - true position fit| of the track (no est n range): phi horizontal, theta vertical
            gB.SetLineColor(kBlue); gB.SetMarkerColor(kBlue);
            TCanvas cB("cBlockOnly", "block minus true position of every track", 1000, 650);
            cB.SetLeftMargin(0.1); cB.SetRightMargin(0.03); cB.SetTopMargin(0.24); cB.SetBottomMargin(0.12);
            TH1D hB("hBlockOnly", "", 10, kBlockPhiLo, kBlockPhiHi);
            hB.SetStats(0); hB.SetTitle(";block #phi (degrees);block #theta (degrees)");
            hB.SetMinimum(0.0); hB.SetMaximum(1.0);
            hB.Draw("axis");
            { // per track: a blue line from the physics list angle (blue dot, CE truth in the neutron frame) to the block angle (black dot, est n frame), same tracks as the other pdfs that have a CE truth row
                TGraph gBlk, gPhy; TLine ln; ln.SetLineColor(kBlue); ln.SetLineWidth(1);
                for (const Sel& q : s0){
                    if (q.cls != 0 || q.ceIdx < 0) continue;
                    double dp = std::fmod(q.ph - ce[1][q.ceIdx], 360.0); if (dp > 180) dp -= 360; if (dp < -180) dp += 360; // block minus physics list, wrapped, so the line is the short way round
                    const double xP = q.ph - dp, yP = ce[2][q.ceIdx];
                    { // the line clipped to the frame (phi kBlockPhiLo to kBlockPhiHi, theta 0 to 1), Liang-Barsky
                        double t0 = 0.0, t1 = 1.0; const double dx = q.ph - xP, dy = q.thDeg - yP;
                        const double pq[4][2] = {{-dx, xP - kBlockPhiLo}, {dx, kBlockPhiHi - xP}, {-dy, yP - 0.0}, {dy, 1.0 - yP}};
                        bool vis = true;
                        for (const auto& e : pq){
                            if (e[0] == 0.0){if (e[1] < 0.0) vis = false;}
                            else {const double r = e[1] / e[0]; if (e[0] < 0.0) t0 = std::max(t0, r); else t1 = std::min(t1, r);}
                        }
                        if (vis && t0 < t1) ln.DrawLine(xP + t0 * dx, yP + t0 * dy, xP + t1 * dx, yP + t1 * dy);
                    }
                    if (xP >= kBlockPhiLo && xP <= kBlockPhiHi && yP >= 0.0 && yP <= 1.0) gPhy.SetPoint(gPhy.GetN(), xP, yP);
                    gBlk.SetPoint(gBlk.GetN(), q.ph, q.thDeg);
                }
                gPhy.SetMarkerStyle(20); gPhy.SetMarkerSize(0.45); gPhy.SetMarkerColor(kBlue); gPhy.Draw("P same");
                gBlk.SetMarkerStyle(20); gBlk.SetMarkerSize(0.45); gBlk.SetMarkerColor(kBlack); gBlk.Draw("P same");
            }
            TLatex tb; tb.SetNDC(); tb.SetTextSize(0.03);
            tb.DrawLatex(0.12, 0.95, "CE recon tracks, total recon 8_megaCutTube");
            tb.DrawLatex(0.12, 0.91, "KE 90%, #theta 0 to 1 deg, no other hit on own planes, 3+ planes,");
            tb.DrawLatex(0.12, 0.87, "tube radius cut");
            tb.DrawLatex(0.12, 0.83, Form("all %zu tracks", nAll));
            tb.SetTextSize(0.04);
            tb.DrawLatex(0.12, 0.78, "black block angle, blue physics list angle, blue line between");
            cB.Print((dir + "/track_points_block.pdf").c_str());
            // track_points_range.pdf: the same plot with only the est n range as the bar : half width of the phi range horizontal, of the theta range vertical
            TCanvas cG("cRangeOnly", "est n range of every track", 1000, 650);
            cG.SetLeftMargin(0.1); cG.SetRightMargin(0.03); cG.SetTopMargin(0.24); cG.SetBottomMargin(0.12);
            TH1D hG("hRangeOnly", "", 10, kBlockPhiLo, kBlockPhiHi);
            hG.SetStats(0); hG.SetTitle(";block #phi (degrees);block #theta (degrees)");
            hG.SetMinimum(0.0); hG.SetMaximum(1.0);
            hG.Draw("axis");
            gP.Draw("PZ same");
            TLatex tg; tg.SetNDC(); tg.SetTextSize(0.03);
            tg.DrawLatex(0.12, 0.95, "CE recon tracks, total recon 8_megaCutTube");
            tg.DrawLatex(0.12, 0.91, "KE 90%, #theta 0 to 1 deg, no other hit on own planes, 3+ planes,");
            tg.DrawLatex(0.12, 0.87, "tube radius cut");
            tg.DrawLatex(0.12, 0.83, Form("all %zu tracks", nAll));
            tg.SetTextSize(0.04);
            tg.DrawLatex(0.12, 0.78, "est n range half width only, horizontal bar #phi, vertical #theta");
            cG.Print((dir + "/track_points_range.pdf").c_str());
            gStyle->SetLineScalePS(lineScaleOld);
            for (TH1D* h : frames) delete h;
        }
    }
    // the tracks of the baseline sample for PhiErrFits.h (chi2_2d.pdf and avgcos_fit.pdf): block phi and theta, A, est n range half width, |block phi - true position fit phi| (rad), est n phi - true n phi of the CE recon tracks
    std::vector<PhiTrackIn> phiTrk;
    for (const Sel& q : s0){
        double b = 0;
        if (std::isfinite(q.phN)){double d = std::fmod(q.ph - q.phN, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; b = std::fabs(d) / kRad;}
        const bool hasT = q.cls == 0 && q.ceIdx >= 0;
        phiTrk.push_back({q.ph, q.thDeg, q.a, q.h1, b, hasT ? q.ph - ce[1][q.ceIdx] : 0.0, hasT});
    }
    const std::string phiCuts = "all recon tracks, 8_megaCutTube, KE 90%, #theta 0 to 1 deg, no other hit on own planes, 3+ planes, tube radius cut";
    { // chi2_2d.pdf: the chi2 fit of the counts in cells of phi and theta (PhiErrFits.h)
        const PhiPagesOut c2 = Chi2CellPages(phiTrk, dir + "/chi2_2d.pdf", phiCuts, A, B.a.Err(), pTrue, dSyst);
        csvRows.clear();
        rowE("P_chi2_2d", "P", c2.p, c2.err, "chi2 fit in 36 phi bins, one N_0 and A_avg, effective variance with the horizontal bar of each bin"); row("P_chi2_2d", "chi2", c2.chi2); row("P_chi2_2d", "ndf", c2.ndf); row("P_chi2_2d", "pull", c2.pull);
        { std::ofstream o(dir + "/P_result.csv", std::ios::app); o << csvRows; }
    }
    { // unbinned_vs_chi2.pdf: the unbinned fit (no bins, so the same on every page) against the chi2 fit of the counts in 12, 18, 36 and 72 phi bins, and a last page with P of the chi2 fit against the number of bins.
        // The chi2 fit is the one of chi2_xerr.pdf (N_j = N_0 + c cos x_j with c = N_0 P A_avg, A_avg of A_table.md, every bin with its own horizontal bar, effective variance), here for every number of bins.
        // The unbinned curve is the same modulation, N / bins (1 + P_raw A_avg cos phi) with the P of the unbinned fit before its D correction, so it only moves with the bin width, not with the fit.
        const std::vector<int> nbs = {12, 18, 36, 72};
        const double a0 = A;
        const auto width68 = [](std::vector<double> v){if (v.empty()) return 0.0; std::sort(v.begin(), v.end()); return v[std::min(v.size() - 1, (size_t)(0.68 * v.size()))];};
        std::vector<double> dAllU;
        for (const Sel& q : s0) if (q.cls == 0 && q.ceIdx >= 0){
            double d = std::fmod(q.ph - ce[1][q.ceIdx], 360.0); if (d > 180) d -= 360; if (d < -180) d += 360;
            dAllU.push_back(std::fabs(d));
        }
        const double wAllU = width68(dAllU);
        struct Pg {int nb = 0; std::vector<double> cnt, sx; double c0 = 0, c1 = 0, p = 0, err = 0, chi2 = 0, nEnt = 0; int ndf = 0;};
        std::vector<Pg> pg;
        const auto fitBins = [&](int nb){
            Pg g; g.nb = nb; g.cnt.assign(nb, 0.0); g.sx.assign(nb, 0.0);
            const double w = (kBlockPhiHi - kBlockPhiLo) / nb;
            std::vector<std::vector<double>> dB(nb);
            for (const Sel& q : s0){
                const int j = (int)std::floor((q.ph - kBlockPhiLo) / w);
                if (j < 0 || j >= nb) continue;
                g.cnt[j]++; g.nEnt++;
                if (q.cls == 0 && q.ceIdx >= 0){
                    double d = std::fmod(q.ph - ce[1][q.ceIdx], 360.0); if (d > 180) d -= 360; if (d < -180) d += 360;
                    dB[j].push_back(std::fabs(d));
                }
            }
            std::vector<double> cbv(nb), sjv(nb);
            for (int j = 0; j < nb; j++){
                g.sx[j] = dB[j].size() >= 3 ? width68(dB[j]) : wAllU;
                const double lo = (kBlockPhiLo + j * w) / kRad, hi = (kBlockPhiLo + (j + 1) * w) / kRad;
                cbv[j] = (std::sin(hi) - std::sin(lo)) / (hi - lo); sjv[j] = std::sin(0.5 * (lo + hi));
            }
            g.c0 = g.nEnt / nb; g.c1 = g.c0 * 0.5 * a0;
            double s00 = 0, s01 = 0, s11 = 0;
            for (int it = 0; it < 50; it++){
                s00 = s01 = s11 = 0; double t0 = 0, t1 = 0;
                for (int j = 0; j < nb; j++){
                    const double sl = -g.c1 * sjv[j], sg = g.sx[j] / kRad, v = std::max(g.cnt[j], 1.0) + sl * sl * sg * sg, wt = 1.0 / v;
                    s00 += wt; s01 += wt * cbv[j]; s11 += wt * cbv[j] * cbv[j]; t0 += wt * g.cnt[j]; t1 += wt * g.cnt[j] * cbv[j];
                }
                const double det = s00 * s11 - s01 * s01;
                const double n0 = (t0 * s11 - t1 * s01) / det, n1 = (t1 * s00 - t0 * s01) / det;
                const bool done = std::fabs(n1 - g.c1) < 1e-9 * std::fabs(g.c0) && std::fabs(n0 - g.c0) < 1e-9 * std::fabs(g.c0);
                g.c0 = n0; g.c1 = n1;
                if (done) break;
            }
            const double det = s00 * s11 - s01 * s01;
            g.p = g.c1 / (a0 * g.c0);
            const double v00 = s11 / det, v11 = s00 / det, v01 = -s01 / det, j0 = -g.c1 / (a0 * g.c0 * g.c0), j1 = 1.0 / (a0 * g.c0);
            g.err = std::sqrt(j0 * j0 * v00 + j1 * j1 * v11 + 2 * j0 * j1 * v01);
            for (int j = 0; j < nb; j++){
                const double sl = -g.c1 * sjv[j], sg = g.sx[j] / kRad, v = std::max(g.cnt[j], 1.0) + sl * sl * sg * sg, r = g.cnt[j] - (g.c0 + g.c1 * cbv[j]);
                g.chi2 += r * r / v;
            }
            g.ndf = nb - 2;
            return g;
        };
        for (const int nb : nbs){
            const Pg g = fitBins(nb);
            printf(">>> unbinned vs chi2, %d bins, chi2 fit P = %.4f +- %.4f, chi2 / ndf = %.1f / %d; unbinned P = %.4f +- %.4f\n", nb, g.p, g.err, g.chi2, g.ndf, u.p, u.errFit);
            pg.push_back(g);
        }
        std::vector<Pg> scan; // the chi2 fit at every 5th number of bins, 5 to 360, for the last page
        for (int nbs5 = 5; nbs5 <= 360; nbs5 += 5) scan.push_back(fitBins(nbs5));
        TCanvas cU("cUnb", "unbinned fit against chi2 fit", 1000, 600);
        const std::string pdfU = dir + "/unbinned_vs_chi2.pdf";
        for (size_t k = 0; k < pg.size(); k++){
            const Pg& g = pg[k];
            cU.Clear(); cU.SetRightMargin(0.25); cU.SetTopMargin(0.2);
            const double w = (kBlockPhiHi - kBlockPhiLo) / g.nb;
            TH1D hU("hUnb", "", g.nb, kBlockPhiLo, kBlockPhiHi);
            double yT = 0;
            for (int j = 0; j < g.nb; j++){hU.SetBinContent(j + 1, g.cnt[j]); hU.SetBinError(j + 1, std::sqrt(std::max(g.cnt[j], 1.0))); yT = std::max(yT, g.cnt[j] + std::sqrt(std::max(g.cnt[j], 1.0)));}
            hU.SetStats(0); hU.SetLineColor(CbCE()); hU.SetLineWidth(1);
            hU.SetTitle(";#phi est n frame (degrees);Count"); hU.SetMinimum(0); hU.SetMaximum(1.1 * yT);
            hU.Draw("HIST E");
            const double nMean = g.nEnt / g.nb;
            TF1 fUn("fUnb", "[0] * (1 + [1] * [2] * cos(x * TMath::Pi() / 180))", kBlockPhiLo, kBlockPhiHi);
            fUn.SetParameters(nMean, u.pRaw, A); fUn.SetLineColor(kBlue); fUn.SetLineWidth(3); fUn.SetLineStyle(2); fUn.Draw("same");
            TF1 fCh("fChiU", "[0] + [1] * cos(x * TMath::Pi() / 180)", kBlockPhiLo, kBlockPhiHi);
            fCh.SetParameters(g.c0, g.c1); fCh.SetLineColor(kBlack); fCh.SetLineWidth(3); fCh.Draw("same");
            TLine mU(kBlockPhiLo, nMean, kBlockPhiHi, nMean); mU.SetLineStyle(3); mU.SetLineWidth(2); mU.Draw("same");
            TLatex tU; tU.SetNDC(); tU.SetTextSize(0.028);
            tU.DrawLatex(0.13, 0.955, Form("unbinned fit (blue, the same on every page) against #chi^{2} fit (black), %d bins of %.1f deg", g.nb, w));
            tU.DrawLatex(0.13, 0.92, Form("A_{avg} = %.5f #pm %.5f, all recon tracks, 8_megaCutTube, KE 90%%, #theta 0 to 1 deg, no other hit on own planes, 3+ planes, tube radius cut", A, B.a.Err()));
            tU.DrawLatex(0.13, 0.885, Form("#bf{#chi^{2} fit P = %.3f #pm %.3f (stat) #pm %.3f (syst)}, #chi^{2} / ndf = %.1f / %d", g.p, g.err, dSyst, g.chi2, g.ndf));
            tU.DrawLatex(0.13, 0.85, Form("#bf{unbinned P = %.3f #pm %.3f (stat) #pm %.3f (syst)}, the same syst on both: A, #theta range and smear, beam, #phi range", u.p, u.errFit, dSyst));
            TPaveText bx(0.76, 0.5, 0.995, 0.83, "NDC"); bx.SetFillColor(0); bx.SetBorderSize(1); bx.SetTextAlign(12); bx.SetTextSize(0.026);
            bx.AddText("#bf{Fit results}");
            bx.AddText(Form("Entries  %.0f", g.nEnt)); bx.AddText(Form("Bins  %d", g.nb)); bx.AddText(Form("N0 (mean per bin)  %.1f", nMean));
            bx.AddText(Form("#chi^{2} P  %.4f #pm %.4f", g.p, g.err)); bx.AddText(Form("#chi^{2} / ndf  %.1f / %d", g.chi2, g.ndf));
            bx.AddText(Form("unbinned P  %.4f #pm %.4f", u.p, u.errFit)); bx.AddText(Form("syst (both)  %.4f", dSyst)); bx.AddText(Form("A  %.4f #pm %.4f", A, B.a.Err()));
            bx.Draw();
            cU.Print((pdfU + (k == 0 ? "(" : "")).c_str());
        }
        // last page: P of the chi2 fit against the number of bins, the unbinned P as a line with its error band
        cU.Clear(); cU.SetLogx(0); cU.SetRightMargin(0.03); cU.SetTopMargin(0.17); // last page, linear x
        TH1D hS2("hUnbS", "", 10, 0, 370);
        hS2.SetStats(0); hS2.SetTitle(";number of #phi bins of the #chi^{2} fit (a fit every 5 bins, 5 to 360);P"); hS2.SetMinimum(0.0); hS2.SetMaximum(1.0); hS2.Draw("axis");
        const double totU = std::sqrt(u.errFit * u.errFit + dSyst * dSyst);
        TBox bandT(0, u.p - totU, 370, u.p + totU); bandT.SetFillColorAlpha(kBlue, 0.08); bandT.SetLineColor(0); bandT.Draw("same");
        TBox band(0, u.p - u.errFit, 370, u.p + u.errFit); band.SetFillColorAlpha(kBlue, 0.2); band.SetLineColor(0); band.Draw("same");
        TLine lU(0, u.p, 370, u.p); lU.SetLineColor(kBlue); lU.SetLineWidth(2); lU.SetLineStyle(2); lU.Draw("same");
        TLine lTr(0, pTrue, 370, pTrue); lTr.SetLineColor(kGreen + 2); lTr.SetLineWidth(2); lTr.Draw("same");
        TGraphErrors gS2((int)scan.size()), gS3((int)scan.size()); // gS3: the same points with stat and syst in quadrature
        for (size_t k = 0; k < scan.size(); k++){const double wdt = scan[k].nb; gS2.SetPoint((int)k, wdt, scan[k].p); gS2.SetPointError((int)k, 0, scan[k].err); gS3.SetPoint((int)k, wdt, scan[k].p); gS3.SetPointError((int)k, 0, std::hypot(scan[k].err, dSyst));}
        gS3.SetMarkerStyle(1); gS3.SetLineWidth(1); gS3.SetLineColor(kGray + 2); gS3.Draw("PZ same");
        gS2.SetMarkerStyle(20); gS2.SetMarkerSize(0.6); gS2.SetLineWidth(1); gS2.Draw("P same");
        TLegend lgU(0.45, 0.14, 0.97, 0.3); lgU.SetTextSize(0.028); lgU.SetBorderSize(1);
        lgU.AddEntry(&gS2, "#chi^{2} fit, stat error", "pl"); lgU.AddEntry(&lU, "unbinned fit, dark band stat, light band stat + syst", "l"); lgU.AddEntry(&lTr, "true P", "l"); lgU.Draw();
        TLatex tS; tS.SetNDC(); tS.SetTextSize(0.028);
        tS.DrawLatex(0.13, 0.955, "P of the #chi^{2} fit with every bin a horizontal bar, against the number of #phi bins; the unbinned fit has no bins");
        tS.DrawLatex(0.13, 0.92, "all recon tracks, 8_megaCutTube, KE 90%, #theta 0 to 1 deg, no other hit on own planes, 3+ planes, tube radius cut");
        cU.Print((pdfU + ")").c_str());
    }
    { // dphi_dist.pdf: the miss of every CE recon track of the fit sample, delta phi = est n frame phi - true n frame phi (deg, wrapped to +-180), the distribution the dilution and the horizontal bars come from. Page 1 all, log scale, page 2 zoom.
        std::vector<double> dv;
        for (const Sel& q : s0) if (q.cls == 0 && q.ceIdx >= 0){double d = std::fmod(q.ph - ce[1][q.ceIdx], 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; dv.push_back(d);}
        const size_t nD = dv.size();
        std::vector<double> ad(nD);
        for (size_t i = 0; i < nD; i++) ad[i] = std::fabs(dv[i]);
        std::sort(ad.begin(), ad.end());
        const MeanErr mD2 = Stats(dv);
        size_t nBig = 0; for (const double x : ad) if (x > 30.0) nBig++;
        const double w68d = nD ? ad[std::min(nD - 1, (size_t)(0.68 * nD))] : 0.0, medD = nD ? ad[nD / 2] : 0.0;
        printf(">>> delta phi, %zu CE recon tracks, mean %+.3f, median |d| %.3f, 68%% |d| %.3f, |d| > 30 deg %.1f%%\n", nD, mD2.mean, medD, w68d, nD ? 100.0 * nBig / nD : 0.0);
        TCanvas cD("cDphi", "delta phi", 1000, 600);
        cD.SetTopMargin(0.17); cD.SetRightMargin(0.03);
        const std::string pdfD = dir + "/dphi_dist.pdf";
        // pages 3 to 6 in the style of pages 1 and 2: the block miss (block phi - true position fit phi, est n frame, 7_blockDiff_phi, signed) on all and zoomed, then the combined horizontal bar (est n range and block miss in quadrature)
        // (c = sqrt(est n range half width^2 + (block phi - true position fit phi)^2), a size, so 0 to lim only) on all and zoomed. One value per CE recon track.
        std::vector<double> vBlk, vBar, vRng;
        for (const Sel& q : s0) if (q.cls == 0 && q.ceIdx >= 0 && std::isfinite(q.phN)){
            double b = std::fmod(q.ph - q.phN, 360.0); if (b > 180) b -= 360; if (b < -180) b += 360;
            const double c = std::hypot(q.h1 * 180 / TMath::Pi(), b);
            vBlk.push_back(std::fabs(b)); vBar.push_back(c); vRng.push_back(q.h1 * 180 / TMath::Pi());
        }
        size_t pgNo = 0;
        const auto dphiPage = [&](const std::vector<double>& v, double lim, int nbn, bool logy, const char* what, const char* xlab, bool last, size_t nTr, int col, bool posOnly = false){
            TH1D h("hDphiPg", "", posOnly ? nbn / 2 : nbn, posOnly ? 0.0 : -lim, lim); // posOnly, the bar is a size and has no sign: 0 to lim
            std::vector<double> av(v.size());
            size_t nBeyond = 0;
            for (size_t i = 0; i < v.size(); i++){h.Fill(v[i]); av[i] = std::fabs(v[i]); if (av[i] > 30.0) nBeyond++;}
            std::sort(av.begin(), av.end());
            const MeanErr mv = Stats(v);
            const double w68 = av.empty() ? 0.0 : av[std::min(av.size() - 1, (size_t)(0.68 * av.size()))], md = av.empty() ? 0.0 : av[av.size() / 2];
            h.SetStats(0); h.SetLineColor(col); h.SetLineWidth(2); // blue for the block, red for the combined bar, orange (CE colour) for est n - true n on pages 1 and 2
            h.SetTitle(Form(";%s;%s", xlab, "tracks"));
            cD.Clear(); cD.SetLogy(logy);
            if (logy){h.SetMinimum(0.5); h.SetMaximum(3 * h.GetMaximum());} else {h.SetMinimum(0); h.SetMaximum(1.2 * h.GetMaximum());}
            h.Draw("HIST E");
            TLatex tp; tp.SetNDC(); tp.SetTextSize(0.028);
            tp.DrawLatex(0.12, 0.955, Form("%s, %s of %zu CE recon tracks", what, lim < 100 ? Form(posOnly ? "zoom 0 to %.0f deg" : "zoom #pm%.0f deg", lim) : "distribution", nTr));
            tp.DrawLatex(0.12, 0.92, "total recon 8_megaCutTube: KE 90%, #theta 0 to 1 deg, no other hit on own planes, 3+ planes, tube radius cut");
            tp.DrawLatex(0.12, 0.885, Form("mean %+.2f deg, median |#Delta#phi| %.2f deg, 68%% of the values within %.2f deg, %.1f%% beyond 30 deg", mv.mean, md, w68, v.empty() ? 0.0 : 100.0 * nBeyond / v.size()));
            cD.Print((pdfD + (pgNo++ == 0 ? "(" : "") + (last ? ")" : "")).c_str());
        };
        dphiPage(vRng, 180.0, 360, true, "the est n range half width (phiRelNDHalf)", "the est n frame #phi range of the track, #Delta#phi (degrees)", false, vBlk.size(), kGreen + 2, true);
        dphiPage(vRng, 5.0, 100, false, "the est n range half width (phiRelNDHalf)", "the est n frame #phi range of the track, #Delta#phi (degrees)", false, vBlk.size(), kGreen + 2, true);
        dphiPage(vBlk, 180.0, 360, true, "the block miss, |block #phi #minus true position fit #phi|", "|block #phi #minus true position fit #phi| of the track, #Delta#phi (degrees)", false, vBlk.size(), kBlue, true);
        dphiPage(vBlk, 5.0, 100, false, "the block miss, |block #phi #minus true position fit #phi|", "|block #phi #minus true position fit #phi| of the track, #Delta#phi (degrees)", false, vBlk.size(), kBlue, true);
        dphiPage(vBar, 180.0, 360, true, "the combined bar (est n range and block miss in quadrature)", "the bar of the track, #Delta#phi (degrees)", false, vBlk.size(), kRed + 1, true);
        dphiPage(vBar, 5.0, 100, false, "the combined bar (est n range and block miss in quadrature)", "the bar of the track, #Delta#phi (degrees)", true, vBlk.size(), kRed + 1, true);
    }
    { // delta_profiles.pdf: the mean miss of the CE recon tracks of the fit sample (evClass 0, with a CE truth row) against the est n frame theta and phi, 2 x 2: mean delta phi and mean delta theta (est n frame minus true n frame, delta phi wrapped to +-180)
      // against theta (top row) and against phi (bottom row). Error bars: the error of the mean in each bin. The x value is the est n frame angle of the track (what the fit uses).
        for (int useTrue = 0; useTrue < 2; useTrue++){ // page 1: against the est n frame angle (what the fit uses); page 2: against the true n frame angle (the cuts still act on the est angles, so the bins near the theta cut are sculpted by it)
        const char* xs = useTrue ? "true position fit" : "block";
        TProfile pDpTh("pDpTh", Form(";%s #theta (degrees);mean #Delta#phi (degrees)", xs), 50, 0.0, base.thHi), pDtTh("pDtTh", Form(";%s #theta (degrees);mean #Delta#theta (degrees)", xs), 50, 0.0, base.thHi);
        TProfile pDpPh("pDpPh", Form(";%s #phi (degrees);mean #Delta#phi (degrees)", xs), 72, kBlockPhiLo, kBlockPhiHi), pDtPh("pDtPh", Form(";%s #phi (degrees);mean #Delta#theta (degrees)", xs), 72, kBlockPhiLo, kBlockPhiHi);
        size_t nPr = 0;
        for (const Sel& q : s0) if (q.cls == 0 && std::isfinite(q.phN) && std::isfinite(q.thN)){ // the true angle is the true position fit (phiRelN, thetaRelN), not the physics list angle
            double dp = std::fmod(q.ph - q.phN, 360.0); if (dp > 180) dp -= 360; if (dp < -180) dp += 360;
            const double dt = q.thDeg - q.thN;
            const double xTh = useTrue ? q.thN : q.thDeg, xPh = useTrue ? std::fmod(std::fmod(q.phN, 360.0) + 360.0, 360.0) : q.ph;
            pDpTh.Fill(xTh, dp); pDtTh.Fill(xTh, dt); pDpPh.Fill(xPh, dp); pDtPh.Fill(xPh, dt); nPr++;
        }
        TCanvas cP("cDprof", "delta profiles", 1200, 1700);
        cP.Divide(2, 4);
        TProfile* pr[4] = {&pDpTh, &pDtTh, &pDpPh, &pDtPh};
        TLine zl[4];
        // rows 3 and 4: the spread, the standard deviation of the miss in each bin. It is the size of the error; the mean in rows 1 and 2 is its bias (+ and - misses cancel in it).
        TH1D* hSd[4];
        for (int k = 0; k < 4; k++){
            TProfile* cs = static_cast<TProfile*>(pr[k]->Clone(Form("cs%d_%d", k, useTrue))); cs->SetErrorOption("s"); // error option s: GetBinError is the standard deviation of the bin
            hSd[k] = new TH1D(Form("hSd%d_%d", k, useTrue), "", pr[k]->GetNbinsX(), pr[k]->GetXaxis()->GetXmin(), pr[k]->GetXaxis()->GetXmax()); hSd[k]->SetDirectory(nullptr);
            for (int b = 1; b <= pr[k]->GetNbinsX(); b++){hSd[k]->SetBinContent(b, cs->GetBinError(b)); hSd[k]->SetBinError(b, 0.0);}
            hSd[k]->GetXaxis()->SetTitle(pr[k]->GetXaxis()->GetTitle()); hSd[k]->GetYaxis()->SetTitle(Form("std dev of #Delta%s (degrees)", k % 2 == 0 ? "#phi" : "#theta"));
            delete cs;
        }
        for (int g = 0; g < 2; g++){ // g 0: delta phi (profiles 0 and 2), g 1: delta theta (1 and 3): the two plots of one quantity share the y range, the mean rows and the std dev rows each
            double lo = 1e30, hi = -1e30, hs = 0;
            for (int k = g; k < 4; k += 2) for (int b = 1; b <= pr[k]->GetNbinsX(); b++) if (pr[k]->GetBinEntries(b) > 0){
                lo = std::min(lo, pr[k]->GetBinContent(b) - pr[k]->GetBinError(b)); hi = std::max(hi, pr[k]->GetBinContent(b) + pr[k]->GetBinError(b)); hs = std::max(hs, hSd[k]->GetBinContent(b));
            }
            if (!(hi > lo)) continue;
            const double mg = 0.1 * (hi - lo);
            for (int k = g; k < 4; k += 2){pr[k]->SetMinimum(lo - mg); pr[k]->SetMaximum(hi + mg); hSd[k]->SetMaximum(1.1 * hs);}
        }
        for (int k = 0; k < 4; k++){
            cP.cd(k + 1); gPad->SetTopMargin(0.17); gPad->SetLeftMargin(0.15);
            pr[k]->SetStats(0); pr[k]->SetMarkerStyle(20); pr[k]->SetMarkerSize(0.8); pr[k]->SetLineColor(kBlue); pr[k]->SetMarkerColor(kBlue);
            pr[k]->Draw("E");
            zl[k] = TLine(pr[k]->GetXaxis()->GetXmin(), 0.0, pr[k]->GetXaxis()->GetXmax(), 0.0); zl[k].SetLineStyle(2); zl[k].SetLineColor(kGray + 2); zl[k].Draw();
        }
        for (int k = 0; k < 4; k++){
            cP.cd(5 + k); gPad->SetTopMargin(0.17); gPad->SetLeftMargin(0.15);
            hSd[k]->SetStats(0); hSd[k]->SetMarkerStyle(20); hSd[k]->SetMarkerSize(0.8); hSd[k]->SetLineColor(kBlue); hSd[k]->SetMarkerColor(kBlue); hSd[k]->SetMinimum(0.0);
            hSd[k]->Draw("P");
        }
        cP.cd(0);
        TLatex tPr; tPr.SetNDC(); tPr.SetTextSize(0.011);
        tPr.DrawLatex(0.01, 0.992, Form("mean miss of the CE recon tracks (block #minus true position fit, est n frame), %zu tracks", nPr));
        tPr.DrawLatex(0.01, 0.977, Form("mean (rows 1, 2, bias, error bars the error of the mean) and standard deviation (rows 3, 4, error size) of #Delta#phi and #Delta#theta against the %s #theta (rows 1, 3) and #phi (rows 2, 4)%s", xs, useTrue ? ", cuts on the block angles" : ""));
        tPr.DrawLatex(0.01, 0.962,(std::string("CE recon tracks (evClass 0) of the total recon, 8_megaCutTube: ") + phiCuts.substr(phiCuts.find("KE 90%"))).c_str());
        cP.Print((dir + "/delta_profiles.pdf" + (useTrue ? ")" : "(")).c_str());
        }
    }
    { // dphi_percent.pdf: the mean delta phi (est n frame minus true n frame, wrapped to +-180, signed) of the CE recon tracks of the fit sample (evClass 0, with a CE truth row) against the est n frame theta, in degrees (left) and in percent of the mean est n frame phi of the bin (right)
      // (a per track ratio blows up for the tracks near phi = 0, so the percent is the bin mean of delta phi over the bin mean of phi). Error bars: the error of the mean.
        TProfile dpD("dpD", ";block #theta (degrees);mean #Delta#phi (degrees)", 50, 0.0, base.thHi), dpPh("dpPh", ";block #theta (degrees);mean block #phi (degrees)", 50, 0.0, base.thHi);
        size_t nDp = 0;
        for (const Sel& q : s0) if (q.cls == 0 && q.ceIdx >= 0){
            double dp = std::fmod(q.ph - ce[1][q.ceIdx], 360.0); if (dp > 180) dp -= 360; if (dp < -180) dp += 360;
            dpD.Fill(q.thDeg, dp); dpPh.Fill(q.thDeg, q.ph); nDp++;
        }
        TH1D dpP("dpP", ";block #theta (degrees);mean #Delta#phi in percent of the mean block #phi (%)", 50, 0.0, base.thHi);
        for (int b = 1; b <= dpD.GetNbinsX(); b++) if (dpD.GetBinEntries(b) > 0 && dpPh.GetBinContent(b) > 0){dpP.SetBinContent(b, 100.0 * dpD.GetBinContent(b) / dpPh.GetBinContent(b)); dpP.SetBinError(b, 100.0 * dpD.GetBinError(b) / dpPh.GetBinContent(b));}
        TCanvas cDp("cDphiPct", "dphi percent", 1400, 650);
        cDp.Divide(2, 1);
        cDp.cd(1); gPad->SetTopMargin(0.17); gPad->SetLeftMargin(0.15);
        dpD.SetStats(0); dpD.SetMarkerStyle(20); dpD.SetMarkerSize(0.8); dpD.SetLineColor(kBlue); dpD.SetMarkerColor(kBlue); dpD.Draw("E");
        TLine zDp(0.0, 0.0, base.thHi, 0.0); zDp.SetLineStyle(2); zDp.SetLineColor(kGray + 2); zDp.Draw();
        cDp.cd(2); gPad->SetTopMargin(0.17); gPad->SetLeftMargin(0.15);
        dpP.SetStats(0); dpP.SetMarkerStyle(20); dpP.SetMarkerSize(0.8); dpP.SetLineColor(kBlue); dpP.SetMarkerColor(kBlue); dpP.Draw("E");
        zDp.Draw();
        cDp.cd(0);
        TLatex tDp; tDp.SetNDC(); tDp.SetTextSize(0.022);
        tDp.DrawLatex(0.01, 0.975, Form("mean #Delta#phi (block #minus physics list, signed) of the CE recon tracks against the block #theta, %zu tracks: degrees (left), percent of the mean block #phi of the bin (right), error bars the error of the mean", nDp));
        tDp.DrawLatex(0.01, 0.94, (std::string("CE recon tracks (evClass 0) of the total recon, 8_megaCutTube: ") + phiCuts.substr(phiCuts.find("KE 90%"))).c_str());
        cDp.Print((dir + "/dphi_percent.pdf").c_str());
    }
    { // range_percent.pdf: the est n frame range of the CE recon tracks of the fit sample (evClass 0, with a range) against the est n frame theta: the mean theta range half width in degrees and in percent of theta, and the mean phi range half width in degrees. Error bars: the error of the mean.
        TProfile pHw("pHw", ";block #theta (degrees);mean #theta range half width (degrees)", 50, 0.0, base.thHi), pHp("pHp", ";block #theta (degrees);mean #theta range half width / #theta (%)", 50, 0.0, base.thHi), pPh("pPh", ";block #theta (degrees);mean #phi range half width (degrees)", 50, 0.0, base.thHi), pPd("pPd", ";block #theta (degrees);mean #phi dilution loss, 1 #minus sin(h) / h (%)", 50, 0.0, base.thHi);
        size_t nRg = 0;
        TProfile mHw("mHw", "", 50, 0.0, base.thHi), mHp("mHp", "", 50, 0.0, base.thHi), mPh("mPh", "", 50, 0.0, base.thHi), mPd("mPd", "", 50, 0.0, base.thHi); // the block miss: theta, theta in percent, phi, phi loss 1 - cos(miss) in percent
        for (const Sel& q : s0) if (q.cls == 0 && q.ceIdx >= 0 && q.r1 && q.thDeg > 0){ // pPd: the share of the cos(phi) modulation a track loses to its phi range (PhiRange: D = sin(h) / h, h the half width in rad, h >= pi counts as D = 0), the percent of the phi range
            const double h = q.h1, d = h > 1e-9 ? (h < TMath::Pi() ? std::sin(h) / h : 0.0) : 1.0;
            pHw.Fill(q.thDeg, q.thHalf); pHp.Fill(q.thDeg, 100.0 * q.thHalf / q.thDeg); pPh.Fill(q.thDeg, h * kRad); pPd.Fill(q.thDeg, 100.0 * (1.0 - d)); nRg++;
            if (std::isfinite(ce[1][q.ceIdx]) && std::isfinite(ce[2][q.ceIdx])){ // the measured block miss of the same track: block angle minus the physics list angle (the CE truth in the true neutron frame), so the earlier neutron scatter is in it too
                double b = std::fmod(q.ph - ce[1][q.ceIdx], 360.0); if (b > 180) b -= 360; if (b < -180) b += 360;
                const double bt = std::fabs(q.thDeg - ce[2][q.ceIdx]);
                mHw.Fill(q.thDeg, bt); mHp.Fill(q.thDeg, 100.0 * bt / q.thDeg); mPh.Fill(q.thDeg, std::fabs(b)); mPd.Fill(q.thDeg, 100.0 * (1.0 - std::cos(b / kRad)));
            }
        }
        for (int pgNo = 0; pgNo < 2; pgNo++){ // page 1: theta (degrees and percent of theta), page 2: phi (degrees and signal loss in percent)
        TCanvas cR("cRange", "range percent", 1400, 650);
        cR.Divide(2, 1);
        TProfile* pg[4] = {&pHw, &pHp, &pPh, &pPd};
        TProfile* mg[4] = {&mHw, &mHp, &mPh, &mPd};
        const char* yt[4] = {"mean #theta (degrees)", "mean #theta in percent of #theta (%)", "mean #phi (degrees)", "mean #phi signal loss (%)"};
        for (int k = 2 * pgNo; k < 2 * pgNo + 2; k++){
            cR.cd(k - 2 * pgNo + 1); gPad->SetTopMargin(0.17); gPad->SetLeftMargin(0.15); gPad->SetLogy();
            double lo = 1e30, hi = 0; // one log y range for both series
            for (TProfile* p : {pg[k], mg[k]}) for (int b = 1; b <= p->GetNbinsX(); b++) if (p->GetBinEntries(b) > 0){const double v = p->GetBinContent(b); hi = std::max(hi, v + p->GetBinError(b)); if (v > 0) lo = std::min(lo, v);}
            pg[k]->GetYaxis()->SetTitle(yt[k]); pg[k]->SetMinimum(lo * 0.5); pg[k]->SetMaximum(hi * 2.0);
            pg[k]->SetStats(0); pg[k]->SetMarkerStyle(20); pg[k]->SetMarkerSize(0.8); pg[k]->SetLineColor(kGreen + 2); pg[k]->SetMarkerColor(kGreen + 2); pg[k]->Draw("E");
            mg[k]->SetStats(0); mg[k]->SetMarkerStyle(20); mg[k]->SetMarkerSize(0.8); mg[k]->SetLineColor(kBlue); mg[k]->SetMarkerColor(kBlue); mg[k]->Draw("E same");
            TLegend* lgR = new TLegend(0.45, 0.76, 0.93, 0.83); lgR->SetTextSize(0.03); lgR->SetBorderSize(0);
            lgR->AddEntry(pg[k], k < 2 || k == 2 ? "est n range half width (calculated)" : "est n range, 1 - sin(h) / h (calculated)", "pl"); lgR->AddEntry(mg[k], k == 3 ? "block miss, 1 - cos(miss) (measured)" : "block miss vs physics list (measured)", "pl"); lgR->Draw();
        }
        cR.cd(0);
        TLatex tRg; tRg.SetNDC(); tRg.SetTextSize(0.022);
        tRg.DrawLatex(0.01, 0.975, Form("%s of the CE recon tracks against the block #theta, %zu tracks: green the calculated est n range, blue the measured block miss (block minus physics list angle), log y, error bars the error of the mean", pgNo ? "#phi: mean half width (left) and mean signal loss in percent (right, green 1 #minus sin(h) / h, blue 1 #minus cos(miss))" : "#theta: mean half width (left) and the same in percent of #theta (right)", nRg));
        tRg.DrawLatex(0.01, 0.94, (std::string("CE recon tracks (evClass 0) of the total recon, 8_megaCutTube: ") + phiCuts.substr(phiCuts.find("KE 90%"))).c_str());
        cR.Print((dir + "/range_percent.pdf" + (pgNo ? ")" : "(")).c_str());
        }
    }
    { // block_miss_percentiles.pdf: the block miss vs the physics list angle (as range_percent.pdf) of the CE recon tracks (evClass 0), against the block theta, as the 80, 90, 95 and 99 percentile of the tracks in each theta bin (the miss below which that share of the tracks lies). Page 1 theta (degrees, percent of theta), page 2 phi (degrees, signal loss 1 - cos(miss) in percent).
        constexpr int kNb = 50; constexpr double kQ[4] = {0.80, 0.90, 0.95, 0.99};
        std::vector<double> vt[kNb], vtp[kNb], vp[kNb]; // |theta miss| deg, in percent of theta, |phi miss| deg
        size_t nBp = 0;
        for (const Sel& q : s0) if (q.cls == 0 && q.ceIdx >= 0 && q.thDeg > 0 && std::isfinite(ce[1][q.ceIdx]) && std::isfinite(ce[2][q.ceIdx])){ // the miss against the physics list angle, as the blue curve of range_percent.pdf
            const int b = (int)(q.thDeg / base.thHi * kNb); if (b < 0 || b >= kNb) continue;
            double d = std::fmod(q.ph - ce[1][q.ceIdx], 360.0); if (d > 180) d -= 360; if (d < -180) d += 360;
            const double dt = std::fabs(q.thDeg - ce[2][q.ceIdx]);
            vt[b].push_back(dt); vtp[b].push_back(100.0 * dt / q.thDeg); vp[b].push_back(std::fabs(d)); nBp++;
        }
        const auto quant = [](std::vector<double> v, double f){std::sort(v.begin(), v.end()); return v[(size_t)(f * (v.size() - 1))];};
        const int cols[5] = {kBlue - 9, kBlue - 7, kBlue, kBlue + 3, kBlack}; // the 5th line is the mean of the bin
        const auto meanOf = [](const std::vector<double>& v, bool loss){double t = 0; for (double x : v) t += loss ? 100.0 * (1.0 - std::cos(x / kRad)) : x; return t / v.size();}; // loss: mean of the signal loss of each track, not the loss of the mean miss
        const char* ytB[4] = {"block #minus physics list, #theta miss (degrees)", "#theta miss in percent of #theta (%)", "block #minus physics list, #phi miss (degrees)", "#phi signal loss, 1 #minus cos(miss) (%)"};
        for (int pgNo = 0; pgNo < 2; pgNo++){
            TCanvas cQ("cPerc", "block miss percentiles", 1400, 650);
            cQ.Divide(2, 1);
            for (int k = 0; k < 2; k++){
                cQ.cd(k + 1); gPad->SetTopMargin(0.17); gPad->SetLeftMargin(0.15); gPad->SetLogy();
                std::vector<TGraph*> gq;
                double lo = 1e30, hi = 0;
                for (int j = 0; j < 5; j++){
                    TGraph* g = new TGraph();
                    for (int b = 0; b < kNb; b++){
                        if (vt[b].size() < 5) continue;
                        double y;
                        if (j == 4) y = pgNo == 0 ? meanOf(k == 0 ? vt[b] : vtp[b], false) : meanOf(vp[b], k == 1);
                        else if (pgNo == 0) y = quant(k == 0 ? vt[b] : vtp[b], kQ[j]);
                        else {const double m = quant(vp[b], kQ[j]); y = k == 0 ? m : 100.0 * (1.0 - std::cos(m / kRad));}
                        if (!(y > 0)) continue;
                        g->SetPoint(g->GetN(), (b + 0.5) * base.thHi / kNb, y); lo = std::min(lo, y); hi = std::max(hi, y);
                    }
                    g->SetMarkerStyle(j == 4 ? 21 : 20); g->SetMarkerSize(0.7); g->SetMarkerColor(cols[j]); g->SetLineColor(cols[j]); gq.push_back(g);
                }
                TH1D* fr = new TH1D(Form("frQ%d%d", pgNo, k), "", 1, 0.0, base.thHi); fr->SetDirectory(nullptr); fr->SetStats(0);
                fr->SetMinimum(lo * 0.5); fr->SetMaximum(hi * 2.0);
                fr->GetXaxis()->SetTitle("block #theta (degrees)"); fr->GetYaxis()->SetTitle(ytB[2 * pgNo + k]); fr->Draw("axis");
                TLegend* lq = new TLegend(0.55, 0.58, 0.93, 0.83); lq->SetTextSize(0.03); lq->SetBorderSize(0);
                const char* ln[5] = {"80% of tracks below", "90% of tracks below", "95% of tracks below", "99% of tracks below", "mean"};
                for (int j = 0; j < 5; j++){gq[j]->Draw("PL same"); lq->AddEntry(gq[j], ln[j], "pl");}
                lq->Draw();
            }
            cQ.cd(0);
            TLatex tq; tq.SetNDC(); tq.SetTextSize(0.022);
            tq.DrawLatex(0.01, 0.975, Form("%s of the CE recon tracks against the block #theta, %zu tracks: the 80, 90, 95 and 99 percentile and the mean (black) of block #minus physics list angle in each bin, log y", pgNo ? "#phi miss (left) and signal loss in percent (right)" : "#theta miss (left) and in percent of #theta (right)", nBp));
            tq.DrawLatex(0.01, 0.94, (std::string("CE recon tracks (evClass 0) of the total recon, 8_megaCutTube: ") + phiCuts.substr(phiCuts.find("KE 90%"))).c_str());
            cQ.Print((dir + "/block_miss_percentiles.pdf" + (pgNo ? ")" : "(")).c_str());
        }
    }
    // the angle miss plots below (block_miss_hist, block_miss_true_hist, miss_gauss_vs_theta, miss_2d_vs_theta, delta_angles) run three times: sample 0 the CE recon tracks of the total recon 8_megaCutTube (s0, file names as before), sample 1 (suffix _allCE) every CE recon track (evClass 0) of AnglesRaw with no cut at all (no KE, theta, plane or recon track cut), sample 2 (suffix _clean) the CE recon tracks of 7_megaCutClean, so they compare how much the megacut changes the angle misses
    std::vector<Sel> sAllCE;
    for (const Row& x : rows){
        if (x.evClass != 0) continue;
        Sel q{};
        q.ph = x.phiRelND * kRad; q.thDeg = x.thetaRelND * kRad; q.phN = x.phiRelN * kRad; q.thN = x.thetaRelN * kRad; q.cls = 0; q.rw = &x;
        const auto it = byEvent.find((long long)x.eventID);
        q.ceIdx = it == byEvent.end() ? -1 : (long)it->second;
        sAllCE.push_back(q);
    }
    // sample 2 is the CE recon tracks of 7_megaCutClean of F9_PlotReconNew.cpp (KE 90%, theta 0 to 1 degree, no other hit on the track's own planes, 3+ planes, exactly 1 recon track in the event, no tube cut), with the same phi rule as the others
    const auto ownPlane = [&](){
        std::vector<Sel> v;
        for (const Row& x : rows){
            if (x.evClass != 0 || !(x.zdcKEAllD > 0.90 * beamKE)) continue;
            const double th = x.thetaRelND * kRad, ph = x.phiRelND * kRad;
            if (!(th >= 0.0 && th <= 1.0) || x.nPlanesUsed < 3 || x.nSharedPlanes != 0 || x.nRecoEv != 1 || !BlockPhiKept(ph)) continue;
            Sel q{};
            q.ph = ph; q.thDeg = th; q.phN = x.phiRelN * kRad; q.thN = x.thetaRelN * kRad; q.cls = 0; q.rw = &x;
            const auto it = byEvent.find((long long)x.eventID);
            q.ceIdx = it == byEvent.end() ? -1 : (long)it->second;
            v.push_back(q);
        }
        return v;
    };
    const std::vector<Sel> sClean = ownPlane();
    const std::vector<Sel>* const samples[3] = {&s0, &sAllCE, &sClean};
    const char* const sfxs[3] = {"", "_allCE", "_clean"};
    const char* const lbls[3] = {nullptr, "all CE recon tracks (evClass 0, no CE mix), no cuts (no KE, theta, plane or recon track cut)",
        "CE recon tracks (evClass 0, no CE mix) of 7_megaCutClean: KE 90%, theta 0 to 1 degree, no other hit on the track's own planes, at least 3 planes, exactly 1 reconstructed track in the event"};
    for (int smp = 0; smp < 3; smp++){
    const std::vector<Sel>& sm = *samples[smp];
    const std::string sfx = sfxs[smp];
    const std::string smpLbl = smp == 0 ? std::string("CE recon tracks (evClass 0, no CE mix) of the total recon, 8_megaCutTube: ") + phiCuts.substr(phiCuts.find("KE 90%")) : std::string(lbls[smp]);
    for (int tf = 0; tf < 2; tf++){ // block_miss_hist.pdf (tf 0, block minus physics list) and block_miss_true_hist.pdf (tf 1, block minus true position fit, est n frame as delta_profiles.pdf): one page per 0.05 deg of the block theta (0 to 0.05, 0.05 to 0.1, ... to 1 deg), the distribution of the block miss of the CE recon tracks (evClass 0): theta miss (degrees) left, phi miss (signed, wrapped to +-180, degrees) right. The physics list angle is the CE truth in the true neutron frame (as range_percent.pdf). The x range of a panel is fixed, the same on every page of the pdf (kRTh, kRPh), so the pages compare by eye; N, mean and rms are those of the tracks inside it.
        constexpr int kNt = 20; constexpr double kW = 0.05;
        const double kRTh = tf == 0 ? 0.5 : 0.02, kRPh = tf == 0 ? 50.0 : 20.0; // degrees
        const char* what = tf == 0 ? "block #minus physics list" : "block #minus true position fit";
        const int col = tf == 0 ? kBlue : kRed + 1;
        std::vector<double> dT[kNt], dP[kNt];
        for (const Sel& q : sm) if (q.cls == 0 && q.thDeg > 0 && (tf == 1 ? (std::isfinite(q.phN) && std::isfinite(q.thN)) : (q.ceIdx >= 0 && std::isfinite(ce[1][q.ceIdx]) && std::isfinite(ce[2][q.ceIdx])))){
            const int b = (int)(q.thDeg / kW); if (b < 0 || b >= kNt) continue;
            const double ph0 = tf == 0 ? ce[1][q.ceIdx] : q.phN, th0 = tf == 0 ? ce[2][q.ceIdx] : q.thN;
            double d = std::fmod(q.ph - ph0, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360;
            dT[b].push_back(q.thDeg - th0); dP[b].push_back(d);
        }
        std::vector<int> pages; for (int b = 0; b < kNt; b++) if (dT[b].size() >= 20) pages.push_back(b);
        for (size_t pi = 0; pi < pages.size(); pi++){
            const int b = pages[pi];
            TCanvas cH("cMissHist", "block miss histograms", 1400, 650);
            cH.Divide(2, 1);
            for (int k = 0; k < 2; k++){
                const std::vector<double>& v = k == 0 ? dT[b] : dP[b];
                const double R = k == 0 ? kRTh : kRPh;
                cH.cd(k + 1); gPad->SetTopMargin(0.17); gPad->SetLeftMargin(0.15);
                TH1D* h = new TH1D(Form("hMiss%d_%d_%d", tf, b, k), "", 60, -R, R); h->SetDirectory(nullptr); h->SetStats(0);
                double sum = 0, sum2 = 0; size_t n = 0;
                for (double x : v) if (std::fabs(x) < R){h->Fill(x); sum += x; sum2 += x * x; n++;}
                const double mean = n ? sum / n : 0.0, rms = n ? std::sqrt(std::max(0.0, sum2 / n - mean * mean)) : 0.0;
                h->SetLineColor(col); h->SetLineWidth(2); h->SetFillColorAlpha(col, 0.25);
                h->GetXaxis()->SetTitle(Form("%s, #%s miss (degrees)", what, k == 0 ? "theta" : "phi"));
                h->GetYaxis()->SetTitle("tracks"); h->Draw("hist");
                TLatex tl; tl.SetNDC(); tl.SetTextSize(0.04);
                tl.DrawLatex(0.58, 0.84, Form("N = %zu of %zu", n, v.size())); tl.DrawLatex(0.58, 0.79, Form("mean %.4g deg", mean)); tl.DrawLatex(0.58, 0.74, Form("rms %.4g deg", rms));
            }
            cH.cd(0);
            TLatex tq; tq.SetNDC(); tq.SetTextSize(0.022);
            tq.DrawLatex(0.01, 0.975, Form("block #theta %.2f to %.2f deg, %zu CE recon tracks: #theta miss (left) and #phi miss (right) of %s angle, same x range on every page: #theta -%g to %g deg, #phi -%g to %g deg (N is the tracks inside)", b * kW, (b + 1) * kW, dT[b].size(), what, kRTh, kRTh, kRPh, kRPh));
            tq.DrawLatex(0.01, 0.94, (smpLbl).c_str());
            cH.Print((dir + (tf == 0 ? "/block_miss_hist" : "/block_miss_true_hist") + sfx + ".pdf" + (pages.size() == 1 ? "" : pi == 0 ? "(" : pi + 1 == pages.size() ? ")" : "")).c_str());
        }
    }
    { // miss_gauss_vs_theta.pdf and .csv: the gaussian fit of the block miss in each 0.05 deg bin of the block theta (0 to 1 deg), the same bins as block_miss_hist.pdf and block_miss_true_hist.pdf, against the block theta. 4 graphs per page (2 x 2): theta miss block minus physics list, theta miss block minus true position fit, phi miss block minus physics list, phi miss block minus true position fit. Page 1 the gaussian mean (error bars: the fit error), page 2 the gaussian sigma. The pdf has the sigma page only (the mean is in the csv); the y range of every graph is fixed (sigma 0 to 0.05, 0.005, 30, 8 deg, in the order of the 4 graphs), the same for every run and sample. The same CE recon tracks (evClass 0, no CE mix, with a physics list CE truth and a true position fit) in every graph. Fit: binned likelihood gaussian of a histogram spanning median +- 6 robust sigma (IQR / 1.349), fitted over median +- 2.5 robust sigma, so the tails (phi misses reach 100+ deg) do not pull it. Bins with fewer than 20 tracks are left out.
        constexpr int kNt = 20; constexpr double kW = 0.05;
        const auto wrap = [](double d){d = std::fmod(d, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; return d;};
        std::vector<double> dT[2][kNt], dP[2][kNt]; // [0 physics list, 1 true position fit][theta bin]
        for (const Sel& q : sm) if (q.cls == 0 && q.thDeg > 0 && q.ceIdx >= 0 && std::isfinite(ce[1][q.ceIdx]) && std::isfinite(ce[2][q.ceIdx]) && std::isfinite(q.phN) && std::isfinite(q.thN)){
            const int b = (int)(q.thDeg / kW); if (b < 0 || b >= kNt) continue;
            dT[0][b].push_back(q.thDeg - ce[2][q.ceIdx]); dP[0][b].push_back(wrap(q.ph - ce[1][q.ceIdx]));
            dT[1][b].push_back(q.thDeg - q.thN);          dP[1][b].push_back(wrap(q.ph - q.phN));
        }
        const auto gfit = [](std::vector<double> v, double& mu, double& muE, double& sg, double& sgE){
            std::sort(v.begin(), v.end());
            const double med = v[v.size() / 2], s0r = (v[(size_t)(0.75 * (v.size() - 1))] - v[(size_t)(0.25 * (v.size() - 1))]) / 1.349;
            if (!(s0r > 0)) return false;
            TH1D h("hGaussFit", "", 60, med - 6 * s0r, med + 6 * s0r); h.SetDirectory(nullptr);
            for (double x : v) h.Fill(x);
            TF1 g("gGaussFit", "gaus", med - 2.5 * s0r, med + 2.5 * s0r); g.SetParameters(h.GetMaximum(), med, s0r);
            h.Fit(&g, "LQ0R");
            mu = g.GetParameter(1); muE = g.GetParError(1); sg = std::fabs(g.GetParameter(2)); sgE = g.GetParError(2);
            return std::isfinite(mu) && std::isfinite(muE) && std::isfinite(sg) && std::isfinite(sgE);
        };
        const char* qn[4] = {"theta, block - physics list", "theta, block - true position fit", "phi, block - physics list", "phi, block - true position fit"};
        const char* qt[4] = {"block #minus physics list, #theta miss", "block #minus true position fit, #theta miss", "block #minus physics list, #phi miss", "block #minus true position fit, #phi miss"};
        double rs[4][kNt][5]; size_t rn[4][kNt]; bool rok[4][kNt]; // mean, mean error, sigma, sigma error per quantity and bin
        for (int qd = 0; qd < 4; qd++) for (int b = 0; b < kNt; b++){
            const std::vector<double>& v = qd >= 2 ? dP[qd % 2][b] : dT[qd % 2][b];
            rn[qd][b] = v.size(); rok[qd][b] = v.size() >= 20 && gfit(v, rs[qd][b][0], rs[qd][b][1], rs[qd][b][2], rs[qd][b][3]);
        }
        FILE* fg = fopen((dir + "/miss_gauss_vs_theta" + sfx + ".csv").c_str(), "w");
        if (fg) fprintf(fg, "quantity,block theta lo,block theta hi,N,gauss mean,gauss mean error,gauss sigma,gauss sigma error\n");
        for (int qd = 0; qd < 4; qd++) for (int b = 0; b < kNt; b++) if (rok[qd][b] && fg)
            fprintf(fg, "%s,%.2f,%.2f,%zu,%.6g,%.6g,%.6g,%.6g\n", qn[qd], b * kW, (b + 1) * kW, rn[qd][b], rs[qd][b][0], rs[qd][b][1], rs[qd][b][2], rs[qd][b][3]);
        if (fg) fclose(fg);
        for (int pg = 1; pg < 2; pg++){ // the pdf is one page, the gaussian sigma (pg 1); the gaussian mean (pg 0) is in the csv only
            TCanvas cG("cMissGauss", "gauss miss vs block theta", 1400, 1100);
            cG.Divide(2, 2);
            for (int qd = 0; qd < 4; qd++){
                cG.cd(1 + qd); gPad->SetTopMargin(0.12); gPad->SetLeftMargin(0.17); gPad->SetGrid();
                TGraphErrors* g = new TGraphErrors();
                for (int b = 0; b < kNt; b++) if (rok[qd][b]){const int n = g->GetN(); g->SetPoint(n, (b + 0.5) * kW, rs[qd][b][pg * 2]); g->SetPointError(n, 0.0, rs[qd][b][pg * 2 + 1]);}
                if (g->GetN() == 0){delete g; continue;}
                const int col = qd % 2 == 0 ? kBlue : kRed + 1;
                g->SetMarkerStyle(20); g->SetMarkerSize(0.9); g->SetMarkerColor(col); g->SetLineColor(col);
                g->SetTitle(Form(";block #theta (degrees);gaussian %s of %s (degrees)", pg == 0 ? "mean" : "sigma", qt[qd]));
                // fixed y range, the same on every run and both samples, so the pdfs compare by eye: sigma 0 to yS (degrees); a point outside is clipped
                const double yS[4] = {0.05, 0.005, 30.0, 8.0};
                g->SetMinimum(0.0); g->SetMaximum(yS[qd]);
                g->Draw("AP"); g->GetXaxis()->SetLimits(0.0, 1.0);
                if (pg == 0){TLine* z = new TLine(0.0, 0.0, 1.0, 0.0); z->SetLineStyle(2); z->SetLineColor(kGray + 2); z->Draw();}
            }
            cG.cd(0);
            TLatex tg; tg.SetNDC(); tg.SetTextSize(0.016);
            tg.DrawLatex(0.01, 0.985, Form("gaussian sigma of the angle miss in each 0.05 deg bin of the block #theta (error bars: the fit error): #theta miss (top), #phi miss (bottom), block #minus physics list (left), block #minus true position fit (right)"));
            tg.DrawLatex(0.01, 0.967, (smpLbl).c_str());
            cG.Print((dir + "/miss_gauss_vs_theta" + sfx + ".pdf").c_str());
        }
        { // miss_2d_vs_theta.pdf: the same four misses as 2D histograms, block theta (0.05 deg bins, 0 to 1 deg) on x, the miss on y, the number of tracks in each bin as the colour (log scale). Fixed y ranges (same as block_miss_hist.pdf and block_miss_true_hist.pdf): theta -0.5 to 0.5 (physics list) and -0.02 to 0.02 (true position fit), phi -50 to 50 and -20 to 20 deg.
            const double yR[4] = {0.5, 0.02, 50.0, 20.0};
            TCanvas c2("cMiss2d", "miss vs block theta", 1400, 1100);
            c2.Divide(2, 2);
            for (int qd = 0; qd < 4; qd++){
                c2.cd(1 + qd); gPad->SetTopMargin(0.12); gPad->SetLeftMargin(0.17); gPad->SetRightMargin(0.15); gPad->SetLogz();
                TH2D* h2 = new TH2D(Form("hMiss2d%d", qd), "", kNt, 0.0, 1.0, 100, -yR[qd], yR[qd]); h2->SetDirectory(nullptr); h2->SetStats(0);
                size_t nIn = 0, nAll = 0;
                for (int b = 0; b < kNt; b++) for (double x : (qd >= 2 ? dP[qd % 2][b] : dT[qd % 2][b])){h2->Fill((b + 0.5) * kW, x); nAll++; if (std::fabs(x) < yR[qd]) nIn++;}
                h2->SetTitle(Form(";block #theta (degrees);%s (degrees);tracks", qt[qd]));
                h2->SetMinimum(0.5); h2->SetMaximum(1000.0); h2->Draw("COLZ"); // one colour scale (0.5 to 1000 tracks, log) on all 4 panels and both samples
                TLatex t2; t2.SetNDC(); t2.SetTextSize(0.035);
                t2.DrawLatex(0.20, 0.84, Form("%zu of %zu tracks in the y range", nIn, nAll));
            }
            c2.cd(0);
            TLatex t3; t3.SetNDC(); t3.SetTextSize(0.016);
            t3.DrawLatex(0.01, 0.985, "angle miss against the block #theta, 0.05 deg bins, colour = tracks (log): #theta miss (top), #phi miss (bottom), block #minus physics list (left), block #minus true position fit (right)");
            t3.DrawLatex(0.01, 0.967, (smpLbl).c_str());
            c2.Print((dir + "/miss_2d_vs_theta" + sfx + ".pdf").c_str());
        }
    }
    { // delta_angles.pdf: the distribution of the theta miss and the phi miss of the CE recon tracks (evClass 0, with a physics list CE truth and a true position fit), block minus physics list (row 1) and block minus true position fit (row 2). Same tracks in both rows. The theta panels all share one fixed x range (kThMissR), so the P folders and the two rows compare by eye; the phi panels are fixed too. N is the tracks inside the range.
        constexpr double kThMissR = 0.05, kPhMissR = 50.0; // degrees, fixed for every run
        std::vector<double> dT[2], dP[2]; // 0: block - physics list, 1: block - true position fit
        const auto wrap = [](double d){d = std::fmod(d, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; return d;};
        for (const Sel& q : sm) if (q.cls == 0 && q.ceIdx >= 0 && std::isfinite(ce[1][q.ceIdx]) && std::isfinite(ce[2][q.ceIdx]) && std::isfinite(q.phN) && std::isfinite(q.thN)){
            dP[0].push_back(wrap(q.ph - ce[1][q.ceIdx])); dT[0].push_back(q.thDeg - ce[2][q.ceIdx]);
            dP[1].push_back(wrap(q.ph - q.phN));          dT[1].push_back(q.thDeg - q.thN);
        }
        const char* what[2] = {"block #minus physics list", "block #minus true position fit"};
        // delta_angles.csv: the numbers of the four panels, one row each: all the tracks (N, mean, rms, half68 = half the width of the central 68%, (q84 - q16) / 2, robust to the tails and the 45 degree pile-up of the block phi)
        // and the tracks inside the panel range (what the pdf shows). Degrees. The summary over the runs of a scan reads this file.
        std::string missCsv = "frame,angle,N,mean_deg,rms_deg,half68_deg,N_in_range,mean_in_range_deg,rms_in_range_deg\n";
        TCanvas cA("cDeltaAng", "delta angles", 1400, 1300);
        cA.Divide(2, 2);
        for (int r = 0; r < 2; r++) for (int c = 0; c < 2; c++){
            const std::vector<double>& v = c == 0 ? dT[r] : dP[r];
            const double R = c == 0 ? kThMissR : kPhMissR;
            cA.cd(1 + 2 * r + c); gPad->SetTopMargin(0.12); gPad->SetLeftMargin(0.15); gPad->SetLogy();
            TH1D* h = new TH1D(Form("hDAng%d_%d", r, c), "", 100, -R, R); h->SetDirectory(nullptr); h->SetStats(0);
            double sum = 0, sum2 = 0; size_t n = 0;
            for (double x : v) if (std::fabs(x) < R){h->Fill(x); sum += x; sum2 += x * x; n++;}
            const double mean = n ? sum / n : 0.0, rms = n ? std::sqrt(std::max(0.0, sum2 / n - mean * mean)) : 0.0;
            std::vector<double> av; for (double x : v) av.push_back(std::fabs(x));
            std::sort(av.begin(), av.end());
            {
                double sumAll = 0, sum2All = 0; for (double x : v){sumAll += x; sum2All += x * x;}
                const double meanAll = v.empty() ? 0.0 : sumAll / v.size(), rmsAll = v.empty() ? 0.0 : std::sqrt(std::max(0.0, sum2All / v.size() - meanAll * meanAll));
                std::vector<double> sv(v); std::sort(sv.begin(), sv.end());
                const double half68 = sv.empty() ? 0.0 : 0.5 * (sv[(size_t)(0.84 * (sv.size() - 1))] - sv[(size_t)(0.16 * (sv.size() - 1))]);
                missCsv += Form("%s,%s,%zu,%.6g,%.6g,%.6g,%zu,%.6g,%.6g\n", r == 0 ? "block_minus_physics_list" : "block_minus_true_position_fit", c == 0 ? "theta" : "phi", v.size(), meanAll, rmsAll, half68, n, mean, rms);
            }
            printf(">>> delta_angles %s, %s: %zu tracks, 99.5 percentile of |miss| %.5g deg\n", r == 0 ? "block - physics list" : "block - true position fit", c == 0 ? "theta" : "phi", av.size(), av.empty() ? 0.0 : av[(size_t)(0.995 * (av.size() - 1))]);
            h->SetLineColor(r == 0 ? kBlue : kRed + 1); h->SetLineWidth(2); h->SetFillColorAlpha(r == 0 ? kBlue : kRed + 1, 0.25);
            h->GetXaxis()->SetTitle(Form("%s, #%s miss (degrees)", what[r], c == 0 ? "theta" : "phi")); h->GetYaxis()->SetTitle("tracks");
            h->SetMinimum(0.5); h->Draw("hist");
            TLatex tl; tl.SetNDC(); tl.SetTextSize(0.04);
            tl.DrawLatex(0.58, 0.84, Form("N = %zu of %zu", n, v.size())); tl.DrawLatex(0.58, 0.79, Form("mean %.4g deg", mean)); tl.DrawLatex(0.58, 0.74, Form("rms %.4g deg", rms));
        }
        if (FILE* fm = fopen((dir + "/delta_angles" + sfx + ".csv").c_str(), "w")){fputs(missCsv.c_str(), fm); fclose(fm);}
        cA.cd(0);
        TLatex tD; tD.SetNDC(); tD.SetTextSize(0.014);
        tD.DrawLatex(0.01, 0.985, "angle miss of the CE recon tracks, block minus physics list (top) and block minus true position fit (bottom), #theta miss (left, same x range on every panel) and #phi miss (right)");
        tD.DrawLatex(0.01, 0.965, (smpLbl).c_str());
        cA.Print((dir + "/delta_angles" + sfx + ".pdf").c_str());
    }
    }
    { // P_CE_angles.csv: the unbinned P fit of the CE recon tracks only (evClass 0, with a physics list CE truth and a true position fit, the same tracks in every row) at three angle sets: the block phi and theta (what F9's pCE uses), the true position fit phi and theta (est n frame, phN and thN), the physics list phi and theta (the CE truth, true n frame). Each row: phi from that set, A_eff at the theta of that set, AMean::Add(a) only (no range or smear terms), so the three rows differ only by the angles. The fit range is the block range 0 to 360 deg.
        const auto wrap360 = [](double d){d = std::fmod(d, 360.0); if (d < 0) d += 360.0; return d;};
        std::vector<double> phs[3], aa[3]; AMean am[3]; // 0 block, 1 true position fit, 2 physics list; aa the A_eff of each track
        for (const Sel& q : s0) if (q.cls == 0 && q.ceIdx >= 0 && std::isfinite(ce[1][q.ceIdx]) && std::isfinite(ce[2][q.ceIdx]) && std::isfinite(q.phN) && std::isfinite(q.thN)){
            const double a[3] = {q.a, AEffOfTheta(q.thN, apScale), AEffOfTheta(ce[2][q.ceIdx], apScale)};
            const double p[3] = {q.ph, wrap360(q.phN), wrap360(ce[1][q.ceIdx])};
            for (int k = 0; k < 3; k++){phs[k].push_back(p[k]); aa[k].push_back(a[k]); am[k].Add(a[k]);}
        }
        { // P_CE_block_minus_physics.csv: P(block angles) - P(physics list angles) of the same tracks, with its error from a bootstrap: kBoot resamples of the tracks (with replacement, the same tracks in both fits, so the shared statistical error cancels), the error is the standard deviation of the difference. The two fits use the same tracks, so the quadrature sum of the two errors of P_CE_angles.csv overstates it.
            const size_t n = phs[0].size();
            if (n >= 20){
                constexpr int kBoot = 200;
                unsigned long long st = 88172645463325252ULL; // fixed seed, the same resamples in every run
                const auto next = [&st](){st = st * 6364136223846793005ULL + 1442695040888963407ULL; return (size_t)(st >> 33);};
                const double pB = UnbinnedP(phs[0], am[0], kBlockPhiLo, kBlockPhiHi).p, pP = UnbinnedP(phs[2], am[2], kBlockPhiLo, kBlockPhiHi).p;
                double s = 0, s2 = 0;
                for (int ib = 0; ib < kBoot; ib++){
                    std::vector<double> p0, p2; AMean m0, m2; p0.reserve(n); p2.reserve(n);
                    for (size_t i = 0; i < n; i++){
                        const size_t j = next() % n;
                        p0.push_back(phs[0][j]); p2.push_back(phs[2][j]); m0.Add(aa[0][j]); m2.Add(aa[2][j]);
                    }
                    const double d = UnbinnedP(p0, m0, kBlockPhiLo, kBlockPhiHi).p - UnbinnedP(p2, m2, kBlockPhiLo, kBlockPhiHi).p;
                    s += d; s2 += d * d;
                }
                const double mean = s / kBoot, sd = std::sqrt(std::max(0.0, (s2 - kBoot * mean * mean) / (kBoot - 1)));
                printf(">>> P CE only, block minus physics list: N = %zu, P block %.4f, P physics %.4f, difference %.4f +- %.4f (bootstrap of %d)\n", n, pB, pP, pB - pP, sd, kBoot);
                if (FILE* fd = fopen((dir + "/P_CE_block_minus_physics.csv").c_str(), "w")){
                    fprintf(fd, "N,P_block,P_physics,diff,errDiff,nBoot\n%zu,%.6f,%.6f,%.6f,%.6f,%d\n", n, pB, pP, pB - pP, sd, kBoot);
                    fclose(fd);
                }
            }
        }
        const char* nm[3] = {"block phi and theta", "true position fit phi and theta", "physics list phi and theta"};
        FILE* fc = fopen((dir + "/P_CE_angles.csv").c_str(), "w");
        if (fc) fprintf(fc, "angles,N,P,errFit,err,meanA\n");
        for (int k = 0; k < 3; k++){
            const PFit f = UnbinnedP(phs[k], am[k], kBlockPhiLo, kBlockPhiHi);
            printf(">>> P CE only, %s: N = %zu, P = %.4f +- %.4f (errFit %.4f), mean A_eff %.4f\n", nm[k], phs[k].size(), f.p, f.err, f.errFit, am[k].Mean());
            if (fc) fprintf(fc, "%s,%zu,%.6f,%.6f,%.6f,%.6f\n", nm[k], phs[k].size(), f.p, f.errFit, f.err, am[k].Mean());
            { // P_CE_fit_<angles>.pdf: the phi distribution of these tracks with the unbinned fit curve N0 (1 + P A cos phi), as the phi fit pages of F9
                constexpr int kNbPh = 50;
                const char* tag[3] = {"block", "truefit", "physics"};
                TCanvas cF("cPCEfit", "P CE fit", 1000, 700);
                cF.SetTopMargin(0.17);
                TH1D* h = new TH1D(Form("hPCE%d", k), "", kNbPh, 0, 360); h->SetDirectory(nullptr);
                for (double x : phs[k]) h->Fill(x);
                h->SetTitle(Form(";%s phi (degrees);Count", k == 0 ? "block" : k == 1 ? "true position fit" : "physics list"));
                h->SetLineColor(kRed + 1); h->SetStats(0);
                TF1* ff = AddUnbinnedFit(h, Form("fPCE%d", k), f, am[k].Mean(), am[k].Err(), true);
                ff->SetParameter(0, (double)phs[k].size() / kNbPh); ff->SetLineColor(kBlack);
                double yTop = 0; for (int b = 1; b <= kNbPh; b++) yTop = std::max(yTop, h->GetBinContent(b) + h->GetBinError(b));
                h->SetMinimum(0); h->SetMaximum(1.1 * yTop);
                h->Draw("hist"); h->Draw("E same");
                TLatex tx; tx.SetNDC(); tx.SetTextSize(0.028);
                tx.DrawLatex(0.13, 0.955, Form("CE only tracks (evClass 0, no CE mix), %s angles, %zu tracks, %d phi bins of %.1f deg", nm[k], phs[k].size(), kNbPh, 360.0 / kNbPh));
                tx.DrawLatex(0.13, 0.92, Form("Unbinned fit N(#phi) #propto N_{0} (1 + P #upoint A_{eff} cos#phi), A_{eff} = %.4f at the #theta of these angles", am[k].Mean()));
                tx.DrawLatex(0.13, 0.885, Form("#bf{P = %.3f #pm %.3f (stat) #pm %.3f (syst)}, true P = %.2f", f.p, f.errFit, SplitPErr(f).syst, pTrue));
                tx.DrawLatex(0.13, 0.85, (std::string("total recon 8_megaCutTube: ") + phiCuts.substr(phiCuts.find("KE 90%"))).c_str());
                cF.SaveAs((dir + "/P_CE_fit_" + tag[k] + ".pdf").c_str());
            }
        }
        if (fc) fclose(fc);
    }
    AvgCosPages(phiTrk, dir + "/avgcos_fit.pdf", phiCuts, A, B.a.Err(), pTrue, dSyst, P); // avgcos_fit.pdf: the unbinned fit with the cosine averaged over the phi error of every track (PhiErrFits.h)
    printf(">>> wrote %s/P_table.md and P_result.csv\n", dir.c_str());
}
