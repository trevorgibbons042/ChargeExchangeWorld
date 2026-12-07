#include <TFile.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TLatex.h>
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
#include <string>
#include <vector>

#include "FitCore.h"
#include "PhiErrFits.h"
#include "CutFiles.h"

// P error budget of one run: the statistical, systematic, bias and dilution items of /Users/trevorg04/Desktop/P_fit_error_sources.md that one sim run can give, written to
// plots/11_errorBudget/: P_result.csv (item,quantity,value,error,note, one row per number: P = P_fit +- sigma_stat +- delta_syst, sigma_*, delta_*, D_*, closure) and P_table.md, the same as a tree. The summary text is printed to the terminal only.
// The sample is the total recon fit of F9_PlotReconNew.cpp's 6_megaCut (every recon track after the KE 90%, theta 0 to 1 degree, 1 hit per plane, at least 3 planes and exactly 1 recon track in the event cuts, the block phi fit in the est neutron frame),
// so P_fit and errFit here equal pAll and errAll of plots/6_ReconNew_1/6_megaCut/scan_stats.csv. The variations (cuts, fit range) are refits of the same rows.
// Items that need another sim or another ReconAngleAll run (efficiency, P = 0, seed road, plane weights, kTubeSigmas, H/C target mix) are written as "not computed".
namespace {
constexpr double kRad = 180.0 / M_PI;
struct Row {double thMin, thMax, phHalf, th2Min, th2Max, ph2Half, thetaRelND, phiRelND, zdcKEAllD, phiRelN, thetaRelN; int eventID, trackNo, evClass, nPlanesUsed, nPlanesHit, nTrackerHits, nRecoEv;};
struct Cuts {double ke = 0.90, thLo = 0.0, thHi = 1.0, phiTrim = 0.0; bool even = false, avgOne = true;}; // even: the even planes cut, not in the megaCut (F9)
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
    ForEachRowMT(t, {"thetaRelNDMin", "thetaRelNDMax", "phiRelNDHalf", "thetaRelNDBMin", "thetaRelNDBMax", "phiRelNDBHalf", "thetaRelND", "phiRelND", "zdcKEAllD", "fEvent", "evClass", "nPlanesUsed", "nPlanesHitEv", "nTrackerHitsEv", "nRecoEv", "phiRelN", "thetaRelN", "trackNo"}, "", [&](ULong64_t entry, const ROOT::RVecD& v){
        size_t k = 0;
        Row& x = rows[(size_t)entry];
        x.thMin = v[k++] * kRad; x.thMax = v[k++] * kRad; x.phHalf = v[k++]; x.th2Min = v[k++] * kRad; x.th2Max = v[k++] * kRad; x.ph2Half = v[k++];
        x.thetaRelND = v[k++]; x.phiRelND = v[k++]; x.zdcKEAllD = v[k++];
        x.eventID = (int)v[k++]; x.evClass = (int)v[k++]; x.nPlanesUsed = (int)v[k++]; x.nPlanesHit = (int)v[k++]; x.nTrackerHits = (int)v[k++]; x.nRecoEv = (int)v[k++]; x.phiRelN = v[k++]; x.thetaRelN = v[k++]; x.trackNo = (int)v[k++]; // nRecoEv: the fits (rows) of the event, from the Events tree
    });
    const auto settings = ReadSettings();
    const double apScale = settings.at("APScale"), beamKE = settings.at("BeamKE"), pTrue = settings.at("PPValue");
    const int maxPlanes = MaxTrackerHits();

    // the true CE of each event (ChargeExchange_values, the carbon CE rows): true phi and theta in the true neutron frame (deg), LastAP, LastT (model t), LastTheta (lab theta)
    TTree* ceT = OpenCut("cuts/cut_CE.root", "ChargeExchange_values");
    gROOT->cd();
    if (!ceT){Error("PErrorBudget", "no cuts/cut_CE.root"); return;}
    const auto ce = Columns(ceT, {"fEvent", "CEPhiNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "CEThetaNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "LastAP", "LastT", "LastTheta"});
    std::map<long long, size_t> byEvent;
    for (size_t i = 0; i < ce[0].size(); i++) byEvent.emplace((long long)ce[0][i], i);

    // select() runs 8 times (the baseline and 7 variations). The rows that pass the loosest cut set of those (KE 85%, theta to 1.2 degree, no avgOne, phi untrimmed) are listed once in the order of rows,
    // so each call scans that list and not every row. Keep it at least as loose as every Cuts used below.
    EventCut looseCut; looseCut.ke = 0.85 * beamKE; looseCut.theta = true; looseCut.thHi = 1.2;
    std::vector<const Row*> loose;
    for (const Row& x : rows){
        if (x.evClass < 0 || x.evClass > 2 || x.nPlanesUsed < 3 || x.nRecoEv != 1) continue;
        if (!PassEventCut(looseCut, x.zdcKEAllD, x.nPlanesUsed, x.nRecoEv, x.thetaRelND * kRad, x.nPlanesHit, x.nTrackerHits)) continue;
        loose.push_back(&x);
    }
    // the rows of a cut set (F9_PlotReconNew.cpp passes + inFit): every recon track, evClass 0 to 2
    const auto select = [&](const Cuts& c){
        std::vector<Sel> s;
        EventCut ec; ec.ke = c.ke * beamKE; ec.even = c.even; ec.maxPlanes = maxPlanes; ec.theta = true; ec.thLo = c.thLo; ec.thHi = c.thHi; ec.avgOne = c.avgOne; ec.firstTrack = true;
        for (const Row* xp : loose){
            const Row& x = *xp;
            if (x.evClass < 0 || x.evClass > 2) continue;
            const double th = x.thetaRelND * kRad;
            if (!PassEventCut(ec, x.zdcKEAllD, x.nPlanesUsed, x.nRecoEv, th, x.nPlanesHit, x.nTrackerHits)) continue; // F9 megaCut: no 2 plane tracks, only events with 1 recon track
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
    // round 2 (review/round2/fix_1.md, B3 B5 B11 A1): the ONE smear and the ONE D_actual of the budget are the all rows ones: every row with a CE truth row (evClass 0 to 2), A weighted, mean = sum(w x) / sum(w) with w = A of the row,
    // sem of that ratio from the per row terms w (x - mean). cosine false: x = A(recon theta) - A(true CE theta); true: x = cos(est n phi - true n phi) of the rows with an est n phi range. The CE rows only numbers (smearCE, mCos) stay as rows.
    const auto wMean = [&](const std::vector<Sel>& s, bool cosine){
        std::vector<double> xs, ws;
        double sw = 0, swx = 0;
        for (const Sel& q : s){
            if (q.ceIdx < 0 || q.cls > 2 || (cosine && !q.r1)) continue;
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

    // ---------- baseline: the megaCut total recon fit ----------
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
    c = base; c.avgOne = false; Cuts noAvg = c;
    const double dHit = variation("delta_hits_cut", "one hit per plane cut dropped", {{"no 1 hit per plane cut", noAvg}});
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
    for (int k = 0; k < 3; k++){std::vector<Sel> sk; for (const Sel& q : s0) if (q.cls == k) sk.push_back(q); smCls[k] = wMean(sk, false); dCls[k] = wMean(sk, true);}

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
    const double dPhi = d1.mean != 0 ? std::fabs(P * (DactAll / d1.mean - 1.0)) : 0.0;
    const double dPhiCE = d1.mean != 0 ? std::fabs(P * (Dact / d1.mean - 1.0)) : 0.0;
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
    // round 2 B5: a bias applied in the value is not also an error. P here is raw in the smear (kApplySmearBias false), so the full shift stays as the delta_theta smear uncertainty of this P; with the flag true it is corrected and only the error of the correction (sem of the smear) is left.
    // P_all_fixed corrects smear and D_actual, so it uses dSmearErr and dPhiCorrErr (the errors of the corrections) and drops the shifts (dSmear, dPhi, dPhiBlk) from its syst.
    const double dSmearErr = std::fabs(A - sm0.mean) > 0 ? std::fabs(P) * sm0.sem / std::fabs(A - sm0.mean) : 0.0;
    const double dSmearUse = kApplySmearBias ? dSmearErr : dSmear;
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
    const double sigStat = std::sqrt(sigFit * sigFit + sigPhi1 * sigPhi1 + sigPhi * sigPhi + sigTheta * sigTheta);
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
    // dHit (the 1 hit per plane cut dropped) is a purity change: 6 times more tracks, mostly non-CE, so its P shift is not an uncertainty. Its rows stay in P_result.csv, it is left out of delta_cuts.
    const double dCuts = std::sqrt(dKE * dKE + dTh * dTh + dPl * dPl + dFr * dFr);
    std::vector<std::pair<std::string, double>> deltas = {{"delta_phi est n frame phi range, D_actual against the range model", dPhi}, {"delta_theta est n frame theta range", dRange}, {"delta_theta block grid theta range (errARange2)", dRange2}, {"delta_theta block theta - true theta smear (smearBias); the shift when not applied in P, the error of the correction when applied", dSmearUse}, {"delta_model A, k", dModel}, {"delta_beam beam momentum spread", dBeam}};
    double dSq0 = 0;
    for (const auto& d : deltas) dSq0 += d.second * d.second;
    const double dSystBefore = std::sqrt(dSq0); // without delta_align
    if (al.ok) deltas.push_back({"delta_align tracker misalignment", al.d});
    double dSq = 0;
    for (const auto& d : deltas) dSq += d.second * d.second;
    const double dSyst = std::sqrt(dSq), sigTot = std::sqrt(sigStat * sigStat + dSq);
    const double pull = sigTot > 0 ? (P - pTrue) / sigTot : 0.0;
    // round 2 B5: the syst of P_all_fixed. Its factor corrects D_actual and the smear, so the shifts of those biases (delta_phi n frame, delta_phi block, delta_theta smear) leave it and the errors of the two corrections (sem of D_actual, sem of the smear) enter.
    const double dSystFix = std::sqrt(std::max(0.0, dSq - dPhi * dPhi - dSmearUse * dSmearUse) + dPhiCorrErr * dPhiCorrErr + dSmearErr * dSmearErr);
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

    std::string sum = fmt("P_summary, run %.0f blocks, %.0f neutrons, true P = %.3f, beam KE %.0f MeV\nsample: total recon, 6_megaCut (KE %.0f%%, theta 0 to 1 degree, 1 hit per plane, 3+ planes, 1 recon track per event), N = %.0f fit tracks\n\n", settings.at("nBlocks"), settings.at("TotalNeutrons"), pTrue, beamKE, 100 * base.ke, N);
    sum += fmt("P = %.4f  +-  %.4f (stat)  +-  %.4f (syst)\n", P, sigStat, dSyst);
    if (atBound) sum += fmt("WARNING the fit is at the +-1 bound (P before correction = %.4f): the likelihood maximum is outside [-1, 1], so errFit and the bootstrap (%.4f) are not Gaussian errors, and the corrected P can exceed 1\n", u.pRaw, bs.sd);
    sum += "\nP FIT UNCERTAINTY\n";
    sum += fmt("1. sigma_P (stat) = %.4f = errFit %.4f (+) sigma_phi %.4f (+) sigma_AP %.4f; bootstrap %.4f\n", sigStat, sigFit, sigPhi, sigTheta, bs.sd);
    sum += fmt("   a. sigma_phi = %.5f (std(D_block)/sqrt(N) over the fit tracks, N = %.0f)\n", sigPhi, d2.n);
    sum += fmt("   b. sigma_AP = %.5f (sigma_t = sigma_theta, std(A)/sqrt(N) over the fit tracks, N = %.0f)\n", sigTheta, N);
    sum += fmt("2. delta_P (syst) = %.4f, each on P (quadrature):\n", dSyst);
    for (const auto& d : deltas) sum += fmt("   %.5f  ", d.second) + d.first + "\n";
    if (al.ok){
        sum += fmt("   delta_align theta only %.5f, phi only %.5f (rms about the nominal P over %.0f seeds; rms dTheta %.5f deg, rms dPhi %.5f deg); mean P shift %+.5f (included in the rms)\n", al.dTh, al.dPh, (double)al.nSeed, al.rmsTh, al.rmsPh, al.pShift);
        sum += fmt("   syst before align %.5f (%.2f%% of P), after align %.5f (%.2f%% of P)\n", dSystBefore, 100.0 * dSystBefore / std::fabs(P), dSyst, 100.0 * dSyst / std::fabs(P));
    } else sum += fmt("   delta_align not computed (no cuts/misalign_tracks.root); syst %.5f (%.2f%% of P)\n", dSyst, 100.0 * dSyst / std::fabs(P));
    if (al.ok) sum += fmt("   delta_align uses the %s frame shifts; the same with the lab frame shifts (old definition) %.5f (theta only %.5f, phi only %.5f), mean P shift %+.5f; %.0f of %.0f joined rows have a finite est n shift, %.0f duplicate keys\n", al.haveN ? "est n" : "lab (no est n columns in the tree)", al.dLab, al.dThLab, al.dPhLab, al.pShiftLab, (double)al.nFinN, (double)al.nJoin, (double)al.nDup);
    sum += fmt("   delta_cuts %.5f = KE %.5f, theta %.5f, planes %.5f, fit range %.5f in quadrature (shifts beyond statistics; the 1 hit per plane shift %.5f is not included, it is a purity change)\n", dCuts, dKE, dTh, dPl, dFr, dHit);
    if (bootDiffers) sum += fmt("WARNING bootstrap sd %.4f and errFit %.4f differ by %.0f%% (more than 20%%): the likelihood error is not reliable at this N\n", bs.sd, sigFit, 100.0 * bootRel);
    sum += fmt("   D_actual %.4f (CE rows) / %.4f +- %.4f (all rows, A weighted, N %.0f, the one used); smearBias %+.5f (CE rows) / %+.5f +- %.5f (all rows, A weighted, the one used everywhere in this budget)\n", Dact, DactAll, dAll.sem, nAllTruth, smCE.mean, smearAll, sm0.sem);
    sum += fmt("   by evClass 0 / 1 / 2: D_actual %.4f / %.4f / %.4f, smearBias %+.5f / %+.5f / %+.5f (rows %.0f / %.0f / %.0f); <A> CE block %.5f, all rows %.5f, f0 %.4f, f0 <A>_CE / <A>_all %.4f\n", dCls[0].mean, dCls[1].mean, dCls[2].mean, smCls[0].mean, smCls[1].mean, smCls[2].mean, smCls[0].n, smCls[1].n, smCls[2].n, mAB.mean, A, f0, A != 0 ? f0 * mAB.mean / A : 0.0);
    if (sigStat > 1.1 * bs.sd) sum += fmt("WARNING sigma_stat %.4f exceeds the bootstrap sd %.4f by more than 10%% (sigma_phi and sigma_AP overlap errFit; review/round2 B9)\n", sigStat, bs.sd);
    if (truthNote) sum += fmt("NOTE the truth P = %.3f is the PPValue only: PPSigma %.3f, IPAxis (%.3f, %.3f, %.3f), PrecessDeg %.3f, AnglePrecess %.3f differ from the defaults, so the true polarization along the fit axis may not be PPValue (pull unchanged)\n", pTrue, tPPSigma, tIPX, tIPY, tIPZ, tPrecDeg, tAnglePrec);
    sum += "   not computed (need other runs) efficiency, seed road, plane weights, kTubeSigmas, H/C target mix\n";
    sum += "\nDILUTION (shown, not in the +- sums)\n";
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
    sum += fmt("4. DAP, Dtheta: P before any correction = %.4f\n", u.pRaw);
    sum += fmt("   Ddelta_ntheta est n frame theta - true n frame theta (smearBias) %+.5f, would shift P by %+.4f (not applied)\n", sm0.mean, P * (A / (A - sm0.mean) - 1.0));
    sum += fmt("   delta_phi block grid phi range, spread of D_block %.4f (information, not in delta_syst); delta_theta block theta - true theta smear (smearBias), shift of P %.4f, in delta_syst\n", dPhiBlk, dSmear);
    if (chi.ok) sum += fmt("\nchi2 fit of P in 36 phi bins, the phi and theta error of every track in the bin errors: P = %.4f +- %.4f (stat), chi2 / ndf = %.1f / %d\n", chi.p, chi.err, chi.chi2, chi.ndf);
    sum += fmt("\nCLOSURE: P - P_true = %+.4f, pull = %+.3f (total error %.4f)\n", P - pTrue, pull, sigTot);

    // P_table.md, the same numbers as a markdown table
    // errors on A_eff first (the AP terms, A_eff units and relative), then the errors on P; "-" where a term acts on P only
    const double aSigTh = B.a.StatErr(), aRng = B.a.RangeErr(), aRng2 = B.a.RangeErr2(), aMod = std::fabs(A) * kModelAFrac, aBeam = B.a.BeamErr();
    const double aSm = std::fabs(sm0.mean); // the smear bias is already an A_eff shift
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
                 {"├─ errFit (likelihood)", pCell(sigFit)},
                 {"├─ σ_φ  stat of the est n frame φ range", pCell(sigPhi1)},
                 {"├─ σ_φ  stat of the block grid φ range", pCell(sigPhi)},
                 {"└─ σ_AP  stat of θ over the tracks (σ_t)", pCell(sigTheta)},
                 {"δ_P (syst)  [on P]", pCell(dSyst)},
                 {"├─ δ_cuts  cut and fit range variations (information, not in δ_syst)", pCell(dCuts)},
                 {"├─ δ_φ", pCell(dPhiTot)},
                 {"│  ├─ δ_φ  est n frame φ range, D_actual against the range model", pCell(dPhi)},                 {"│  └─ δ_φ  block grid φ range, spread of D_block (information, not in δ_syst)", pCell(dPhiBlk)},
                 {"└─ δ_AP  [on P, |P| × the relative A_eff error]", pCell(pAP)},
                 {"   ├─ δ_t", pCell(pT)},
                 {"   │  ├─ δ_θ  est n frame θ range", pCell(dRange)},
                 {"   │  ├─ δ_θ  block grid θ range (errARange2)", pCell(dRange2)},
                 {"   │  ├─ δ_θ  block θ - true θ smear (smearBias)", pCell(dSmearUse)},
                 {"   │  └─ δ_beam  beam spread", pCell(dBeam)},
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
                 {"   │  ├─ δ_θ  block θ - true θ smear (smearBias)", aCell(aSm)},
                 {"   │  └─ δ_beam  beam spread", aCell(aBeam)},
                 {"   └─ δ_model  A, k", aCell(aMod)}};
    if (al.ok){
        size_t k = 0;
        while (k < aTree.size() && aTree[k].first.rfind("└─ δ_AP", 0) != 0) k++;
        aTree.insert(aTree.begin() + k, {"├─ δ_align  tracker misalignment, sd of A_eff over the seeds (its effect on P is in δ_P)", aCell(al.aSd)});
    }
    md += block(aTree);
    md += "- δ_AP and its terms are the same in both trees: P carries the relative A_eff error. σ_AP is σ_t, the stat of θ over the tracks, std(A)/√N, and σ_φ is std(D_block)/√N; σ_AP may overlap errFit, both come from the same tracks. δ_AP is the syst side, δ_t and δ_model in quadrature.\n";
    md += "- δ_φ is half the P span when every track's est n frame φ moves by −h and +h (h the φ range half-width), refit. δ_t is δ_θ and δ_beam in quadrature (both act through t). δ_θ is half the A_eff span of the θ range, δ_model the A, k envelope (no covariance), δ_beam the ±1σ beam momentum spread propagated.\n";
    md += "- Not computed: efficiency, seed road, plane weights, kTubeSigmas, H/C target mix.\n\n";

    md += "## 2. Dilution (not in the ± sums)\n\nThe relative error in brackets: Dσ_con and Dδ_CEXS against f0, Dσ_track against |Dtrack|.\n\n";
    const auto rCell = [&](double v, double base, const char* f){return std::string(Form(f, v)) + Form(" (%.2f%%)", 100.0 * std::fabs(v) / std::fabs(base));};
    md += block({{fmt("Dcon  f0 = %.3f (CE only), f1 = %.3f (CE + CE mix), not applied", f0, f1), ""},
                 {"└─ Dσ_con  binomial error of f0", rCell(sigCon, f0, "%.4f")},
                 {haveTrk ? fmt("Dtrack  = fraction of true CE protons in a pure track, a loss of N and not a dilution of P, not applied (1 / Dtrack would be %.4f)", 1.0 / Dtrk) : std::string("Dtrack  not applied"), haveTrk ? pv(Dtrk) : std::string("not computed")},
                 {"├─ Dσ_track", haveTrk ? rCell(sigTrk, Dtrk, "%.4f") : std::string("not computed")},
                 {fmt("D_N  N of the CE recon tracks, factor on P 1 / f0 = %.4f, not applied", f0 > 0 ? 1.0 / f0 : 1.0), pv(f0)},
                 {"└─ Dδ_CEXS  A, α, c1", rCell(dCEXS, f0, "%.4f")}});
    md += haveTrk ? fmt("- Dtrack = CE child protons with a pure reconstructed track (all hits one track ID) over the CE child protons with 2 or more tracker hits, no cuts (F8_TrackerFits.cpp), %.0f of %.0f; Dσ_track is binomial.\n", nPureTrueCE, nTrueTrCE) : std::string("- Dtrack not computed: no true tracks with 2+ tracker hits in cuts/cut_events.root, rerun ReconAngleAll.cpp.\n");
    md += fmt("- Dδ_CEXS is half the f0 span when the CE only count is scaled by σ_min/σ = %.3f and σ_max/σ = %.3f, the np CE cross section over all 8 corners of A, α, c1 at their errors (g0, g1, c0 held at nominal), at the beam s. CE only recon N = %.0f ± %.0f.\n", rMin, rMax, nCls[0], dNCE);

    md += fmt("- Dδ_θ would shift P by %+.4f; it is measured and not applied (kApplySmearBias in FitCore.h).\n", P * (A / (A - sm0.mean) - 1.0));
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
                     {"│  ├─ δ_θ  block θ - true θ smear (smearBias)", aCell(aSm)},
                     {"│  └─ δ_beam  p_beam spread", aCell(aBeam)},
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
                  "- **δ_beam** is |A_i| × the relative beam spread effect. The mean is |A_avg| × the same factor, since the factor is the same for every track.\n"
                  "- **δ_model** is |A_i| × the relative A and k error. The mean is |A_avg| × the same factor.\n"
                  "- σ_AP (stat) is the one that is not a mean: sd(A_i) / √N.\n";
        }
        std::ofstream o(dir + "/A_table.md"); o << at;
    }
    // P_result.csv: every number of the budget; the rows of the totals first, then the variations and the not computed items collected above. F9_PlotReconNew.cpp reads the item P rows (P +- stat +- syst on the total recon fit plot of 6_megaCut)
    const std::string earlyRows = csvRows;
    csvRows.clear();
    row("P", "P", P); row("P", "sigma_stat", sigStat); row("P", "delta_syst", dSyst); row("P", "sigma_total", sigTot); row("P", "P_true", pTrue); row("P", "P - P_true", P - pTrue); row("P", "pull", pull); row("P", "P_before_correction", u.pRaw);
    row("P_Dcon_fixed", "P", pCon, "P / f0"); row("P_Dcon_fixed", "sigma_stat", sCon); row("P_Dcon_fixed", "delta_syst", yCon, "includes Dsigma_con and Ddelta_con"); row("P_Dcon_fixed", "pull", pullOf(pCon, sCon, yCon));
    row("P_all_fixed", "P", pFix, "P / f0; the applied phi range dilution replaced by D_actual of all rows (P * dil / D_actual; the old factor was 1 / D_block) and the A_eff smear shift of all rows; Dtrack is not a dilution of P"); row("P_all_fixed", "factor on P", fAll); row("P_all_fixed", "sigma_stat", sFix); row("P_all_fixed", "delta_syst", yFix, "includes Dsigma_con and Ddelta_con and the errors of the D_actual and smear corrections; the shifts delta_phi and delta_phi_block and delta_theta_smear are corrected in P and not in it"); row("P_all_fixed", "delta_syst before Dcon scaling", dSystFix, "delta_syst without the corrected biases"); row("P_all_fixed", "error of D_actual correction on P", dPhiCorrErr); row("P_all_fixed", "error of smear correction on P", dSmearErr); row("P_all_fixed", "pull", pullOf(pFix, sFix, yFix));
    if (chi.ok){row("P_chi2", "P", chi.p, "chi2 fit in 36 phi bins, phi and theta error of every track in the bin errors"); row("P_chi2", "sigma_stat", chi.err); row("P_chi2", "chi2", chi.chi2); row("P_chi2", "ndf", chi.ndf);}
    row("P_stat", "errFit", sigFit); row("P_stat", "sigma_phi est n range", sigPhi1); row("P_stat", "sigma_phi block grid", sigPhi); row("P_stat", "sigma_AP", sigTheta); row("P_stat", "bootstrap sd", bs.sd, "200 resamples");
    row("P_syst", "delta_phi", dPhiTot); row("P_syst", "delta_phi_nframe", dPhi, "all rows D_actual (DactAll)"); row("P_syst", "delta_phi_nframe_CE_rows", dPhiCE, "CE only D_actual; row only, not in delta_syst"); row("P_syst", "delta_phi_block", dPhiBlk, "spread of D_block over the fit tracks; information, equals sigma_phi*sqrt(N), not in delta_syst"); row("P_syst", "delta_phi_block_rigid_shift", dPhiBlkShift, "the old rigid +-h2 shift; not in delta_syst"); row("P_syst", "delta_AP", pAP); row("P_syst", "delta_t", pT); row("P_syst", "delta_theta", dRange); row("P_syst", "delta_theta_block_range", dRange2, "errARange2; in delta_syst"); row("P_syst", "delta_theta_smear", dSmear, "full shift of P from the smear bias"); row("P_syst", "delta_theta_smear_in_syst", dSmearUse, "the shift when the smear is not applied in P; the error of the correction when applied"); row("P_syst", "delta_beam", dBeam); row("P_syst", "delta_model", dModel);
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
            TCanvas cP("cPts", "tracks with their phi and theta error", 1500, 650);
            cP.Divide(2, 1, 0.0, 0.0);
            const char* names[2] = {"est n range half width", "|block #minus true pos|"};
            TGraphErrors* gs[2] = {&gP, &gB};
            std::vector<TH1D*> frames;
            for (int k = 0; k < 2; k++){
                TVirtualPad* pd = cP.cd(k + 1);
                pd->SetLeftMargin(0.1); pd->SetRightMargin(0.03); pd->SetTopMargin(0.24); pd->SetBottomMargin(0.12);
                TH1D* hP = new TH1D(Form("hPts%d", k), "", 10, kBlockPhiLo, kBlockPhiHi); frames.push_back(hP);
                hP->SetStats(0); hP->SetTitle(";#phi est n frame (degrees);#theta est n frame (degrees)");
                hP->SetMinimum(0.0); hP->SetMaximum(1.0);
                hP->Draw("axis");
                gs[k]->Draw("PZ same"); // Z: no end caps, the caps are as big as the bars of a short bar
                TLatex tp; tp.SetNDC(); tp.SetTextSize(0.04);
                if (k == 0){
                    tp.SetTextSize(0.03);
                    tp.DrawLatex(0.12, 0.95, "CE recon tracks, total recon 6_megaCut");
                    tp.DrawLatex(0.12, 0.91, "KE 90%, #theta 0 to 1 deg, 1 hit per plane, 3+ planes,");
                    tp.DrawLatex(0.12, 0.87, "1 recon track per event");
                    tp.DrawLatex(0.12, 0.83, Form("all %zu tracks, %zu with all four bars", nAll, nOk));
                    tp.SetTextSize(0.04);
                }
                tp.DrawLatex(0.12, k == 0 ? 0.78 : 0.95, Form("%s, horizontal bar #phi, vertical bar #theta", names[k]));
            }
            cP.Print((dir + "/track_points.pdf").c_str());
            // track_points_combined.pdf: the two errors of every track added in quadrature, one bar per axis: phi sqrt(green^2 + blue^2) horizontal, theta sqrt(green^2 + blue^2) vertical
            TGraphErrors gC;
            for (size_t i = 0; i < nAll; i++){gC.SetPoint((int)i, xs[i], ys[i]); gC.SetPointError((int)i, std::hypot(e1[i], e2[i]), std::hypot(f1[i], f2[i]));}
            gC.SetMarkerStyle(20); gC.SetMarkerSize(0.02); gC.SetLineWidth(1); gC.SetLineColor(kRed + 1); gC.SetMarkerColor(kRed + 1);
            TCanvas cC("cComb", "combined error of every track", 1000, 650);
            cC.SetLeftMargin(0.1); cC.SetRightMargin(0.03); cC.SetTopMargin(0.24); cC.SetBottomMargin(0.12);
            TH1D hC("hComb", "", 10, kBlockPhiLo, kBlockPhiHi);
            hC.SetStats(0); hC.SetTitle(";#phi est n frame (degrees);#theta est n frame (degrees)");
            hC.SetMinimum(0.0); hC.SetMaximum(1.0);
            hC.Draw("axis");
            gC.Draw("PZ same");
            TLatex tc; tc.SetNDC(); tc.SetTextSize(0.03);
            tc.DrawLatex(0.12, 0.95, "CE recon tracks, total recon 6_megaCut");
            tc.DrawLatex(0.12, 0.91, "KE 90%, #theta 0 to 1 deg, 1 hit per plane, 3+ planes,");
            tc.DrawLatex(0.12, 0.87, "1 recon track per event");
            tc.DrawLatex(0.12, 0.83, Form("all %zu tracks", nAll));
            tc.SetTextSize(0.04);
            tc.DrawLatex(0.12, 0.78, "est n range and |block #minus true pos| in quadrature, horizontal bar #phi, vertical #theta");
            cC.Print((dir + "/track_points_combined.pdf").c_str());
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
    const std::string phiCuts = "all recon tracks, 6_megaCut, KE 90%, #theta 0 to 1 deg, 1 hit per plane, 3+ planes, 1 recon track per event";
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
            tU.DrawLatex(0.13, 0.92, Form("A_{avg} = %.5f #pm %.5f, all recon tracks, 6_megaCut, KE 90%%, #theta 0 to 1 deg, 1 hit per plane, 3+ planes, 1 recon track per event", A, B.a.Err()));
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
        tS.DrawLatex(0.13, 0.92, "all recon tracks, 6_megaCut, KE 90%, #theta 0 to 1 deg, 1 hit per plane, 3+ planes, 1 recon track per event");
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
        // pages 3 to 6 in the style of pages 1 and 2: the block miss (block phi - true position fit phi, est n frame, 7_blockDiff_phi, signed) on all and zoomed, then the horizontal bar of track_points_combined.pdf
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
            h.SetStats(0); h.SetLineColor(col); h.SetLineWidth(2); // blue for the block (as in track_points.pdf), red for the combined bar, orange (CE colour) for est n - true n on pages 1 and 2
            h.SetTitle(Form(";%s;%s", xlab, "tracks"));
            cD.Clear(); cD.SetLogy(logy);
            if (logy){h.SetMinimum(0.5); h.SetMaximum(3 * h.GetMaximum());} else {h.SetMinimum(0); h.SetMaximum(1.2 * h.GetMaximum());}
            h.Draw("HIST E");
            TLatex tp; tp.SetNDC(); tp.SetTextSize(0.028);
            tp.DrawLatex(0.12, 0.955, Form("%s, %s of %zu CE recon tracks", what, lim < 100 ? Form(posOnly ? "zoom 0 to %.0f deg" : "zoom #pm%.0f deg", lim) : "distribution", nTr));
            tp.DrawLatex(0.12, 0.92, "total recon 6_megaCut: KE 90%, #theta 0 to 1 deg, 1 hit per plane, 3+ planes, 1 recon track per event");
            tp.DrawLatex(0.12, 0.885, Form("mean %+.2f deg, median |#Delta#phi| %.2f deg, 68%% of the values within %.2f deg, %.1f%% beyond 30 deg", mv.mean, md, w68, v.empty() ? 0.0 : 100.0 * nBeyond / v.size()));
            cD.Print((pdfD + (pgNo++ == 0 ? "(" : "") + (last ? ")" : "")).c_str());
        };
        dphiPage(vRng, 180.0, 360, true, "the est n range half width (phiRelNDHalf)", "the est n frame #phi range of the track, #Delta#phi (degrees)", false, vBlk.size(), kGreen + 2, true);
        dphiPage(vRng, 5.0, 100, false, "the est n range half width (phiRelNDHalf)", "the est n frame #phi range of the track, #Delta#phi (degrees)", false, vBlk.size(), kGreen + 2, true);
        dphiPage(vBlk, 180.0, 360, true, "the block miss, |block #phi #minus true position fit #phi|", "|block #phi #minus true position fit #phi| of the track, #Delta#phi (degrees)", false, vBlk.size(), kBlue, true);
        dphiPage(vBlk, 5.0, 100, false, "the block miss, |block #phi #minus true position fit #phi|", "|block #phi #minus true position fit #phi| of the track, #Delta#phi (degrees)", false, vBlk.size(), kBlue, true);
        dphiPage(vBar, 180.0, 360, true, "the combined bar of track_points_combined.pdf", "the bar of the track, #Delta#phi (degrees)", false, vBlk.size(), kRed + 1, true);
        dphiPage(vBar, 5.0, 100, false, "the combined bar of track_points_combined.pdf", "the bar of the track, #Delta#phi (degrees)", true, vBlk.size(), kRed + 1, true);
    }
    AvgCosPages(phiTrk, dir + "/avgcos_fit.pdf", phiCuts, A, B.a.Err(), pTrue, dSyst, P); // avgcos_fit.pdf: the unbinned fit with the cosine averaged over the phi error of every track (PhiErrFits.h)
    printf(">>> wrote %s/P_table.md and P_result.csv\n", dir.c_str());
}
