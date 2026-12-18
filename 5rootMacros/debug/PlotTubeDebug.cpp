#include <TFile.h>
#include <TChain.h>
#include <TTree.h>
#include <TEntryList.h>
#include <TGaxis.h>
#include <TH2F.h>
#include <TEllipse.h>
#include <TColor.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TH1F.h>
#include <TBox.h>
#include <TGraph.h>
#include <TLine.h>
#include <TMarker.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "../FitCore.h"
#include "../TreeColumns.h"
#include "../CeTracks.h"

// Troubleshooting plot of the vertex tube of ReconAngleAll.cpp (the tube* and *N branches of AnglesRaw). Not part of run_all.sh or plot.sh: run it by hand from a run folder, after ReconAngleAll. The copy steps leave debug/ out, so copy 5rootMacros/debug/ into the run folder as debug/ (the ../FitCore.h includes then find the headers of the run folder), or run it by its path from the run folder with the macros in 5rootMacros/.
//   root -l -b -q 'PlotTubeDebug.cpp'                    two example CE events (different tube blocks, 5+ tracker hits)
//   root -l -b -q 'PlotTubeDebug.cpp(26079)'             one event: event 26079 (any event of AnglesRaw, not only CE ones)
//   root -l -b -q 'PlotTubeDebug.cpp(-1, 3, 6)'          3 examples with 6+ tracker hits
// Per event, x(z) and y(z) side by side: the full stack (carbon blocks gray, tracker planes green dashed, tracker block hits, the block-position fit dashed blue, the tube pink, the true vertex a red star)
// and below it a zoom on the tube block, with the tube at its true width. The text on the right gives the true vertex, the tube, the neutron theta and phi range and the true neutron direction.
// The pdf goes to tube_debug/ in the run folder. python3 python/crop_pdfs.py tube_debug crops it to its content (ROOT puts the figure in a corner of an A4 page).

// The tracker block hits of an event from the raw TrackerHitsAll (every charged track that entered a tracker): u = block position (fDx for a = 0, fDy for a = 1) at z = fDz.
// ut, zt: the same hits at their true position (fX or fY at fZ).
// All the picked events are read in one pass over TrackerHitsAll on all threads (TubeHitsLoad, Columns), then TubeHits only looks them up. A TTree::Draw per track and axis scanned the whole chain on one thread each time.
typedef std::array<std::vector<double>, 8> HitCols; // fDx, fDy, fDz, fX, fY, fZ, ParentID, TrackID
static std::map<int, HitCols>& HitCache(){static std::map<int, HitCols> c; return c;}
static std::map<int, std::set<int>>& CeSet(){static std::map<int, std::set<int>> c; return c;} // event -> track IDs of the CE neutrons (CarbonCeTracks); a hit is a CE proton when its ParentID is in the set
static void TubeHitsLoad(TChain& pi, const std::vector<int>& events){
    std::string filter;
    for (const int e : events) filter += (filter.empty() ? "" : "||") + std::string("fEvent==") + std::to_string(e);
    const auto c = Columns(&pi, {"fEvent", "fDx", "fDy", "fDz", "fX", "fY", "fZ", "ParentID", "TrackID"}, "boundaryType==0&&(" + filter + ")");
    for (size_t i = 0; i < c[0].size(); i++){
        HitCols& h = HitCache()[(int)c[0][i]];
        for (int k = 0; k < 8; k++) h[k].push_back(c[1 + k][i]);
    }
}
// the tracks of the event: the hits of each track ID (z, block position u) sorted by z, so a line through them runs from the first to the last hit. ce: the track is a CE proton (ParentID in CeSet)
struct HitTrack {bool ce; std::vector<std::array<double, 2>> pts;};
static std::vector<HitTrack> TubeTracks(int ev, int a){
    std::vector<HitTrack> out;
    const auto it = HitCache().find(ev); if (it == HitCache().end()) return out;
    const auto ce = CeSet().find(ev);
    std::map<int, HitTrack> byId;
    for (size_t j = 0; j < it->second[2].size(); j++){
        HitTrack& tr = byId[(int)it->second[7][j]];
        if (ce != CeSet().end() && ce->second.count((int)it->second[6][j])) tr.ce = true;
        tr.pts.push_back({it->second[2][j], it->second[a][j]});
    }
    for (auto& kv : byId){std::sort(kv.second.pts.begin(), kv.second.pts.end()); out.push_back(kv.second);}
    return out;
}
// true when the event has at least one non-CE track with 2+ hits and none of them touches the CE track. A non-CE track touches when its first hit (lowest z) lies within touchMm in x and y of a CE hit in the same plane:
// the other tracks are mostly secondaries born at the CE proton's hits, and their lines then fan out from the CE dots.
// the same tracks with the x and y of every hit (block positions) at once, sorted by z, for the x vs y view. The order of the tracks (by track ID) and the CE flag are those of TubeTracks, so the colours match the z panels
struct HitTrackXY {bool ce; std::vector<std::array<double, 3>> pts;}; // z, x, y
static std::vector<HitTrackXY> TubeTracksXY(int ev){
    std::vector<HitTrackXY> out;
    const auto it = HitCache().find(ev); if (it == HitCache().end()) return out;
    const auto ce = CeSet().find(ev);
    std::map<int, HitTrackXY> byId;
    for (size_t j = 0; j < it->second[2].size(); j++){
        HitTrackXY& tr = byId[(int)it->second[7][j]];
        if (ce != CeSet().end() && ce->second.count((int)it->second[6][j])) tr.ce = true;
        tr.pts.push_back({it->second[2][j], it->second[0][j], it->second[1][j]});
    }
    for (auto& kv : byId){std::sort(kv.second.pts.begin(), kv.second.pts.end()); out.push_back(kv.second);}
    return out;
}
static bool TubeOtherNotTouching(int ev, double touchMm){
    const auto it = HitCache().find(ev); if (it == HitCache().end()) return false;
    const auto ce = CeSet().find(ev);
    const HitCols& h = it->second;
    std::map<int, std::vector<size_t>> byId;
    std::vector<size_t> ceHits;
    for (size_t j = 0; j < h[2].size(); j++){
        if (ce != CeSet().end() && ce->second.count((int)h[6][j])) ceHits.push_back(j);
        else byId[(int)h[7][j]].push_back(j);
    }
    int nOther = 0;
    for (const auto& kv : byId){
        if (kv.second.size() < 2) continue;
        nOther++;
        size_t first = kv.second[0];
        for (const size_t j : kv.second) if (h[2][j] < h[2][first]) first = j;
        for (const size_t c : ceHits) if (std::fabs(h[2][c] - h[2][first]) < 1.0 && std::hypot(h[0][c] - h[0][first], h[1][c] - h[1][first]) < touchMm) return false;
    }
    return nOther > 0;
}
// the hits of the CE protons of the event (children of a CE neutron), at the block position
static void TubeCEHits(int ev, int a, std::vector<double>& u, std::vector<double>& z){
    u.clear(); z.clear();
    const auto it = HitCache().find(ev); const auto ce = CeSet().find(ev);
    if (it == HitCache().end() || ce == CeSet().end()) return;
    for (size_t j = 0; j < it->second[2].size(); j++) if (ce->second.count((int)it->second[6][j])){u.push_back(it->second[a][j]); z.push_back(it->second[2][j]);}
}
static void TubeHits(int ev, int a, std::vector<double>& u, std::vector<double>& z, std::vector<double>& ut, std::vector<double>& zt){
    u.clear(); z.clear(); ut.clear(); zt.clear();
    const auto it = HitCache().find(ev);
    if (it == HitCache().end()) return;
    u = it->second[a]; z = it->second[2]; ut = it->second[3 + a]; zt = it->second[5];
}

void PlotTubeDebug(int event = -1, int nTracks = 2, int minHits = 5, bool plain = false){ // plain: no legend, no CE highlight (the CE track is drawn like the others, no ring, no block-position fit), pdf name gets _plain
    ROOT::EnableImplicitMT(NThreads());
    const auto s = ReadSettings();
    const StackLayout layout = StackZ(s);
    const double half = s.at("CarbonThickness") * 500.0, zdc = StackZ(s).zdcFront; // z of the ZDC front face
    const double zStart = layout.blockZ.front() - half; // the full view runs from the front face of the first carbon block to the back of the last tracker plane (zEnd)
    const double rad2d = 180.0 / M_PI;
    constexpr double kTubeSigmas = 2.0; // the tube radius is this many sigma of the fit, the same number as kTubeSigmas in ReconAngleAll.cpp
    constexpr double kTrackerMm = 0.5;  // thickness of a tracker plane in the sim (z, mm), drawn to scale
    constexpr double kTouchMm = 10.0;   // an other track touches the CE track when its first hit is this close (x, y, same plane) to a CE hit
    const int kCeBlue = TColor::GetColor("#0072B2"); // the CE track and its fit, Okabe-Ito blue (colour blind friendly)
    const double zEnd = layout.planeZ.back() + kTrackerMm / 2; // the back of the last tracker plane
    constexpr double kBeamSigmaX = 0.0055, kBeamSigmaY = 0.003, kBeamSigmaZ = 15.0; // beam spot sigma (mm), the same numbers as in ReconAngleAll.cpp
    constexpr double kBeamDiv = 0.001; // beam divergence of the gun, gaussian sigma 1 mrad in x and in y (5generator.cc, randPAngle)
    CarbonCeTracks(layout.blockZ, half, zdc, CeSet(), "PlotTubeDebug"); // false = no highlight of the CE protons

    TFile fa("cuts/cut_angles_all.root");
    TTree* t = (TTree*)fa.Get("AnglesRaw");
    if (!t){Error("PlotTubeDebug", "no AnglesRaw in cuts/cut_angles_all.root (run ReconAngleAll.cpp)"); return;}
    if (!t->GetBranch("tubeRadius")){Error("PlotTubeDebug", "AnglesRaw has no tube branches (rerun ReconAngleAll.cpp)"); return;}
    TChain pi("TrackerHitsAll");
    pi.Add("output0_t*.root");

    int fromCE, evCl, evn, blk, nh; // evCl: evClass of the track, 0 = every hit of the fit is a CE proton (CE only), 1 = CE and other particles (CE mix), 2 = no CE hit
    double thB, phB, z0, z1, x0, y0, x1, y1, rad, xv, yv, zv, x0D, bxD, y0D, byD, thLo, thHi, phMid, phHalf;
    t->SetBranchAddress("isFromCE", &fromCE); t->SetBranchAddress("evClass", &evCl); t->SetBranchAddress("fEvent", &evn);
    t->SetBranchAddress("thetaRelND", &thB); t->SetBranchAddress("phiRelND", &phB); // the block fit angle (rad)
    t->SetBranchAddress("tubeBlock", &blk); t->SetBranchAddress("nHits", &nh);
    t->SetBranchAddress("tubeZ0", &z0); t->SetBranchAddress("tubeZ1", &z1); t->SetBranchAddress("tubeX0", &x0); t->SetBranchAddress("tubeY0", &y0);
    t->SetBranchAddress("tubeX1", &x1); t->SetBranchAddress("tubeY1", &y1); t->SetBranchAddress("tubeRadius", &rad);
    t->SetBranchAddress("xVertexOut", &xv); t->SetBranchAddress("yVertexOut", &yv); t->SetBranchAddress("zVertexOut", &zv);
    t->SetBranchAddress("x0DOut", &x0D); t->SetBranchAddress("bxDOut", &bxD); t->SetBranchAddress("y0DOut", &y0D); t->SetBranchAddress("byDOut", &byD);
    t->SetBranchAddress("thetaNMin", &thLo); t->SetBranchAddress("thetaNMax", &thHi); t->SetBranchAddress("phiNMid", &phMid); t->SetBranchAddress("phiNHalf", &phHalf);

    // the true neutron direction at the CE: fEvent -> direction of the last CE row of the event
    std::map<int, std::array<double, 3>> nDir;
    std::map<int, double> ceZ; // fEvent -> z of the CE (the true vertex, ChargeExchange_values fZ). AnglesRaw zVertexOut sits 25 mm behind the block (the tracker plane), so it cannot tell a vertex inside a block
    if (TFile* fc = TFile::Open("cuts/cut_CE.root")){
        if (TTree* ce = (TTree*)fc->Get("ChargeExchange_values")){
            int e; double dx, dy, dz, cz = NAN;
            ce->SetBranchAddress("fEvent", &e); ce->SetBranchAddress("fZ", &cz);
            ce->SetBranchAddress("CENDirX", &dx); ce->SetBranchAddress("CENDirY", &dy); ce->SetBranchAddress("CENDirZ", &dz);
            for (Long64_t i = 0; i < ce->GetEntries(); i++){ce->GetEntry(i); nDir[e] = {dx, dy, dz}; ceZ[e] = cz;}
        }
        fc->Close();
    }

    // the physics list angle of the CE neutron (degrees, neutron frame, the same columns as PickTubeEvents.cpp): fEvent -> theta, phi
    std::map<int, std::array<double, 7>> phys; // theta, phi (neutron frame, deg), then the CE vertex x, y, z (mm) and the lab theta, phi (rad) of the CE proton, for the line of its real direction
    {
        TFile fp("cuts/cut_CE.root");
        if (TTree* ce = (TTree*)fp.Get("ChargeExchange_values")){
            const auto v = Columns(ce, {"fEvent", "CEThetaNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "CEPhiNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "fX", "fY", "fZ", "LastTheta", "LastPhiLab"});
            for (size_t i = 0; i < v[0].size(); i++) phys[(int)v[0][i]] = {v[1][i], v[2][i], v[3][i], v[4][i], v[5][i], v[6][i], v[7][i]};
        }
    }

    // the events to draw: the one asked for, or examples, each with its own tube block
    std::vector<Long64_t> picks;
    {
        std::set<int> wanted, done; // no event asked for: the nTracks CE events with the most charged particles, whose true vertex lies inside a carbon block
        auto inBlock = [&](int ev){const auto z = ceZ.find(ev); if (z == ceZ.end()) return false; for (const double zc : layout.blockZ) if (std::fabs(z->second - zc) <= half) return true; return false;};
        if (event < 0){
            const auto cc = Columns(t, {"fEvent", "nChargedParticle"}, "evClass==0&&tubeRadius>0&&nHits>=" + std::to_string(minHits));
            std::map<int, double> most;
            for (size_t i = 0; i < cc[0].size(); i++) if (inBlock((int)cc[0][i])){double& m = most[(int)cc[0][i]]; m = std::max(m, cc[1][i]);}
            std::vector<std::pair<double, int>> rank;
            for (const auto& kv : most) rank.push_back({kv.second, kv.first});
            std::sort(rank.rbegin(), rank.rend());
            std::vector<int> cand; // the most crowded events first: the first nTracks of them whose other tracks do not touch the CE track
            for (size_t k = 0; k < rank.size() && (int)k < 300; k++) cand.push_back(rank[k].second);
            if (!cand.empty()) TubeHitsLoad(pi, cand);
            for (const int ev : cand){if ((int)wanted.size() >= nTracks) break; if (TubeOtherNotTouching(ev, kTouchMm)) wanted.insert(ev);}
            if (wanted.empty() && !cand.empty()){Warning("PlotTubeDebug", "no candidate event has other tracks away from the CE track, taking the most crowded one"); wanted.insert(cand[0]);}
        }
        const std::string cut = event >= 0 ? "evClass==0&&tubeRadius>0&&fEvent==" + std::to_string(event) : "evClass==0&&tubeRadius>0&&nHits>=" + std::to_string(minHits);
        t->Draw(">>pickList", cut.c_str(), "entrylist"); // the rows that pass the cut, so the loop below reads only those and not all 23M rows of AnglesRaw
        auto* el = (TEntryList*)gDirectory->Get("pickList");
        for (Long64_t k = 0; el && k < el->GetN() && (int)picks.size() < (event >= 0 ? 1 : (int)wanted.size()); k++){
            const Long64_t i = el->GetEntry(k);
            t->GetEntry(i);
            if (!(rad > 0)) continue; // no tube: no tracker hit after a block
            if (event >= 0){if (evn == event) picks.push_back(i);}
            else if (evCl == 0 && nh >= minHits && inBlock(evn) && wanted.count(evn) && done.insert(evn).second) picks.push_back(i);
        }
    }
    if (picks.empty()){Error("PlotTubeDebug", "no event with a tube found for these arguments"); return;}
    const int nEx = (int)picks.size();
    {
        std::vector<int> want;
        for (const Long64_t i : picks){t->GetEntry(i); want.push_back(evn); printf(">>> PlotTubeDebug picked event %d (rerun with PlotTubeDebug(%d) to draw only it)\n", evn, evn);}
        HitCache().clear(); // TubeHitsLoad appends
        TubeHitsLoad(pi, want);
    }

    // the full-view panels of every track share one axis range per x and per y, the zoom panels one span (x and y alike, each starts where its data is)
    double fullMax[2] = {0, 0}, zoomSpan[2] = {0, 0};
    std::vector<std::array<double, 2>> zoomMid(picks.size()); // the centre of the zoom panel of each track and axis
    for (size_t k = 0; k < picks.size(); k++){
        t->GetEntry(picks[k]);
        for (int a = 0; a < 2; a++){
            std::vector<double> u, z, ut, zt; TubeHits(evn, a, u, z, ut, zt);
            const double u0 = a ? y0 : x0, u1 = a ? y1 : x1, uv = a ? yv : xv;
            double m = std::fabs(uv); for (double uu : u) m = std::max(m, std::fabs(uu));
            fullMax[a] = std::max(fullMax[a], 1.12 * m + 0.2);
            double lo = std::min(u0, u1) - rad, hi = std::max(u0, u1) + rad;
            lo = std::min(lo, uv); hi = std::max(hi, uv);
            for (size_t j = 0; j < u.size(); j++) if (z[j] >= z0 - 20 && z[j] <= z1 + 40){lo = std::min(lo, u[j]); hi = std::max(hi, u[j]);}
            zoomMid[k][a] = 0.5 * (lo + hi);
            zoomSpan[a] = std::max(zoomSpan[a], 1.25 * (hi - lo));
        }
    }
    zoomSpan[0] = zoomSpan[1] = std::max(zoomSpan[0], zoomSpan[1]);

    gStyle->SetOptStat(0);
    gStyle->SetLineScalePS(1.0); // pdf line widths, default 3: width 1 lines come out hairline thin
    constexpr double kPanelPx = 560.0, kLegendPx = 175.0; // four panels per event, x(z), y(z), x vs y and its zoom, the legend strip under all of them
    const int nPan = 4 * nEx;
    const double canvH = kPanelPx * nPan + (plain ? 0.0 : kLegendPx);
    const double legFrac = plain ? 0.0 : kLegendPx / canvH;
    TCanvas c("c", "", 1000, (int)canvH);
    auto main = new TPad("m", "", 0, plain ? 0.0 : legFrac - 25.0 / canvH, 1, 1); // reaches 25 px into the transparent legend strip, so the z title sits right above the legend heading
    main->SetFillStyle(0); main->Draw(); main->SetFillStyle(0); main->Divide(1, nPan);
    TPad* tp = plain ? nullptr : new TPad("tp", "", 0, 0, 1, legFrac); if (tp){tp->Draw(); tp->SetFillStyle(0);} // the legend strip on the right

    for (int k = 0; k < nEx; k++){
        t->GetEntry(picks[k]);
        for (int zoom = 0; zoom < 1; zoom++) for (int a = 0; a < 2; a++){ // the full view only, x(z) then y(z)
            main->cd(4 * k + a + 1);
            gPad->SetLeftMargin(0.115); gPad->SetBottomMargin(0.15); gPad->SetTopMargin(a == 0 ? 0.32 : 0.10); // the x panel carries the angles of the event above its title gPad->SetRightMargin(0.02);
            std::vector<double> u, z, ut, zt; TubeHits(evn, a, u, z, ut, zt);
            const char* nm = a ? "y" : "x";
            const double u0 = a ? y0 : x0, u1 = a ? y1 : x1, uv = a ? yv : xv, ui = a ? y0D : x0D, bi = a ? byD : bxD;
            const double zlo = zoom ? z0 - 20 : zStart,zhi = zoom ? z1 + 40 : zEnd;
            double lo, hi;
            if (zoom){lo = zoomMid[k][a] - zoomSpan[a] / 2; hi = zoomMid[k][a] + zoomSpan[a] / 2;}
            else {lo = -200.0; hi = 200.0;} // the full view always spans -200 to 200 mm in x and y, so the events compare (a hit further out is clipped)
            auto fr = new TH1F("", "", 10, zlo, zhi); fr->SetMinimum(lo); fr->SetMaximum(hi);
            fr->SetTitle(Form(";z (m);%s (mm)", nm));
            for (auto ax : {fr->GetXaxis(), fr->GetYaxis()}){ax->SetTitleSize(0.065); ax->SetLabelSize(0.06);}
            fr->GetXaxis()->SetLabelSize(0); fr->GetXaxis()->SetTickLength(0); // the labels of z come from a TGaxis in m below, the drawing itself stays in mm
            fr->GetYaxis()->SetTitleOffset(1.0); fr->GetYaxis()->SetNdivisions(504); fr->GetYaxis()->CenterTitle(); fr->Draw("axis");
            for (double zc : layout.blockZ){auto b = new TBox(zc - half, lo, zc + half, hi); b->SetFillColor(kGray); b->SetLineColor(kGray); b->Draw();}
            for (double zp : layout.planeZ){
                if (zp < zlo || zp > zhi) continue;
                auto pl = new TBox(zp - kTrackerMm / 2, lo, zp + kTrackerMm / 2, hi); pl->SetFillColor(kGreen + 2); pl->SetLineColor(kGreen + 2); pl->SetLineWidth(1); pl->Draw(); // solid, the true silicon thickness
            }
            fr->Draw("axis same");
            auto zAxis = new TGaxis(zlo, lo, zhi, lo, zlo / 1000.0, zhi / 1000.0, 505, ""); zAxis->SetLabelSize(0.06); zAxis->SetLabelFont(42); zAxis->Draw(); // z in m along the bottom edge
            if (!plain){ // the neutron cone, symmetric about the beam axis: from the beam spot, the initial direction of the gun, +-1 sigma of the beam divergence (1 mrad) in x and in y
                const double sl = kBeamDiv;
                double kz[3] = {0, zhi, zhi}, ku[3] = {0, sl * zhi, -sl * zhi};
                auto cone = new TGraph(3, kz, ku); cone->SetFillColorAlpha(kGreen - 9, 0.5); cone->SetLineColor(kGreen - 9); cone->Draw("f same");
            }
            // the tube: its true width in the zoom, a thin line in the full view (0.3 mm is under a pixel there)
            if (zoom){
                double bz[4] = {z0, z1, z1, z0}, bu[4] = {u0 + rad, u1 + rad, u1 - rad, u0 - rad};
                auto band = new TGraph(4, bz, bu); band->SetFillColor(kRed - 9); band->SetLineColor(kRed - 9); band->Draw("f same");
            }
            if (!zoom){auto tl = new TGraph(2); tl->SetPoint(0, z0, u0); tl->SetPoint(1, z1, u1); tl->SetLineColor(kRed - 9); tl->SetLineWidth(3); tl->Draw("l same");}
            // the block-position fit joins the hits: from the front face of the CE block to the last hit of the CE track, blue on a wider black line (the outline)
            double zLast = z1;
            for (const HitTrack& tr : TubeTracks(evn, a)) if (tr.ce && !tr.pts.empty()) zLast = std::max(zLast, tr.pts.back()[0]);
            for (int outline = plain ? -1 : 1; outline >= 0; outline--){
                auto fl = new TGraph(2); fl->SetPoint(0, z0, ui + bi * z0); fl->SetPoint(1, zLast, ui + bi * zLast);
                fl->SetLineColor(outline ? (int)kBlack : kCeBlue); fl->SetLineWidth(outline ? 5 : 3); fl->SetLineStyle(3); fl->Draw("l same");
            }
            // the real direction of the CE proton: the physics list lab angles from the true CE vertex, drawn straight to the back (no scattering in the blocks after the CE)
            if (!plain){
                const auto pp = phys.find(evn);
                if (pp != phys.end()){
                    const auto& q = pp->second;
                    const double sl = std::tan(q[5]) * (a == 0 ? std::cos(q[6]) : std::sin(q[6])), uv0 = a == 0 ? q[2] : q[3];
                    auto rl = new TGraph(2); rl->SetPoint(0, q[4], uv0); rl->SetPoint(1, zhi, uv0 + sl * (zhi - q[4]));
                    rl->SetLineColor(kRed + 1); rl->SetLineWidth(3); rl->Draw("l same");
                }
            }
            // every track as a thin line through its own hits, from its first to its last hit (CE protons orange, the others gray)
            // one colour per track (the same track keeps its colour in x(z) and y(z): both walk the tracks in the same order), the CE proton stays orange
            static const int kTrackColors[] = {TColor::GetColor("#E69F00"), TColor::GetColor("#7B3294"), TColor::GetColor("#009E73"), TColor::GetColor("#D55E00"), TColor::GetColor("#CC79A7"), TColor::GetColor("#F0E442")}; // Okabe-Ito without blue (colour blind friendly), the sky blue replaced by purple so no other track looks like the blue CE track
            int ti = 0;
            for (const HitTrack& tr : TubeTracks(evn, a)){
                const bool hl = tr.ce && !plain; // the CE highlight
                const int colour = hl ? kCeBlue : (tr.pts.size() >= 2 ? kTrackColors[ti++ % 6] : (int)kBlack); // the CE proton is blue, like the block-position fit; a hit with no track (one hit, no line) is black
                auto tl = new TGraph((int)tr.pts.size());
                for (size_t j = 0; j < tr.pts.size(); j++) tl->SetPoint((int)j, tr.pts[j][0], tr.pts[j][1]);
                tl->SetLineColor(colour); tl->SetLineWidth(3);
                tl->SetMarkerStyle(20); tl->SetMarkerColor(colour); tl->SetMarkerSize(zoom ? 2.0 : 1.6); // the hits of the track, in the colour of its line
                tl->Draw(!hl && tr.pts.size() >= 2 ? "pl same" : "p same"); // the other tracks: dots and a solid line first to last hit; the CE track: dots, its line is the dotted block-position fit
            }
            // the CE protons: the same hits again as an orange dot in a black ring, on top of the black ones
            std::vector<double> uc, zc; TubeCEHits(evn, a, uc, zc);
            if (!uc.empty() && !plain){
                auto ring = new TGraph((int)uc.size(), zc.data(), uc.data()); ring->SetMarkerStyle(20); ring->SetMarkerColor(kBlack); ring->SetMarkerSize(zoom ? 3.2 : 2.6); ring->Draw("p same");
                auto dot = new TGraph((int)uc.size(), zc.data(), uc.data()); dot->SetMarkerStyle(20); dot->SetMarkerColor(kCeBlue); dot->SetMarkerSize(zoom ? 2.5 : 2.0); dot->Draw("p same");
            }
            TLatex tt; tt.SetNDC(); tt.SetTextAlign(22); tt.SetTextSize(0.06);
            tt.DrawLatex(0.55, a == 0 ? 0.74 : 0.955, Form("%s Position vs z", a == 0 ? "Horizontal (x)" : "Vertical (y)"));
            if (a == 0){ // the physics list angle and the block fit angle of the CE track (degrees, relative to the neutron direction), and the miss between them
                const auto ph = phys.find(evn);
                const double thBl = thB * rad2d, phBl = phB * rad2d;
                TLatex at; at.SetNDC(); at.SetTextAlign(22); at.SetTextSize(0.05);
                at.DrawLatex(0.55, 0.975, Form("Event %d", evn));
                if (ph != phys.end()){
                    double dph = std::fmod(phBl - ph->second[1], 360.0); if (dph > 180) dph -= 360; if (dph < -180) dph += 360;
                    at.DrawLatex(0.55, 0.925, Form("Physics list  #theta = %.4f#circ, #phi = %.2f#circ", ph->second[0], ph->second[1]));
                    at.DrawLatex(0.55, 0.875, Form("Block fit  #theta = %.4f#circ, #phi = %.2f#circ", thBl, phBl));
                    at.DrawLatex(0.55, 0.825, Form("Miss  #Delta#theta = %.4f#circ, #Delta#phi = %.2f#circ", thBl - ph->second[0], dph));
                } else at.DrawLatex(0.55, 0.925, Form("Block fit  #theta = %.4f#circ, #phi = %.2f#circ (no physics list angle)", thBl, phBl));
            }
        }

        // the x vs y views of the event: every hit of every track at once, the transverse picture. First the full view (x runs twice as wide as y so the scale is the same on both axes in the pad), then a zoom on the CE track
        // with the block fit line and the physics list line, both drawn to the back of the stack, and their distance there
        for (int zm = 0; zm < 2; zm++){
            main->cd(4 * k + 3 + zm);
            gPad->SetLeftMargin(0.115); gPad->SetBottomMargin(0.15); gPad->SetTopMargin(0.10); gPad->SetRightMargin(0.02);
            const auto pp = phys.find(evn);
            const bool hasPhys = !plain && pp != phys.end();
            double psx = 0, psy = 0, pvx = 0, pvy = 0, pvz = 0; // the physics list line: slopes, and the true CE vertex
            if (hasPhys){const auto& q = pp->second; psx = std::tan(q[5]) * std::cos(q[6]); psy = std::tan(q[5]) * std::sin(q[6]); pvx = q[2]; pvy = q[3]; pvz = q[4];}
            double zLast = z1;
            for (const HitTrack& tr : TubeTracks(evn, 0)) if (tr.ce && !tr.pts.empty()) zLast = std::max(zLast, tr.pts.back()[0]);
            const double zEndFit = zm ? zEnd : zLast; // the zoom compares the two lines at the back of the stack
            double xlo = -410, xhi = 410, ylo = -200, yhi = 200;
            if (zm){ // the range of the CE hits, the ends of the two lines and the vertex, the same scale on both axes (the pad is about 2.05 times as wide as high inside the axes)
                std::vector<std::array<double, 2>> kp;
                for (const HitTrackXY& tr : TubeTracksXY(evn)) if (tr.ce) for (const auto& pt : tr.pts) kp.push_back({pt[1], pt[2]});
                kp.push_back({x0D + bxD * z0, y0D + byD * z0}); kp.push_back({x0D + bxD * zEnd, y0D + byD * zEnd}); kp.push_back({0.5 * (x0 + x1), 0.5 * (y0 + y1)});
                if (hasPhys){kp.push_back({pvx, pvy}); kp.push_back({pvx + psx * (zEnd - pvz), pvy + psy * (zEnd - pvz)});}
                double mnx = 1e9, mxx = -1e9, mny = 1e9, mxy = -1e9;
                for (const auto& v : kp){mnx = std::min(mnx, v[0]); mxx = std::max(mxx, v[0]); mny = std::min(mny, v[1]); mxy = std::max(mxy, v[1]);}
                const double h = 0.6 * std::max(mxy - mny, (mxx - mnx) / 2.05) + 0.05, cx = 0.5 * (mnx + mxx), cy = 0.5 * (mny + mxy);
                xlo = cx - 2.05 * h; xhi = cx + 2.05 * h; ylo = cy - h; yhi = cy + h;
            }
            auto fr = new TH1F("", "", 10, xlo, xhi); fr->SetMinimum(ylo); fr->SetMaximum(yhi);
            fr->SetTitle(";x (mm);y (mm)");
            for (auto ax : {fr->GetXaxis(), fr->GetYaxis()}){ax->SetTitleSize(0.065); ax->SetLabelSize(0.06);}
            fr->GetYaxis()->SetTitleOffset(1.0); fr->GetYaxis()->SetNdivisions(504); fr->GetYaxis()->CenterTitle(); fr->GetXaxis()->SetNdivisions(505); fr->Draw("axis");
            if (hasPhys){ // the real direction of the CE proton, from the true CE vertex to the back of the stack
                auto rl = new TGraph(2); rl->SetPoint(0, pvx, pvy); rl->SetPoint(1, pvx + psx * (zEnd - pvz), pvy + psy * (zEnd - pvz));
                rl->SetLineColor(kRed + 1); rl->SetLineWidth(3); rl->Draw("l same");
            }
            for (int outline = plain ? -1 : 1; outline >= 0; outline--){ // the block fit, from the front face of the CE block to the last CE hit (the back of the stack in the zoom), blue on a black outline, dotted
                auto fl = new TGraph(2); fl->SetPoint(0, x0D + bxD * z0, y0D + byD * z0); fl->SetPoint(1, x0D + bxD * zEndFit, y0D + byD * zEndFit);
                fl->SetLineColor(outline ? (int)kBlack : kCeBlue); fl->SetLineWidth(outline ? 5 : 3); fl->SetLineStyle(3); fl->Draw("l same");
            }
            if (zm){ // red ring: the true CE vertex (x, y), blue ring: the tube position, the centre of the tube of the track at its block
                if (hasPhys){auto e = new TMarker(pvx, pvy, 24); e->SetMarkerColor(kRed + 1); e->SetMarkerSize(2.2); e->Draw();}
                auto e = new TMarker(0.5 * (x0 + x1), 0.5 * (y0 + y1), 24); e->SetMarkerColor(kCeBlue); e->SetMarkerSize(2.2); e->Draw();
            }
            static const int kTrackColors[] = {TColor::GetColor("#E69F00"), TColor::GetColor("#7B3294"), TColor::GetColor("#009E73"), TColor::GetColor("#D55E00"), TColor::GetColor("#CC79A7"), TColor::GetColor("#F0E442")}; // the same colours, in the same order, as the z panels
            int ti = 0;
            for (const HitTrackXY& tr : TubeTracksXY(evn)){
                const bool hl = tr.ce && !plain;
                const int colour = hl ? kCeBlue : (tr.pts.size() >= 2 ? kTrackColors[ti++ % 6] : (int)kBlack);
                auto tl = new TGraph((int)tr.pts.size());
                for (size_t j = 0; j < tr.pts.size(); j++) tl->SetPoint((int)j, tr.pts[j][1], tr.pts[j][2]);
                tl->SetLineColor(colour); tl->SetLineWidth(3); tl->SetMarkerStyle(20); tl->SetMarkerColor(colour); tl->SetMarkerSize(zm ? 2.0 : 1.6);
                tl->Draw(!hl && tr.pts.size() >= 2 ? "pl same" : "p same");
            }
            if (zm){ // the z of every CE hit in m, alternately above and below the dot so neighbours do not overprint
                TLatex lb; lb.SetTextSize(0.035); lb.SetTextColor(kCeBlue); lb.SetTextAlign(21);
                for (const HitTrackXY& tr : TubeTracksXY(evn)) if (tr.ce) for (size_t j = 0; j < tr.pts.size(); j++){
                    lb.SetTextAlign(j % 2 == 0 ? 21 : 23);
                    lb.DrawLatex(tr.pts[j][1], tr.pts[j][2] + (j % 2 == 0 ? 1 : -1) * 0.03 * (yhi - ylo), Form("z=%.2f", tr.pts[j][0] / 1000.0));
                }
            }
            TLatex tt; tt.SetNDC(); tt.SetTextAlign(22); tt.SetTextSize(0.06);
            tt.DrawLatex(0.55, 0.955, zm ? "Zoom: block fit and physics list lines at the back of the stack" : "Transverse view, x vs y (all z)");
            if (zm && hasPhys){ // the distance of the two lines at the back of the stack (the ring markers)
                const double dxm = (pvx + psx * (zEnd - pvz)) - (x0D + bxD * zEnd), dym = (pvy + psy * (zEnd - pvz)) - (y0D + byD * zEnd);
                TLatex dt; dt.SetNDC(); dt.SetTextAlign(12); dt.SetTextSize(0.04);
                dt.DrawLatex(0.13, 0.20, Form("z = %.2f m, physics - block fit: dx = %.2f, dy = %.2f, %.2f mm apart", zEnd / 1000.0, dxm, dym, std::hypot(dxm, dym)));
                dt.DrawLatex(0.13, 0.14, "red ring: true CE vertex, blue ring: tube position (centre of the tube at its block)");
            }
        }
        // the legend, under the panels, fills the strip at the bottom (drawn once): what every line, point and shade of the panels is
        if (!plain){
        tp->cd();
        auto lg = new TLegend(0.0, 0.0, 1.0, 1.0);
        lg->SetFillStyle(0); lg->SetBorderSize(0); lg->SetTextSize(0.175); lg->SetMargin(0.10); lg->SetNColumns(2);
        lg->SetHeader("Legend", "C");
        auto kBlock = new TGraph(); kBlock->SetFillColor(kGray); kBlock->SetLineColor(kGray);
        auto kPlane = new TGraph(); kPlane->SetFillColor(kGreen + 2); kPlane->SetLineColor(kGreen + 2);
        auto kHit = new TGraph(); kHit->SetMarkerStyle(20); kHit->SetMarkerColor(kGray + 2); kHit->SetMarkerSize(1.6);
        auto kTrk = new TGraph(); kTrk->SetLineColor(kGray + 2); kTrk->SetLineWidth(3);
        auto kCone = new TGraph(); kCone->SetFillColor(kGreen - 9); kCone->SetLineColor(kGreen - 9);
        lg->AddEntry(kBlock, "Analyzer", "f");
        lg->AddEntry(kPlane, "Tracker plane", "f");
        lg->AddEntry(kHit, "Recorded charged particle position", "p");
        lg->AddEntry(kCone, "Incoming neutron cone", "f");
        lg->AddEntry(kTrk, "Particle paths", "l");
        auto kReal = new TGraph(); kReal->SetLineColor(kRed + 1); kReal->SetLineWidth(3);
        lg->AddEntry(kReal, "Physics list proton direction", "l");
        if (k == 0) lg->Draw();
        }
    }

    gSystem->mkdir("tube_debug", kTRUE);
    const std::string out = event >= 0 ? "tube_debug/tube_debug_" + std::to_string(event) + (plain ? "_plain" : "") + ".pdf" : "tube_debug/tube_debug.pdf";
    c.SaveAs(out.c_str());
    printf(">>> PlotTubeDebug wrote %s (python3 python/crop_pdfs.py tube_debug crops it)\n", out.c_str()); fflush(stdout);
}
