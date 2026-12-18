#include <TFile.h>
#include <TTree.h>
#include <TMath.h>
#include <TSystem.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "FitCore.h"
#include "TreeColumns.h"

// How many CE protons of 8_megaCutTube scattered, from the truth particle list of the CE events (ParticleInfo of cuts/cut_CE.root), no resim.
// One row per track of 8_megaCutTube (every evClass, only events with a carbon CE, matched by fEvent to ChargeExchange_values), with
//   nChild   the CE proton's children that are not electrons or photons (a hadronic interaction of the CE proton; ionisation electrons do not count)
//   kinkMrad the largest angle between two consecutive segments of the CE proton's truth path (creation point, then its tracker plane crossings), in mrad
// A CE proton counts as scattered when it has such a child or a kink above KINK_MRAD (env, default 5).
// Run in a run folder, the macro by its path: root -l -b -q /path/to/5rootMacros/DumpScatter.cpp
// Writes scatter_tracks.csv (fEvent,evClass,nChild,kinkMrad,dphi_deg,dtheta_deg: block fit minus physics list,miss_deg: the opening angle, thetaBlock_deg and thetaPhys_deg: the block fit and the physics list theta) and prints why the bad tracks (miss above BAD_SIGMA, default 3, times the normal miss) are bad: no CE hit in the fit, hits of other particles, a hadronic child or kink of the CE proton, or none of these.
void DumpScatter(){
    const auto s = ReadSettings();
    const double beamKE = s.at("BeamKE");
    const char* ke = gSystem->Getenv("KINK_MRAD");
    const double kinkCut = ke && *ke ? atof(ke) : 5.0;
    TFile fCE("cuts/cut_CE.root");
    TTree* ceT = (TTree*)fCE.Get("ChargeExchange_values");
    TTree* piT = (TTree*)fCE.Get("ParticleInfo");
    if (!ceT || !piT){Error("DumpScatter", "no cuts/cut_CE.root"); return;}
    const auto ce = Columns(ceT, {"fEvent", "TrackID", "CEPhiNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "CEThetaNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "LastTheta", "LastPhiLab", "CENDirX", "CENDirY", "CENDirZ"});
    std::map<long long, size_t> ceRow; // event -> row of ChargeExchange_values
    for (size_t i = 0; i < ce[0].size(); i++) ceRow.emplace((long long)ce[0][i], i);
    const auto pi = Columns(piT, {"fEvent", "TrackID", "ParentID", "pdg", "boundaryType", "fX", "fY", "fZ"});
    std::map<long long, std::vector<size_t>> piByEvent;
    for (size_t i = 0; i < pi[0].size(); i++) if (ceRow.count((long long)pi[0][i])) piByEvent[(long long)pi[0][i]].push_back(i);

    // per CE event: children of the CE proton and the kink of its path
    struct Truth {int nChild = 0; double kink = NAN, mcsDev = NAN; bool found = false;}; // mcsDev: angle (deg) between the CE proton's direction at the CE and the straight line through all its tracker crossings (multiple scattering and any scatter on the way)
    std::map<long long, Truth> truth;
    for (const auto& kv : piByEvent){
        const long long ev = kv.first;
        const long long nuID = (long long)ce[1][ceRow[ev]]; // the neutron that charge exchanged; its proton child is the CE proton
        long long pID = -1;
        for (size_t i : kv.second) if ((long long)pi[2][i] == nuID && (int)pi[3][i] == 2212 && (int)pi[4][i] == 3){pID = (long long)pi[1][i]; break;}
        Truth tr;
        if (pID >= 0){
            tr.found = true;
            std::vector<std::array<double, 3>> pts; // creation point, then the plane crossings in z order
            std::vector<std::pair<double, std::array<double, 3>>> cross;
            for (size_t i : kv.second){
                const int id = (int)pi[1][i], par = (int)pi[2][i], pdg = std::abs((int)pi[3][i]), bt = (int)pi[4][i];
                if (par == pID && bt == 3 && pdg != 11 && pdg != 22) tr.nChild++;
                if (id == pID) cross.push_back({pi[7][i], {pi[5][i], pi[6][i], pi[7][i]}});
            }
            std::sort(cross.begin(), cross.end(), [](const std::pair<double, std::array<double, 3>>& a, const std::pair<double, std::array<double, 3>>& b){return a.first < b.first;});
            double kmax = 0;
            for (size_t k = 2; k < cross.size(); k++){
                double v1[3], v2[3];
                for (int d = 0; d < 3; d++){v1[d] = cross[k - 1].second[d] - cross[k - 2].second[d]; v2[d] = cross[k].second[d] - cross[k - 1].second[d];}
                const double n1 = std::sqrt(v1[0] * v1[0] + v1[1] * v1[1] + v1[2] * v1[2]), n2 = std::sqrt(v2[0] * v2[0] + v2[1] * v2[1] + v2[2] * v2[2]);
                if (n1 <= 0 || n2 <= 0) continue;
                const double c = (v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2]) / (n1 * n2);
                kmax = std::max(kmax, std::acos(std::max(-1.0, std::min(1.0, c))) * 1000.0);
            }
            if (cross.size() >= 3) tr.kink = kmax;
            if (cross.size() >= 2){ // least squares line x(z), y(z) through every crossing, against the direction the proton left the CE with (lab theta, phi of ChargeExchange_values)
                const size_t n = cross.size(); double mz = 0, mx = 0, my = 0;
                for (const auto& c : cross){mz += c.second[2]; mx += c.second[0]; my += c.second[1];}
                mz /= n; mx /= n; my /= n;
                double szz = 0, szx = 0, szy = 0;
                for (const auto& c : cross){const double dz = c.second[2] - mz; szz += dz * dz; szx += dz * (c.second[0] - mx); szy += dz * (c.second[1] - my);}
                if (szz > 0){
                    const double bx = szx / szz, by = szy / szz, nn = std::sqrt(bx * bx + by * by + 1.0);
                    const size_t ci = ceRow[ev]; const double th = ce[4][ci], ph = ce[5][ci];
                    const double ix = std::sin(th) * std::cos(ph), iy = std::sin(th) * std::sin(ph), iz = std::cos(th);
                    tr.mcsDev = std::acos(std::max(-1.0, std::min(1.0, (bx * ix + by * iy + iz) / nn))) * 180.0 / M_PI;
                }
            }
        }
        truth[ev] = tr;
    }

    TFile fa("cuts/cut_angles_all.root");
    TTree* t = (TTree*)fa.Get("AnglesRaw");
    if (!t){Error("DumpScatter", "no AnglesRaw"); return;}
    const std::string filter = Form("inCE == 1 && zdcKEAllD > %g && thetaRelND * 180 / TMath::Pi() >= 0 && thetaRelND * 180 / TMath::Pi() <= 1 && nPlanesUsed >= %d && nSharedPlanes == 0 && tubeRadius <= %g", 0.90 * beamKE, MegaTubeMinPlanes(s), kMegaTubeMax);
    const auto a = Columns(t, {"fEvent", "evClass", "phiRelND * 180 / TMath::Pi()", "thetaRelND * 180 / TMath::Pi()", "tubeX0", "tubeY0", "tubeZ0", "tubeX1", "tubeY1", "tubeZ1"}, filter);
    const auto wrap = [](double d){d = std::fmod(d, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; return d;};
    const auto core = [](std::vector<double> y){
        if (y.size() < 25) return (double)NAN;
        std::sort(y.begin(), y.end()); const double med = y[y.size() / 2];
        for (auto& v : y) v = std::fabs(v - med);
        std::sort(y.begin(), y.end());
        return 1.4826 * y[y.size() / 2];
    };
    FILE* f = fopen("scatter_tracks.csv", "w");
    if (!f){Error("DumpScatter", "cannot write scatter_tracks.csv"); return;}
    fprintf(f, "fEvent,evClass,nChild,kinkMrad,dphi_deg,dtheta_deg,miss_deg,thetaBlock_deg,thetaPhys_deg,nuErr_deg,mcsDev_deg\n");
    struct Rec {int cl, nChild; double kink, miss;};
    std::vector<Rec> recs;
    long long nNoTruth = 0;
    std::vector<double> missCE; // evClass 0 tracks, for the scale of a normal miss
    for (size_t i = 0; i < a[0].size(); i++){
        const long long ev = (long long)a[0][i];
        const int cl = std::max(0, std::min(2, (int)a[1][i]));
        const auto cr = ceRow.find(ev);
        if (cr == ceRow.end()) continue;
        const auto tt = truth.find(ev);
        if (tt == truth.end() || !tt->second.found){nNoTruth++; continue;}
        const Truth& tr = tt->second;
        const double pp = ce[2][cr->second], tp = ce[3][cr->second];
        const double dph = wrap(a[2][i] - pp), dth = a[3][i] - tp;
        if (!std::isfinite(dph) || !std::isfinite(dth)) continue;
        const double dphT = dph * M_PI / 180.0 * std::sin(tp * M_PI / 180.0) * 180.0 / M_PI; // the phi miss as an angle on the sphere
        const double miss = std::sqrt(dth * dth + dphT * dphT); // opening angle between the block fit direction and the physics list direction, degrees
        // the neutron direction the block fit is measured against (the tube centre seen from the origin, as F9 does) against the true neutron direction: it moves the miss without the proton doing anything
        const double ex = 0.5 * (a[4][i] + a[7][i]), ey = 0.5 * (a[5][i] + a[8][i]), ez = 0.5 * (a[6][i] + a[9][i]);
        const double tx = ce[6][cr->second], ty = ce[7][cr->second], tz = ce[8][cr->second];
        const double ne = std::sqrt(ex * ex + ey * ey + ez * ez), nt = std::sqrt(tx * tx + ty * ty + tz * tz);
        const double nuErr = (ne > 0 && nt > 0) ? std::acos(std::max(-1.0, std::min(1.0, (ex * tx + ey * ty + ez * tz) / (ne * nt)))) * 180.0 / M_PI : NAN;
        fprintf(f, "%lld,%d,%d,%g,%g,%g,%g,%g,%g,%g,%g\n", ev, cl, tr.nChild, tr.kink, dph, dth, miss, a[3][i], tp, nuErr, tr.mcsDev);
        recs.push_back({cl, tr.nChild, tr.kink, miss});
        if (cl == 0) missCE.push_back(miss);
    }
    fclose(f);
    // a normal miss: 1 sigma Gaussian of peak of the opening angle of the CE only tracks (a one sided quantity, so the MAD of the distribution about 0 is used); bad = beyond BAD_SIGMA (env, default 3) times it
    double scale = NAN;
    if (missCE.size() >= 25){std::sort(missCE.begin(), missCE.end()); scale = missCE[missCE.size() / 2] / 1.1774;} // the opening angle of a 2D Gaussian is Rayleigh distributed, median = 1.1774 sigma, so this is the sigma of the Gaussian core (tails do not move a median)
    const char* bs = gSystem->Getenv("BAD_SIGMA");
    const double badSigma = bs && *bs ? atof(bs) : 3.0, badCut = badSigma * scale;
    // causes, in this order: 2 no CE hit in the fit, 1 hits of other particles in the fit, then evClass 0 with a hadronic child of the CE proton, with a kink only, with neither
    const char* cause[5] = {"no CE hit in the fit (evClass 2)", "CE + other particle hits in the fit (evClass 1)", "CE only, hadronic child of the CE proton", "CE only, kink only (no child)", "CE only, neither (tracker resolution, multiple scattering)"};
    long long nAll[5] = {0, 0, 0, 0, 0}, nBad[5] = {0, 0, 0, 0, 0};
    for (const Rec& r : recs){
        const bool kinkB = std::isfinite(r.kink) && r.kink > kinkCut;
        const int c = r.cl == 2 ? 0 : r.cl == 1 ? 1 : r.nChild > 0 ? 2 : kinkB ? 3 : 4;
        nAll[c]++;
        if (r.miss > badCut) nBad[c]++;
    }
    long long tAll = 0, tBad = 0;
    for (int c = 0; c < 5; c++){tAll += nAll[c]; tBad += nBad[c];}
    printf("\n>>> tracks of 8_megaCutTube in events with a carbon CE (%lld without a truth CE proton left out)\n", nNoTruth);
    printf(">>> miss = opening angle between block fit and physics list direction, normal sigma %.4f deg, bad = miss above %g sigma = %.4f deg, kink cut %g mrad\n", scale, badSigma, badCut, kinkCut);
    printf(">>> cause | tracks | bad | share of the bad | fraction of its tracks that are bad\n");
    for (int c = 0; c < 5; c++) printf(">>> %-62s %lld %lld %.1f%% %.1f%%\n", cause[c], nAll[c], nBad[c], tBad ? 100.0 * nBad[c] / tBad : 0.0, nAll[c] ? 100.0 * nBad[c] / nAll[c] : 0.0);
    printf(">>> total %lld tracks, %lld bad (%.1f%%)\n", tAll, tBad, tAll ? 100.0 * tBad / tAll : 0.0);
}
