// RejectStudy.cpp: which measured quantities of a recon track tell the tracks with a bad block phi from the good ones?
// Run in a run folder with cuts/cut_angles_all.root and cuts/cut_CE.root (the sim since the CEHist columns for the cause split): root -l -b -q 'RejectStudy.cpp(25000)'
// Sample: the CE recon tracks (evClass 0) of an approximate megacut (3+ planes, 1 recon track per event, zdc KE above 90% of the beam KE, block theta under 1 deg). Label bad = the block phi misses the physics list phi (CE truth in the true
// neutron frame) by more than 20 deg. For every column the AUC (0.5 = no power, 1 = perfect) of telling bad from good, then for the best columns the cut that keeps 90% of the good tracks and how many bad ones it drops.
// The same by cause (earlier elastic step, secondary neutron, neither) when the CE tree has the CEHist columns. Printed only, no files.
#include <TFile.h>
#include <TTree.h>
#include <TMath.h>
#include <cstdio>
#include <algorithm>
#include <map>
#include <string>
#include <vector>
#include "FitCore.h"
#include "CutFiles.h"
#include "TreeColumns.h"

void RejectStudy(double beamKE = 25000.0)
{
    TTree* ceT = OpenCut("cuts/cut_CE.root", "ChargeExchange_values");
    TTree* aT = OpenCut("cuts/cut_angles_all.root", "AnglesRaw");
    gROOT->cd();
    if (!ceT || !aT){Error("RejectStudy", "needs cuts/cut_CE.root and cuts/cut_angles_all.root"); return;}
    const bool hasH = ceT->GetBranch("CEHistMaxDef") != nullptr;
    std::vector<std::string> ceEx = {"fEvent", "CEPhiNeu(LastTheta, LastPhiLab, CENDirX, CENDirY, CENDirZ) * 180 / TMath::Pi()", "TrackID"};
    if (hasH){ceEx.push_back("CEHistNElastic"); ceEx.push_back("CEHistNOther");}
    const auto ce = Columns(ceT, ceEx);
    std::map<long long, size_t> byEvent;
    for (size_t i = 0; i < ce[0].size(); i++) byEvent.emplace((long long)ce[0][i], i);

    // the columns to test: name, expression (degrees for angles)
    const std::vector<std::pair<std::string, std::string>> feat = {
        {"block theta (deg)", "thetaRelND * 180 / TMath::Pi()"},
        {"est n range phi half width (deg)", "phiRelNDHalf * 180 / TMath::Pi()"},
        {"est n range phi half width, with the beam spot (deg)", "phiRelNDBHalf * 180 / TMath::Pi()"},
        {"est n range theta width (deg)", "(thetaRelNDMax - thetaRelNDMin) * 180 / TMath::Pi()"},
        {"est n range theta width, with the beam spot (deg)", "(thetaRelNDBMax - thetaRelNDBMin) * 180 / TMath::Pi()"},
        {"est n range phi half width / block theta", "phiRelNDHalf / thetaRelND"},
        {"est n range theta width / block theta", "(thetaRelNDMax - thetaRelNDMin) / thetaRelND"},
        {"tube radius", "tubeRadius"},
        {"fit residual rms (hits)", "resRms"}, {"fit residual rms (block hits)", "resDRms"},
        {"impact", "impact"}, {"impact (block hits)", "impactD"},
        {"r2", "r2"}, {"r2 (block hits)", "r2D"},
        {"res half ratio (block hits)", "resHalfRatioD"},
        {"hits on the track", "nHits"}, {"planes used", "nPlanesUsed"},
        {"charged particles of the event", "nChargedParticle"}, {"charged ZDC particles", "nZdcCharged"},
        {"tracker hits of the event", "nTrackerHitsEv"}, {"tracker tracks of the event", "nTrackerTracksEv"},
        {"max charged per plane", "nMaxChargedPerPlaneEv"}, {"planes hit of the event", "nPlanesHitEv"},
        {"zdc KE all (MeV)", "zdcKEAll"}, {"zdc KE all, block hits (MeV)", "zdcKEAllD"},
        {"est n phi minus block phi (deg)", "(phiRelN - phiRelND) * 180 / TMath::Pi()"},
        {"est n theta minus block theta (deg)", "(thetaRelN - thetaRelND) * 180 / TMath::Pi()"},
    };
    std::vector<std::string> ex = {"fEvent", "phiRelND * 180 / TMath::Pi()"};
    for (const auto& f : feat) ex.push_back(f.second);
    const TString flt = Form("evClass == 0 && nPlanesUsed >= 3 && nRecoEv == 1 && zdcKEAllD > %.1f && thetaRelND * 180 / TMath::Pi() < 1.0 && thetaRelND > 0", 0.9 * beamKE);
    const auto v = Columns(aT, ex, flt.Data());
    const size_t nRow = v[0].size();

    const auto wrap = [](double d){d = std::fmod(d, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360; return std::fabs(d);};
    std::vector<int> row, lab, cause; // row of the sample with a CE match, label bad, cause 0 none, 1 earlier elastic step, 2 secondary neutron
    for (size_t i = 0; i < nRow; i++){
        const auto it = byEvent.find((long long)v[0][i]);
        if (it == byEvent.end()) continue;
        const size_t c = it->second;
        row.push_back((int)i);
        lab.push_back(wrap(v[1][i] - ce[1][c]) > 20.0 ? 1 : 0);
        int cz = 0;
        if (ce[2][c] > 1.5) cz = 2;
        else if (hasH && ce[3][c] + ce[4][c] > 0.5) cz = 1;
        cause.push_back(cz);
    }
    size_t nBad = 0; for (int l : lab) nBad += l;
    printf(">>> RejectStudy: %zu CE recon tracks of the approximate megacut, %zu with a block phi miss > 20 deg (%.1f%%)\n", row.size(), nBad, row.empty() ? 0.0 : 100.0 * nBad / row.size());
    if (nBad < 10){printf(">>> too few bad tracks\n"); return;}
    size_t nc[3] = {0, 0, 0}, nb[3] = {0, 0, 0};
    for (size_t k = 0; k < row.size(); k++){nc[cause[k]]++; nb[cause[k]] += lab[k];}
    printf(">>>   by cause: no earlier step %zu tracks, %zu bad | earlier elastic step %zu, %zu bad | secondary neutron %zu, %zu bad\n", nc[0], nb[0], nc[1], nb[1], nc[2], nb[2]);

    // AUC of a column between the bad (label 1) and the good (label 0) tracks, over the rows k selected by sel (-1 all, else the cause). Mann-Whitney: the chance that a bad track has the larger value (ties half)
    const auto auc = [&](size_t f, int onlyCause, int excludeCause){
        std::vector<std::pair<double, int>> p;
        for (size_t k = 0; k < row.size(); k++){
            if (onlyCause >= 0 && cause[k] != onlyCause) continue;
            if (excludeCause >= 0 && cause[k] == excludeCause) continue;
            const double x = v[2 + f][row[k]]; if (!std::isfinite(x)) continue;
            p.push_back({x, lab[k]});
        }
        std::sort(p.begin(), p.end(), [](const auto& a, const auto& b){return a.first < b.first;});
        double rankSum = 0; size_t nPos = 0, nNeg = 0;
        for (size_t i = 0; i < p.size();){
            size_t j = i; while (j < p.size() && p[j].first == p[i].first) j++;
            const double r = 0.5 * (i + j + 1); // average rank, 1 based
            for (size_t t = i; t < j; t++) if (p[t].second){rankSum += r; nPos++;} else nNeg++;
            i = j;
        }
        if (nPos < 5 || nNeg < 5) return -1.0;
        return (rankSum - 0.5 * nPos * (nPos + 1)) / ((double)nPos * nNeg);
    };
    std::vector<std::pair<double, size_t>> rank;
    for (size_t f = 0; f < feat.size(); f++){const double a = auc(f, -1, -1); if (a >= 0) rank.push_back({std::max(a, 1 - a), f});}
    std::sort(rank.begin(), rank.end(), [](const auto& a, const auto& b){return a.first > b.first;});
    printf(">>> columns by AUC for bad against good (all CE tracks | without the earlier step or secondary tracks: the cause not logged | earlier step only):\n");
    for (const auto& r : rank){
        const double all = auc(r.second, -1, -1), noC = auc(r.second, 0, -1), st = auc(r.second, 1, -1);
        printf(">>>   %.3f (%s) %s | %.3f | %.3f\n", all, all >= 0.5 ? "bad larger" : "bad smaller", feat[r.second].first.c_str(), noC, st);
    }
    // the cut that keeps 90% of the good tracks, for the five best columns: how many bad ones it drops
    printf(">>> a one sided cut on a column that keeps 90%% of the good tracks, bad tracks dropped:\n");
    for (size_t i = 0; i < rank.size() && i < 5; i++){
        const size_t f = rank[i].second; const bool badLarger = auc(f, -1, -1) >= 0.5;
        std::vector<double> good; for (size_t k = 0; k < row.size(); k++) if (!lab[k] && std::isfinite(v[2 + f][row[k]])) good.push_back(v[2 + f][row[k]]);
        std::sort(good.begin(), good.end());
        const double cut = badLarger ? good[(size_t)(0.9 * (good.size() - 1))] : good[(size_t)(0.1 * (good.size() - 1))]; // keep good below (bad larger) or above (bad smaller) the cut
        size_t dropBad = 0, nBadF = 0, dropGood = 0, nGood = 0;
        for (size_t k = 0; k < row.size(); k++){
            const double x = v[2 + f][row[k]]; if (!std::isfinite(x)) continue;
            const bool drop = badLarger ? x > cut : x < cut;
            if (lab[k]){nBadF++; dropBad += drop;} else {nGood++; dropGood += drop;}
        }
        printf(">>>   %s %s %.4g: drops %.1f%% of the bad (%zu of %zu), %.1f%% of the good\n", feat[f].first.c_str(), badLarger ? "above" : "below", cut, nBadF ? 100.0 * dropBad / nBadF : 0.0, dropBad, nBadF, nGood ? 100.0 * dropGood / nGood : 0.0);
    }
}
