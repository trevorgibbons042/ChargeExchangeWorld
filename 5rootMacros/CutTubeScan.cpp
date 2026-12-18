#include <ROOT/RDataFrame.hxx>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

// scratch study, run in a run folder (settings.csv, cuts/cut_angles_all.root; no nSharedPlanes needed): the tubeRadius cut of 8_megaCutTube without the own plane rule, on top of the other hit rules.
// Base: KE 90%, theta 0 to 1 degree, 3+ planes. Level: the 0.60 quantile of tubeRadius over the base tracks (the 8_megaCutTube level without the own plane rule). Writes variant,nCE,nMix,nBkg rows:
// base (no hit rule), tube, oneTrack (nRecoEv 1), oneTrack+tube, megacut (6_megaCut: avgOne + nRecoEv 1), megacut+tube.
void CutTubeScan(const char* out = "tubescan.csv"){
    ROOT::EnableImplicitMT();
    double beamKE = 0;
    {
        std::ifstream f("settings.csv"); std::string names, vals; std::getline(f, names); std::getline(f, vals);
        std::stringstream sn(names), sv(vals); std::string n, v;
        while (std::getline(sn, n, ',') && std::getline(sv, v, ',')) if (n == "BeamKE" || n == "#BeamKE") beamKE = std::stod(v);
    }
    if (beamKE <= 0){printf("no BeamKE in settings.csv\n"); return;}
    const double r2d = 180.0 / M_PI;
    ROOT::RDataFrame df("AnglesRaw", "cuts/cut_angles_all.root");
    auto base = df.Filter([=](double ke, double th, int nPl, int cls){return ke > 0.9 * beamKE && th * r2d >= 0 && th * r2d <= 1 && nPl >= 3 && cls >= 0 && cls <= 2;}, {"zdcKEAllD", "thetaRelND", "nPlanesUsed", "evClass"});
    auto tubes = base.Take<double>("tubeRadius");
    std::vector<double> v = *tubes;
    v.erase(std::remove_if(v.begin(), v.end(), [](double x){return !std::isfinite(x);}), v.end());
    if (v.empty()){printf("no tracks\n"); return;}
    const size_t k = (size_t)(0.60 * (double)(v.size() - 1));
    std::nth_element(v.begin(), v.begin() + (std::ptrdiff_t)k, v.end());
    const double level = v[k];
    struct V {const char* name; bool tube, one, avg;};
    const V vars[] = {{"base", false, false, false}, {"tube", true, false, false}, {"oneTrack", false, true, false}, {"oneTrack+tube", true, true, false}, {"megacut", false, true, true}, {"megacut+tube", true, true, true}};
    std::vector<ROOT::RDF::RResultPtr<unsigned long long>> counts;
    for (const V& x : vars) for (int c = 0; c < 3; c++){
        const bool t = x.tube, o = x.one, a = x.avg;
        counts.push_back(base.Filter([=](int cls, double tr, int nReco, int nHit, int nPlHit){
            return cls == c && (!t || tr <= level) && (!o || nReco == 1) && (!a || nHit == nPlHit);
        }, {"evClass", "tubeRadius", "nRecoEv", "nTrackerHitsEv", "nPlanesHitEv"}).Count());
    }
    FILE* f = fopen(out, "w");
    fprintf(f, "variant,nCE,nMix,nBkg,level\n");
    size_t i = 0;
    for (const V& x : vars){fprintf(f, "%s,%llu,%llu,%llu,%.5f\n", x.name, (unsigned long long)*counts[i], (unsigned long long)*counts[i + 1], (unsigned long long)*counts[i + 2], level); i += 3;}
    fclose(f);
}
