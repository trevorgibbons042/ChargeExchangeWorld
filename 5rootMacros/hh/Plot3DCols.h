#pragma once
// Plot3D values of F1_2_Plot3D.cpp from AnglesRaw columns; every row is a fit (isReco = 1)
// P3() rewrites isReco/rawVal/rawOk(fEvent, k) into the formula of slot k (see switch below)
#include <regex>
#include <string>
#include <unordered_map>

// formula of slot k; usable by both TTree::Draw and RDataFrame
inline std::string P3Formula(int k){
    const auto deg = [](const std::string& x){return "(" + x + "*TMath::RadToDeg())";};
    const auto azimuth = [&](const std::string& v){return deg("(" + v + "<0?" + v + "+TMath::TwoPi():" + v + ")");}; // 0 to 360
    const auto orNaN = [](const std::string& valid, const std::string& x){return "(" + valid + "?" + x + ":TMath::QuietNaN())";};
    const auto count = [&](const std::string& v){return orNaN(v + ">=0", v);}; // a negative count: not there
    switch (k){
        case 0: return "resRms"; case 1: return "resDRms"; case 2: return "impact"; case 3: return "impactD"; case 4: return "r2"; case 5: return "r2D";
        case 6: return "nChargedParticle";
        case 7: return count("nZdcCharged");
        case 8: return "resHalfRatioD";
        case 9: return deg("thetaRelN");
        case 10: return "nHits";
        case 11: return deg("thetaRelND");
        case 12: return "firstXD"; case 13: return "firstYD";
        case 14: return azimuth("phiRelN");
        case 15: return azimuth("phiRelND");
        case 16: return "z_bx_reconVertexOut";
        case 17: return count("nTrackerHitsEv");
        case 18: return count("nTrackerTracksEv");
        case 19: return count("nMaxChargedPerPlaneEv");
        case 20: return deg("thetaRelNDMin");
        case 21: return deg("thetaRelNDMax");
        case 22: return "phiRelNDHalf";
        case 23: return deg("thetaRelNDBMin");
        case 24: return deg("thetaRelNDBMax");
        case 25: return "phiRelNDBHalf";
        case 26: return orNaN("(nPlanesHitEv>0&&nTrackerHitsEv>=0)", "nTrackerHitsEv*1.0/nPlanesHitEv");
        default: return "TMath::QuietNaN()";
    }
}

// Rewrites the isReco/rawVal/rawOk calls of a TTree::Draw expression or cut into the formulas.
inline std::string P3(const std::string& s){
    thread_local std::unordered_map<std::string, std::string> cache; // the same expressions and cuts come back in many calls
    if (const auto hit = cache.find(s); hit != cache.end()) return hit->second;
    static const std::regex fn(R"(\bisReco\s*\(\s*fEvent\s*\))");
    static const std::regex call(R"(\braw(Val|Ok)\s*\(\s*fEvent\s*,\s*(\d+)\s*\))");
    std::string o = std::regex_replace(s, fn, "(1==1)"); // every row of AnglesRaw is a reconstructed fit
    std::string out;
    auto last = o.cbegin();
    for (std::sregex_iterator it(o.begin(), o.end(), call), end; it != end; ++it){
        const auto& m = *it;
        out.append(last, m[0].first);
        const std::string f = P3Formula(std::stoi(m[2].str()));
        out += m[1].str() == "Val" ? f : "(TMath::Finite(" + f + ")==1)";
        last = m[0].second;
    }
    out.append(last, o.cend());
    cache.emplace(s, out);
    return out;
}
