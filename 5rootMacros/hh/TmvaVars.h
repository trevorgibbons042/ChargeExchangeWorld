#pragma once
// Classifier inputs shared by training and apply: AnglesRaw columns a real detector measures
// No truth columns. Signal: isFromCE == 1, background: 0
#include <cmath>
#include <string>
#include <vector>
#include "FitCore.h"

struct TmvaVar {std::string name; char type; std::string unit;}; // type 'D' double or 'I' int, as in the AnglesRaw branch

// Block count decides if nPlanesUsed is used; train and apply on runs with the same count
inline std::vector<TmvaVar> TmvaVariables(){
    std::vector<TmvaVar> v = {
        {"zdcKEAllD", 'D', "MeV"}, {"outDTheta", 'D', "rad"}, {"lastXD", 'D', "mm"}, {"lastYD", 'D', "mm"}, {"nChargedParticle", 'I', ""}};
    // with 2 planes nPlanesUsed is constant and TMVA stops, so it joins from 3 planes
    if (StackZ(ReadSettings()).planeZ.size() >= 3) v.push_back({"nPlanesUsed", 'I', ""});
    return v;
}

// TMVA cannot take NaN: NaN inputs become kTmvaMissing, keeping short tracks
static constexpr double kTmvaMissing = -999.0;
inline double TmvaValue(double x){return std::isfinite(x) ? x : kTmvaMissing;}
