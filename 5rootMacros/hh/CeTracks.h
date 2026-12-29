#pragma once
#include <ROOT/RDataFrame.hxx>
#include <TChain.h>

#include <map>
#include <set>
#include <vector>

#include "FitCore.h"

// Event -> CE neutron track IDs (CarbonCeCut), read from the sim output_t*.root
// A tracker hit is a CE child proton when its ParentID is in its event's set; z in mm
// Needs ROOT::EnableImplicitMT first; false without ChargeExchange_values
inline bool CarbonCeTracks(const std::vector<double>& blockZ, double halfBlockMm, double zdcFrontMm, std::map<int, std::set<int>>& ceTracks, const char* caller){
    TChain ceChain("ChargeExchange_values");
    ceChain.Add("output0_t*.root");
    if (ceChain.LoadTree(0) < 0){Error(caller, "no ChargeExchange_values in output0_t*.root"); return false;}
    ROOT::RDataFrame dfCEAll(ceChain);
    // CarbonCeCut() as a typed lambda (a JIT Filter string fails on the Mac)
    auto dfCE = dfCEAll.Filter([blockZ, halfBlockMm, zdcFrontMm](double did, double z){
        if (!(did > 0) || !(z < zdcFrontMm)) return false;
        for (const double zc : blockZ) if (z > zc - halfBlockMm && z < zc + halfBlockMm) return true;
        return false;
    }, {"didChargeExchange", "fZ"});
    std::vector<std::map<int, std::set<int>>> slotCeTracks(dfCEAll.GetNSlots());
    dfCE.ForeachSlot([&](unsigned slot, int eventID, int trackID){
        slotCeTracks[slot][eventID].insert(trackID);
    }, {"fEvent", "TrackID"});
    for (auto &m : slotCeTracks) {
        for (auto &[ev, ids] : m) ceTracks[ev].insert(ids.begin(), ids.end());
    }
    return true;
}
