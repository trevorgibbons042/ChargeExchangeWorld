#include <ROOT/RDFHelpers.hxx> // RunGraphs, RResultHandle
#include <ROOT/RDataFrame.hxx>
#include <ROOT/RSnapshotOptions.hxx>
#include <TFile.h>
#include <TSystem.h>
#include <TTree.h>
#include <algorithm>
#include <string>
#include <vector>
#include "FitCore.h"
#include <TChain.h>
#include <TString.h>
#include <cstdio>
#include <unordered_map>
#include <unordered_set>
#include <TROOT.h>
#include <array>
#include <cmath>
#include <map>
#include <set>
#include <tuple>
#include "CutFiles.h"

// CutPlots("events"): cuts/cut_*.root from the sim output, after ReconAngleAll
// CutPlots("count"): CE counts per block and tracker plane, after "events"


// CutEvents (part "events")
void CutEvents(){
    ROOT::EnableImplicitMT(NThreads());
    
    TChain events("ParticleInfo");
    TChain ChargeExchange("ChargeExchange_values");
    events.Add("output0_t*.root");
    ChargeExchange.Add("output0_t*.root");

    // CE (fEvent, TrackID) read as one key; TChain::Draw + GetV1 kept only part of them
    ROOT::RDataFrame dfCESel(ChargeExchange);
    auto keys = dfCESel.Filter(CarbonCeCut())
        .Define("ceKey", [](int ev, int id){return ((long long)ev << 32) | (unsigned int)id;}, {"fEvent", "TrackID"})
        .Take<long long>("ceKey");
    // cut_CEall is booked here so one RunGraphs pass makes keys and file
    const std::string ceTreeName = ChargeExchange.GetName();
    {
        ROOT::RDF::RSnapshotOptions lazyAll; SetZlib6(lazyAll); lazyAll.fLazy = true; // zlib level 6 like the sim output (7run.cc)
        auto ceAllSnap = ROOT::RDataFrame(ChargeExchange).Snapshot(ceTreeName, "cuts/cut_CEall.root", "", lazyAll);
        std::vector<ROOT::RDF::RResultHandle> handles0{keys, ceAllSnap};
        ROOT::RDF::RunGraphs(handles0);
    }

    // lookup tables: a long string cut is slow to JIT and test
    std::unordered_map<int, std::vector<int>> ceTracksInEvent;
    std::unordered_set<long long> ceEventParent;
    for (long long k : *keys){
        ceEventParent.insert(k);
        ceTracksInEvent[int(k >> 32)].push_back(int(k & 0xffffffff));
    }
    printf(">>> CutEvents: %zu carbon CE in %zu events\n", keys->size(), ceTracksInEvent.size());

    // event has a charge exchange
    auto inEvent = [&](int ev){return ceTracksInEvent.count(ev) > 0;};
    // track is a child of a charge exchange track in this event
    auto isParent = [&](int ev, int parent){return ceEventParent.count(((long long)ev << 32) | (unsigned int)parent) > 0;};

    ROOT::RDataFrame df(events);

    // Stages chain: sim -> cut_CE, cut_CEall; cut_CE -> cut_ParentTracker
    // Result handles keep files open: clear them before the next stage reads (else trees go missing)
    ROOT::RDF::RSnapshotOptions lazy; SetZlib6(lazy); // zlib level 6 like the sim output
    lazy.fLazy = true;
    const std::string pInfo = events.GetName(), ceTree = ChargeExchange.GetName();

    {
        std::vector<ROOT::RDF::RResultHandle> handles;
        handles.emplace_back(df.Filter(inEvent, {"fEvent"}).Snapshot(pInfo, "cuts/cut_CE.root", "", lazy));
        ROOT::RDF::RunGraphs(handles);
    }
    {
        std::vector<ROOT::RDF::RResultHandle> handles;
        ROOT::RDataFrame dfCEfile(pInfo, "cuts/cut_CE.root"); // stays alive until RunGraphs
        auto children = dfCEfile.Filter(isParent, {"fEvent", "ParentID"});
        handles.emplace_back(children.Filter("boundaryType == 0 && pdg == 2212").Snapshot(pInfo, "cuts/cut_ParentTracker.root", "", lazy));
        ROOT::RDF::RunGraphs(handles);
    }
    ROOT::RDF::RSnapshotOptions update; SetZlib6(update); // zlib level 6 like the sim output
    update.fMode = "UPDATE";
    ROOT::RDataFrame dfCEallRows(ceTree, "cuts/cut_CEall.root");
    dfCEallRows.Filter(CarbonCeCut()).Snapshot(ceTree, "cuts/cut_CE.root", "", update); // carbon-block CE rows, beside ParticleInfo
}

// CountCE (part "count")

// CE proton tracker hits (boundaryType 0) and detector entries (boundaryType 2)
struct ProtonHits {
    std::map<std::tuple<long,long,long>, std::array<double,4>> tracker;
    std::map<std::pair<long,long>, std::array<double,4>> detector;
};

// (event, track id) of every carbon-block CE
static std::set<std::pair<long,long>> ReadCeKeys(TTree* ceCarbon){
    // per-thread-slot containers merged afterwards, so no global lock
    ROOT::RDataFrame dfCE(*ceCarbon);
    std::vector<std::set<std::pair<long,long>>> slotKeys(dfCE.GetNSlots());
    dfCE.ForeachSlot([&](unsigned slot, Int_t ev, Int_t trk){slotKeys[slot].insert({ev, trk});}, {"fEvent", "TrackID"});
    std::set<std::pair<long,long>> ceKeys;
    for (auto &k : slotKeys) ceKeys.insert(k.begin(), k.end());
    return ceKeys;
}

// One pass over ParticleInfo, nothing big held in memory
static ProtonHits ReadProtonHits(TTree* info, const std::set<std::pair<long,long>>& ceKeys){
    // per-thread containers, merged after the pass
    std::vector<ProtonHits> locals(std::max(1u, ROOT::GetThreadPoolSize()));
    ROOT::RDataFrame(*info).ForeachSlot([&](unsigned slot, Int_t ev, Int_t parent, Int_t pdg, Int_t bt,
                                            Double_t fx, Double_t fy, Double_t fz, Double_t fdx, Double_t fdy){
        ProtonHits &l = locals[slot];
        if (pdg != 2212 || !ceKeys.count({ev, parent})) return;
        if (bt == 0) l.tracker[{ev, parent, std::lround(fz)}] = {fx, fy, fdx, fdy};
        else if (bt == 2) l.detector[{ev, parent}] = {fx, fy, fdx, fdy};
    }, {"fEvent", "ParentID", "pdg", "boundaryType", "fX", "fY", "fZ", "fDx", "fDy"});

    ProtonHits hits;
    for (auto &l : locals) {
        hits.tracker.insert(l.tracker.begin(), l.tracker.end());
        for (auto &kv : l.detector) hits.detector[kv.first] = kv.second;
    }
    return hits;
}

// tree Block<b+1>: CE of carbon block [lo, hi] and where their protons reach
static void WriteBlockTree(TTree* ceCarbon, const ProtonHits& hits, size_t b, double lo, double hi,
                           const std::vector<std::pair<long,long>>& planes, const std::vector<std::string>& ceBranches, const TString& outname){
    TString sel = Form("fZ>=%.6f && fZ<=%.6f", lo - 1.0, hi + 1.0); // the carbon atoms of CarbonCeCut are already applied (cut_CE.root)

    // CE protons (daughters of the CE track) that reach the first tracker past this block
    auto next = std::find_if(planes.begin(), planes.end(),
                             [&](const std::pair<long,long> &pl){ return pl.first > hi; });
    bool hasNext = next != planes.end();
    const long nextLo = hasNext ? next->first : 0, nextHi = hasNext ? next->second : 0;

    // per CE: next tracker reached, x, y, block x, y; then the same for the detector
    auto perCE = [&](Int_t evI, Int_t parentI){
        const long ev = evI, parent = parentI;
        std::array<double,10> r = {0,0,0,0,0,0,0,0,0,0};
        if (hasNext) {
            auto hit = hits.tracker.lower_bound({ev, parent, nextLo});
            if (hit != hits.tracker.end() && std::get<0>(hit->first) == ev && std::get<1>(hit->first) == parent && std::get<2>(hit->first) <= nextHi) {
                r[0] = 1; r[1] = hit->second[0]; r[2] = hit->second[1]; r[3] = hit->second[2]; r[4] = hit->second[3];
            }
        }
        auto det = hits.detector.find({ev, parent});
        if (r[0] && det != hits.detector.end()) {
            r[5] = 1; r[6] = det->second[0]; r[7] = det->second[1]; r[8] = det->second[2]; r[9] = det->second[3];
        }
        return r;
    };
    ROOT::RDF::RNode df = ROOT::RDataFrame(*ceCarbon).Filter(sel.Data(), "block z window");
    df = df.Define("ceRow", perCE, {"fEvent", "TrackID"})
           .Define("reachedNextTracker", [](const std::array<double,10> &r){return (Int_t)r[0];}, {"ceRow"})
           .Define("reachedDetector", [](const std::array<double,10> &r){return (Int_t)r[5];}, {"ceRow"});
    std::vector<std::string> cols = ceBranches;
    cols.push_back("reachedNextTracker");
    // the double columns of ceRow, one Define each
    const auto addCol = [&](const char *name, int idx){
        df = df.Define(name, [idx](const std::array<double,10> &r){return r[idx];}, {"ceRow"});
        cols.push_back(name);
    };
    addCol("trackerX", 1); addCol("trackerY", 2); addCol("trackerDX", 3); addCol("trackerDY", 4);
    addCol("detectorDX", 8); addCol("detectorDY", 9); addCol("detectorX", 6); addCol("detectorY", 7);
    cols.push_back("reachedDetector");
    ROOT::RDF::RSnapshotOptions opts; SetZlib6(opts); // zlib level 6 like the sim output
    opts.fMode = b == 0 ? "RECREATE" : "UPDATE";
    df.Snapshot(Form("Block%zu", b + 1), outname.Data(), cols, opts);
    TFile f(outname, "UPDATE");
    if (auto *t = (TTree*)f.Get(Form("Block%zu", b + 1))) {
        t->SetTitle(Form("CE in block %zu, z %.0f to %.0f mm", b + 1, lo, hi));
        t->Write("", TObject::kOverwrite);
    }
}

void CountCE(){
    const TString outname = "cuts/cut_blocks.root";

    ROOT::EnableImplicitMT(NThreads());

    // cut_CE.root already applies CarbonCeCut, so blocks only need the z window
    TTree* ceCarbon = OpenCut("cuts/cut_CE.root", "ChargeExchange_values");
    if (!ceCarbon){Error("CountCE", "no cuts/cut_CE.root (run CutPlots.cpp (events))"); return;}
    // CE protons come from ParticleInfo of cut_CE.root
    TTree* info = OpenCut("cuts/cut_CE.root", "ParticleInfo");
    if (!info){Error("CountCE", "no ParticleInfo in cuts/cut_CE.root (run CutPlots.cpp (events))"); return;}
    if (ceCarbon->GetEntries() == 0 || info->GetEntries() == 0) return;

    const std::set<std::pair<long,long>> ceKeys = ReadCeKeys(ceCarbon);
    if (ceKeys.empty()) return;

    // block and tracker z (mm) from settings.csv geometry (StackZ, FitCore.h)
    const auto st = ReadSettings();
    const double carbonMm = st.at("CarbonThickness") * 1000.0, detectorMm = 0.5;
    const StackLayout stack = StackZ(st);
    std::vector<std::pair<double,double>> blocks; // [lowest z, highest z] (mm) of each carbon block
    std::vector<std::pair<long,long>> planes;     // [lowest z, highest z] (mm) of each tracker plane
    for (const double zc : stack.planeZ) planes.push_back({std::lround(zc - detectorMm / 2), std::lround(zc + detectorMm / 2)});
    for (const double zc : stack.blockZ) blocks.push_back({zc - carbonMm / 2, zc + carbonMm / 2});

    const ProtonHits hits = ReadProtonHits(info, ceKeys);

    // one MT RDataFrame pass per block tree; row order is not entry order
    gSystem->Unlink(outname);
    std::vector<std::string> ceBranches;
    for (auto *br : *ceCarbon->GetListOfBranches()) ceBranches.push_back(br->GetName());
    for (size_t b = 0; b < blocks.size(); b++) WriteBlockTree(ceCarbon, hits, b, blocks[b].first, blocks[b].second, planes, ceBranches, outname);
}

void CutPlots(const char* partArg = ""){ // const char*: a std::string macro argument fails on the Mac cling
    const std::string part = partArg;
    if (part == "events"){CutEvents(); return;} // the cut files of the sim output, after ReconAngleAll in run_all.sh
    if (part == "count"){CountCE(); return;} // the CE counts per block, after CutEvents
    Error("CutPlots", "part must be events or count");
}
