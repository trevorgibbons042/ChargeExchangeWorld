// ExtractEvent.cpp(event): copies every row of one event out of a run folder into a small folder ev_<event>/, so PlotTubeDebug(event) can run on a laptop.
// Run inside the run folder (it holds output0_t*.root, cuts/ and settings.csv):  root -l -b -q 'ExtractEvent.cpp(4432885)'
// ev_<event>/ gets the same layout PlotTubeDebug reads: output0_t0.root (TrackerHitsAll, ChargeExchange_values), cuts/cut_angles_all.root (AnglesRaw), cuts/cut_CE.root (ChargeExchange_values), settings.csv.
#include <TSystem.h>
#include <TChain.h>
#include <TFile.h>
#include <TTree.h>
#include <ROOT/RDataFrame.hxx>
#include <string>

static void ExtractTree(const char* inFiles, const char* tree, const std::string& outFile, const std::string& filter, const char* outTree){
    ROOT::RDF::RSnapshotOptions opt; opt.fMode = "UPDATE";
    ROOT::RDataFrame df(tree, inFiles);
    auto n = df.Filter(filter).Snapshot(outTree, outFile, ".*", opt); // every column, only the rows of the event
    printf(">>> ExtractEvent %s -> %s:%s, %lld rows\n", tree, outFile.c_str(), outTree, (long long)*n->Count()); fflush(stdout);
}

void ExtractEvent(int event){
    ROOT::EnableImplicitMT(8);
    const std::string dir = "ev_" + std::to_string(event), f = "fEvent==" + std::to_string(event);
    gSystem->mkdir((dir + "/cuts").c_str(), kTRUE);
    ExtractTree("output0_t*.root", "TrackerHitsAll", dir + "/output0_t0.root", "boundaryType==0&&" + f, "TrackerHitsAll");
    ExtractTree("output0_t*.root", "ChargeExchange_values", dir + "/output0_t0.root", f, "ChargeExchange_values"); // CarbonCeTracks (CeTracks.h) reads the CE neutron IDs from here
    ExtractTree("cuts/cut_angles_all.root", "AnglesRaw", dir + "/cuts/cut_angles_all.root", f, "AnglesRaw");
    ExtractTree("cuts/cut_CE.root", "ChargeExchange_values", dir + "/cuts/cut_CE.root", f, "ChargeExchange_values");
    gSystem->CopyFile("settings.csv", (dir + "/settings.csv").c_str(), kTRUE);
    printf(">>> ExtractEvent wrote %s/ (rsync it to the Mac)\n", dir.c_str());
}
