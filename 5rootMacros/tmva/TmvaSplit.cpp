// Splits AnglesRaw into signal (isFromCE == 1) and background files for TmvaTrain.cpp: TMVA inputs only, no truth
// Run in build/root/<run>/: root -l -b -q 'TmvaSplit.cpp("cuts/cut_angles_all.root", 2)'
// prescale keeps events with fEvent % prescale == 0; F9 runs BDT cut fits on the other events only
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "TFile.h"
#include "TSystem.h"
#include "TTree.h"
#include "ROOT/RDataFrame.hxx"
#include "ROOT/RDFHelpers.hxx" // RunGraphs
#include "ROOT/RSnapshotOptions.hxx"

#include "TmvaVars.h"
#include "CutFiles.h"

void TmvaSplit(const char* input = "cuts/cut_angles_all.root", int prescale = 2){
    if (gSystem->AccessPathName(input)){Error("TmvaSplit", "no %s", input); return;}
    if (prescale < 1) prescale = 1;

    const std::vector<TmvaVar> vars = TmvaVariables();
    std::vector<std::string> columns = {"fEvent", "trackNo"}; // isFromCE only picks the rows below, it is not written
    {
        TFile in(input);
        TTree* raw = (TTree*)in.Get("AnglesRaw");
        if (!raw){Error("TmvaSplit", "no AnglesRaw in %s", input); return;}
        for (const auto& x : vars){
            if (!raw->GetBranch(x.name.c_str())){Error("TmvaSplit", "AnglesRaw has no %s (run ReconAngleAll.cpp of this version)", x.name.c_str()); return;}
            columns.push_back(x.name);
        }
    }

    ROOT::EnableImplicitMT(NThreads());
    ROOT::RDataFrame df("AnglesRaw", input);
    ROOT::RDF::RNode kept = df.Filter(Form("fEvent %% %d == 0", prescale));
    for (const auto& x : vars) if (x.type == 'D') kept = kept.Redefine(x.name, Form("TMath::Finite(%s) ? %s : %g", x.name.c_str(), x.name.c_str(), kTmvaMissing)); // NaN -> kTmvaMissing, no row is dropped
    auto signal = kept.Filter("isFromCE == 1");
    auto background = kept.Filter("isFromCE == 0");
    // lazy Snapshots + RunGraphs: one pass over AnglesRaw writes both files and counts rows
    ROOT::RDF::RSnapshotOptions lazy; lazy.fLazy = true; SetZlib6(lazy); // zlib level 6 like the sim output (7run.cc)
    auto signalFile = signal.Snapshot("TmvaSignal", "cuts/cut_tmva_signal.root", columns, lazy);
    auto backgroundFile = background.Snapshot("TmvaBackground", "cuts/cut_tmva_background.root", columns, lazy);
    auto nSigRes = signal.Count(), nBkgRes = background.Count();
    ROOT::RDF::RunGraphs({signalFile, backgroundFile, nSigRes, nBkgRes});
    const ULong64_t nSig = *nSigRes, nBkg = *nBkgRes;
    std::cout << "==> cuts/cut_tmva_signal.root " << nSig << " rows, cuts/cut_tmva_background.root " << nBkg << " rows (prescale " << prescale << ")" << std::endl;
    {std::ofstream out("cuts/tmva_prescale.txt"); out << prescale << "\n";} // F9_PlotReconNew.cpp leaves these training events out of the BDT cut fits
}
