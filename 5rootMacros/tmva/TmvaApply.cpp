// Applies the TmvaTrain.cpp BDT to every row of AnglesRaw; writes TMVAScores in the same row order
// (row r = AnglesRaw entry r; NaN inputs go in as kTmvaMissing). Multithreaded.
// Run in build/root/<run>/: root -l -b -q 'TmvaApply.cpp("cuts/cut_angles_all.root", "cuts/tmva_scores.root")'
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <string>
#include <thread>
#include <vector>

#include "TFile.h"
#include "TROOT.h"
#include "TSystem.h"
#include "TTree.h"

#include "TMVA/Reader.h"
#include "TMVA/Tools.h"

#include "TmvaVars.h"
#include "CutFiles.h"

namespace tmvaapply {
// one slice [lo, hi) per worker; Readers keep float addresses, so slices are never moved
struct Slice {
    Long64_t lo = 0, hi = 0;
    std::vector<Float_t> in;
    TMVA::Reader* reader = nullptr;
    std::vector<Double_t> bdt;
};
}

static void ScoreSlice(tmvaapply::Slice& s, const char* input, const std::vector<TmvaVar>& vars){
    TFile in(input);
    TTree* raw = (TTree*)in.Get("AnglesRaw");
    // branches keep their own type, the reader takes floats
    std::vector<Double_t> asDouble(vars.size(), 0.0);
    std::vector<Int_t> asInt(vars.size(), 0);
    raw->SetBranchStatus("*", 0);
    for (std::size_t i = 0; i < vars.size(); i++){
        raw->SetBranchStatus(vars[i].name.c_str(), 1);
        if (vars[i].type == 'D') raw->SetBranchAddress(vars[i].name.c_str(), &asDouble[i]);
        else raw->SetBranchAddress(vars[i].name.c_str(), &asInt[i]);
    }
    s.bdt.reserve((std::size_t)(s.hi - s.lo));
    for (Long64_t e = s.lo; e < s.hi; e++){
        raw->GetEntry(e);
        for (std::size_t i = 0; i < vars.size(); i++) s.in[i] = (Float_t)TmvaValue(vars[i].type == 'D' ? asDouble[i] : (double)asInt[i]);
        s.bdt.push_back(s.reader->EvaluateMVA("BDT"));
    }
}

// slices are filled in order, so rows keep the AnglesRaw order
static void WriteScores(const std::vector<tmvaapply::Slice>& slices, const char* output){
    TFile outFile(output, "RECREATE", "", 106); // zlib level 6 like the sim output (7run.cc)
    TTree scores("TMVAScores", "BDT score of every row of AnglesRaw");
    Double_t bdt = 0;
    scores.Branch("BDT", &bdt);
    for (const auto& s : slices){
        for (std::size_t r = 0; r < s.bdt.size(); r++){
            bdt = s.bdt[r];
            scores.Fill();
        }
    }
    scores.Write();
    outFile.Close();
}

void TmvaApply(const char* input = "cuts/cut_angles_all.root", const char* output = "cuts/tmva_scores.root"){
    const auto t0 = std::chrono::steady_clock::now();
    const char* weights = "dataset/weights/SigBkg_BDT.weights.xml";
    if (gSystem->AccessPathName(input)){Error("TmvaApply", "no %s", input); return;}
    if (gSystem->AccessPathName(weights)){Error("TmvaApply", "no %s (run TmvaTrain.cpp first)", weights); return;}

    const std::vector<TmvaVar> vars = TmvaVariables();
    Long64_t n = 0;
    {
        TFile in(input);
        TTree* raw = (TTree*)in.Get("AnglesRaw");
        if (!raw){Error("TmvaApply", "no AnglesRaw in %s", input); return;}
        for (const auto& x : vars) if (!raw->GetBranch(x.name.c_str())){Error("TmvaApply", "AnglesRaw has no %s", x.name.c_str()); return;}
        n = raw->GetEntries();
    }

    ROOT::EnableThreadSafety();
    TMVA::Tools::Instance();
    const unsigned nWork = (unsigned)std::max<Long64_t>(1, std::min<Long64_t>((Long64_t)NThreads(), n / 1000 + 1));
    std::vector<tmvaapply::Slice> slices(nWork);
    // BookMVA is not thread safe: book the Readers one after another
    for (unsigned k = 0; k < nWork; k++){
        tmvaapply::Slice& s = slices[k];
        s.lo = n * k / nWork; s.hi = n * (k + 1) / nWork;
        s.in.assign(vars.size(), 0.f);
        s.reader = new TMVA::Reader("!Color:!Silent");
        for (std::size_t i = 0; i < vars.size(); i++) s.reader->AddVariable(vars[i].name.c_str(), &s.in[i]);
        s.reader->BookMVA("BDT", weights);
    }
    std::cout << "==> " << nWork << " threads scoring " << n << " rows" << std::endl;

    std::vector<std::thread> pool;
    for (unsigned k = 0; k < nWork; k++) pool.emplace_back([&, k]{ScoreSlice(slices[k], input, vars);});
    for (auto& t : pool) t.join();
    for (auto& s : slices){delete s.reader; s.reader = nullptr;}

    WriteScores(slices, output);
    std::cout << "==> Wrote " << n << " BDT scores to " << output << " in " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s" << std::endl;
}
