// K-fold cross validation of the TmvaTrain.cpp BDT on a subsample of the TmvaSplit.cpp files (ROOT 6.14+)
// Run in build/root/<run>/: root -l -b -q 'TmvaCrossVal.cpp'  or  'TmvaCrossVal.cpp(5, 200000)'
// Options: dropVar (drop-one test), fromTmva (rows from an old resultTMVAtraining_SigBkg.root)
// A PBS job needs `module load openblas/0.3.26-gcc-12.3.0` after `module load root`
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TChain.h"
#include "TCut.h"
#include "TFile.h"
#include "TSystem.h"
#include "TTree.h"
#include "ROOT/RDataFrame.hxx"

#include "TMVA/CrossValidation.h"
#include "TMVA/DataLoader.h"
#include "TMVA/Config.h"
#include "TMVA/Tools.h"
#include "TMVA/Types.h"

#include "TmvaVars.h"

namespace {
// zlib level 6 like the sim output (7run.cc), for every Snapshot of this macro
ROOT::RDF::RSnapshotOptions ZlibOpts(){
    ROOT::RDF::RSnapshotOptions o;
    SetZlib6(o);
    return o;
}
// rows of `tree` with fEvent % every == 0 (all for every <= 1), single threaded
ULong64_t Thin(const char* inFile, const char* treeName, const char* outFile, ULong64_t every, const std::vector<std::string>& columns){
    ROOT::RDataFrame df(treeName, inFile);
    auto kept = every > 1 ? df.Filter(Form("fEvent %% %llu == 0", every)) : df.Filter("true");
    auto snap = kept.Snapshot(treeName, outFile, columns, ZlibOpts());
    return *snap->Count();
}

// The inputs and the rows of the subsample files the cross validation trains on
struct Sample {
    std::vector<TmvaVar> vars;
    std::vector<std::string> columns;
    ULong64_t nSig = 0, nBkg = 0;
};

// rows of the TMVA file's train and test trees, classID 0 signal, 1 background, all floats
bool SampleFromTmva(const char* fromTmva, bool reuse, const std::string& cvSig, const std::string& cvBkg, ULong64_t maxSignal, ULong64_t maxBackground, int folds, Sample& s){
    if (!reuse && gSystem->AccessPathName(fromTmva)){Error("TmvaCrossVal", "no %s", fromTmva); return false;}
    if (reuse){
        TFile fr(cvSig.c_str()); TTree* tr = (TTree*)fr.Get("TmvaSignal");
        if (!tr){Error("TmvaCrossVal", "no TmvaSignal in %s", cvSig.c_str()); return false;}
        for (auto* b : *tr->GetListOfBranches()){s.vars.push_back({b->GetName(), 'F', ""}); s.columns.push_back(b->GetName());}
        s.nSig = tr->GetEntries();
        TFile fb(cvBkg.c_str()); TTree* tb = (TTree*)fb.Get("TmvaBackground");
        s.nBkg = tb ? tb->GetEntries() : 0;
        return true;
    }
    TChain chain("dataset/TrainTree"); chain.Add(fromTmva); chain.AddFile(fromTmva, TTree::kMaxEntries, "dataset/TestTree");
    for (auto* b : *chain.GetListOfBranches()){
        const std::string n = b->GetName();
        if (n == "classID" || n == "className" || n == "weight" || n == "BDT") continue;
        s.vars.push_back({n, 'F', ""});
        s.columns.push_back(n);
    }
    const ULong64_t nSig = chain.GetEntries("classID == 0"), nBkg = chain.GetEntries("classID == 1");
    // every k-th row of a class by entry number (no event number in the TMVA file), single threaded
    const ULong64_t kSig = nSig > maxSignal ? nSig / maxSignal : 1, kBkg = nBkg > maxBackground ? nBkg / maxBackground : 1;
    ROOT::RDataFrame df(chain);
    auto sig = df.Filter(Form("classID == 0 && rdfentry_ %% %llu == 0", kSig)).Snapshot("TmvaSignal", cvSig, s.columns, ZlibOpts());
    auto bkg = df.Filter(Form("classID == 1 && rdfentry_ %% %llu == 0", kBkg)).Snapshot("TmvaBackground", cvBkg, s.columns, ZlibOpts());
    s.nSig = *sig->Count(); s.nBkg = *bkg->Count();
    std::cout << "==> rows of " << fromTmva << ": " << s.nSig << " signal (every " << kSig << "th of " << nSig << ") and " << s.nBkg << " background (every " << kBkg << "th of " << nBkg << "), " << folds << " folds, inputs " << s.columns.size() << std::endl;
    return true;
}

// The subsample of the files TmvaSplit.cpp wrote
bool SampleFromSplit(const std::string& cvSig, const std::string& cvBkg, ULong64_t maxSignal, ULong64_t maxBackground, int folds, Sample& s){
    const char* signalFile = "cuts/cut_tmva_signal.root";
    const char* backgroundFile = "cuts/cut_tmva_background.root";
    for (const char* f : {signalFile, backgroundFile}) if (gSystem->AccessPathName(f)){Error("TmvaCrossVal", "no %s (run TmvaSplit.cpp first)", f); return false;}
    s.vars = TmvaVariables();
    s.columns = {"fEvent", "trackNo"};
    for (const auto& x : s.vars) s.columns.push_back(x.name);
    ULong64_t nSig = 0, nBkg = 0;
    {
        TFile fs(signalFile), fb(backgroundFile);
        TTree* ts = (TTree*)fs.Get("TmvaSignal"); TTree* tb = (TTree*)fb.Get("TmvaBackground");
        if (!ts || !tb){Error("TmvaCrossVal", "no TmvaSignal or TmvaBackground in the split files"); return false;}
        for (const auto& x : s.vars) if (!ts->GetBranch(x.name.c_str()) || !tb->GetBranch(x.name.c_str())){Error("TmvaCrossVal", "no %s in the split files (run TmvaSplit.cpp of this version)", x.name.c_str()); return false;}
        nSig = ts->GetEntries(); nBkg = tb->GetEntries();
    }
    // odd step, so it does not line up with the even events TmvaSplit.cpp kept (prescale 2)
    const auto step = [](ULong64_t n, ULong64_t most){ULong64_t k = most > 0 ? n / most : 1; if (k > 1 && k % 2 == 0) k++; return k < 1 ? (ULong64_t)1 : k;};
    const ULong64_t kSig = step(nSig, maxSignal), kBkg = step(nBkg, maxBackground);
    s.nSig = Thin(signalFile, "TmvaSignal", cvSig.c_str(), kSig, s.columns);
    s.nBkg = Thin(backgroundFile, "TmvaBackground", cvBkg.c_str(), kBkg, s.columns);
    std::cout << "==> subsample: " << s.nSig << " signal rows (every " << kSig << "th event) and " << s.nBkg << " background rows (every " << kBkg << "th event), " << folds << " folds" << std::endl;
    return true;
}
}

// writes pdf and summary to crossval/ (crossval_oldfile/ for a TMVA file), returns that directory
// F9_PlotReconNew.cpp's job removes plots/10_BDTcuts at start, so crossval/ keeps a copy
static std::string WriteCrossValidation(TMVA::CrossValidation& cv, int folds, ULong64_t nSig, ULong64_t nBkg, const std::vector<TmvaVar>& used, const std::string& drop, bool old, const char* fromTmva){
    const std::string outDir = !drop.empty() ? "crossval_drop" : old ? "crossval_oldfile" : "crossval", tmvaDir = "plots/10_BDTcuts/TMVA";
    gSystem->mkdir(outDir.c_str(), true);
    if (!old && drop.empty()) gSystem->mkdir(tmvaDir.c_str(), true);
    const auto& results = cv.GetResults();
    {
        std::ofstream txt(outDir + (drop.empty() ? std::string("/crossvalidation_summary.txt") : "/" + drop + ".txt"));
        txt << "TMVA::CrossValidation of the BDT, " << folds << " folds, " << nSig << " signal and " << nBkg << " background rows (" << (old ? std::string("training and test rows of ") + fromTmva : std::string("a subsample of cuts/cut_tmva_*.root")) << "), inputs:";
        for (const auto& x : used) txt << " " << x.name;
        txt << "\ndropped: " << (drop.empty() ? std::string("none") : drop) << "\n";
        for (const auto& r : results){
            txt << "ROC integral per fold:";
            for (const auto& kv : r.GetROCValues()) txt << " " << kv.second; // fold number -> ROC integral
            txt << "\nmean " << r.GetROCAverage() << ", standard deviation " << r.GetROCStandardDeviation() << "\n";
        }
    }
    if (!results.empty()){
        TCanvas* c = results[0].Draw(); // the ROC curve of every fold
        if (c && drop.empty()){c->SaveAs((outDir + "/6_crossvalidation_ROC.pdf").c_str()); if (!old) c->SaveAs((tmvaDir + "/6_crossvalidation_ROC.pdf").c_str());}
    }
    if (!old && drop.empty()) gSystem->CopyFile((outDir + "/crossvalidation_summary.txt").c_str(), (tmvaDir + "/crossvalidation_summary.txt").c_str(), true);
    return outDir;
}

void TmvaCrossVal(int folds = 5, ULong64_t maxBackground = 200000, ULong64_t maxSignal = 20000, const char* fromTmva = "", const char* dropVar = ""){
    const bool old = fromTmva && fromTmva[0] != 0;
    const std::string drop = dropVar ? dropVar : ""; // input left out of the training (drop-one test); "none" is the baseline
    const std::string tag = (old ? "Old" : "") + (drop.empty() ? std::string("") : "_drop_" + drop); // old-file and drop-one runs use names that never collide with other runs
    if (folds < 2) folds = 2;
    const std::string cvBase = std::string("cuts/cut_tmva_cv") + (old ? "old" : "");
    const std::string cvSig = cvBase + "_signal.root", cvBkg = cvBase + "_background.root";
    gSystem->mkdir("cuts", true);
    Sample s;
    if (old){
        const bool reuse = !drop.empty() && !gSystem->AccessPathName(cvSig.c_str()) && !gSystem->AccessPathName(cvBkg.c_str()); // a drop-one run uses the subsample of the runs before it
        if (!SampleFromTmva(fromTmva, reuse, cvSig, cvBkg, maxSignal, maxBackground, folds, s)) return;
    } else if (!SampleFromSplit(cvSig, cvBkg, maxSignal, maxBackground, folds, s)) return;
    if (s.nSig < (ULong64_t)folds * 10 || s.nBkg < (ULong64_t)folds * 10){Error("TmvaCrossVal", "too few rows in the subsample for %d folds", folds); return;}

    TFile* inSignal = TFile::Open(cvSig.c_str());
    TFile* inBackground = TFile::Open(cvBkg.c_str());
    TTree* signalTree = (TTree*)inSignal->Get("TmvaSignal");
    TTree* backgroundTree = (TTree*)inBackground->Get("TmvaBackground");

    TMVA::Tools::Instance();
    TFile* out = TFile::Open(("resultTMVACrossValidation" + tag + ".root").c_str(), "RECREATE");
    TMVA::DataLoader dataloader(("datasetCV" + tag).c_str());
    std::vector<TmvaVar> used;
    for (const auto& x : s.vars) if (x.name != drop){dataloader.AddVariable(x.name.c_str(), x.name.c_str(), x.unit.c_str(), x.type); used.push_back(x);}
    if (!drop.empty() && used.size() == s.vars.size() && drop != "none"){Error("TmvaCrossVal", "no input %s to drop", drop.c_str()); return;}
    dataloader.AddSignalTree(signalTree, 1.0);
    dataloader.AddBackgroundTree(backgroundTree, 1.0);
    const TCut noCut = "";
    dataloader.PrepareTrainingAndTestTree(noCut, noCut, "nTrain_Signal=0:nTrain_Background=0:SplitMode=Random:NormMode=NumEvents:!V");

    TMVA::gConfig().EnableMT(NThreads());
    // same options as TmvaTrain.cpp
    TMVA::CrossValidation cv(("SigBkgCV" + tag).c_str(), &dataloader, out, Form("!V:!Silent:Transformations=I:AnalysisType=Classification:NumFolds=%d:NumWorkerProcs=%d:SplitType=Random:FoldFileOutput=False", folds, folds)); // NumWorkerProcs: folds train in parallel, one process each
    cv.BookMethod(TMVA::Types::kBDT, "BDT",
                  "!H:!V:NTrees=850:MinNodeSize=10%:MaxDepth=3:BoostType=AdaBoost:AdaBoostBeta=0.5:UseBaggedBoost:BaggedSampleFraction=0.5:SeparationType=GiniIndex:nCuts=20");
    cv.Evaluate();

    const std::string outDir = WriteCrossValidation(cv, folds, s.nSig, s.nBkg, used, drop, old, fromTmva);
    cv.Print();
    out->Close();
    inSignal->Close();
    inBackground->Close();
    std::cout << "==> Wrote resultTMVACrossValidation" << tag << ".root and " << outDir << "/6_crossvalidation_ROC.pdf, crossvalidation_summary.txt" << std::endl;
}
