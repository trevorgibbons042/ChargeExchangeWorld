#pragma once
#include <TError.h>
#include <TFile.h>
#include <TTree.h>

#include <map>
#include <string>

#include "FitCore.h"

// Angles and AnglesCE are views of tree AnglesRaw, selected by AngleSelection(view)
// No namespace-scope globals with runtime initializers: ACLiC fails to load on LCRC
static constexpr const char* kAngleTree = "AnglesRaw";

// Angles: all rows; AnglesCE: rows with inCE
static std::string AngleSelection(const std::string& view){return view == "AnglesCE" ? "inCE == 1" : "1";}
// zdcKEAll (true) or zdcKEAllD (detector)
static std::string KeVar(const std::string& sfx){return sfx.empty() ? "zdcKEAll" : "zdcKEAllD";}

// Cut files in cuts/; rows already pass the cut in the file name
// cut_CE, cut_CEall, cut_ParentTracker: CutPlots.cpp; cut_events (Events): ReconAngleAll.cpp
// AnglesRaw repeats the event columns; purity tally and nHitPlane<i> are only in Events

// Events tree, opened once; nullptr if the file is missing
inline TTree* EventsTree(){
    static TFile* f = TFile::Open("cuts/cut_events.root", "READ");
    return f && !f->IsZombie() ? (TTree*)f->Get("Events") : nullptr;
}

// Tree of a cut file, opened once; nullptr with an Error if missing. No friends
inline TTree* OpenCut(const std::string& file, const std::string& tree){
    static std::map<std::string, TFile*> files;
    TFile*& f = files[file];
    if (!f) f = TFile::Open(file.c_str(), "READ");
    TTree* t = f && !f->IsZombie() ? (TTree*)f->Get(tree.c_str()) : nullptr;
    if (!t) Error("OpenCut", "tree %s missing in %s (run CutPlots.cpp (events) / ReconAngleAll.cpp / CutPlots.cpp)", tree.c_str(), file.c_str());
    return t;
}
