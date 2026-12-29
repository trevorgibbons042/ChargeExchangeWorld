#include "FitCore.h"
#include "CutFiles.h"
#include <TTree.h>
#include <TROOT.h>
#include <TMath.h>
#include <ROOT/RDataFrame.hxx>
#include <ROOT/TBufferMerger.hxx>
#include <ROOT/TThreadExecutor.hxx>

#include <algorithm>
#include <array>
#include <map>
#include <cmath>
#include <string>
#include <vector>

namespace apt {

using EventTrack = std::pair<int, int>; // (event, track id)

// CE angles of one row (rad, true neutron frame)
struct CeAngles {ULong64_t entry = 0; double theta = 0, phi = 0;};
using CeMap = std::map<EventTrack, CeAngles>;

// Recon angles of one track: Th*, PhHalf est neutron range (rad); Lab*: about lab z axis
// ThB*, PhB*: block grid range (est neutron frame); ThL*, PhL*: same about lab z
struct Angles {double LastPhi, LastTheta; double LabPhi = 0, LabTheta = 0; double ThMin = 0, ThMax = 0, PhHalf = 0; double ThBMin = NAN, ThBMax = NAN, PhBHalf = NAN, ThLMin = NAN, ThLMax = NAN, PhLHalf = NAN;};

// The recon track picked for an event, ZdcKEAllD the detector KE
struct Pick {int nCEUsed = -1, trackNo = 0; double ZdcKEAllD = 0; Angles recon, block;};

static double Deg(double rad){return rad*180/TMath::Pi();}

// theta, phi (deg), t and AP; recon and CE use the lab beam momentum
struct Values {
    double theta, phi, t, ap;
    void Book(TTree* tree, const std::string& tag){
        tree->Branch(("theta" + tag).c_str(), &theta);
        tree->Branch(("phi" + tag).c_str(), &phi);
        tree->Branch(("t" + tag).c_str(), &t);
        tree->Branch(("ap" + tag).c_str(), &ap);
    }
    void Set(double thetaRad, double phiRad, double apScale){
        phi   = Deg(phiRad);
        theta = Deg(thetaRad);
        t     = TFromAngle(kBeamMomentum, thetaRad);
        ap    = APFromT(kBeamMomentum, t, apScale);
    }
    void SetDifference(const Values& re, const Values& ce){
        theta = re.theta - ce.theta;
        phi = std::remainder(re.phi - ce.phi, 360.0);
        t = re.t - ce.t;
        ap = re.ap - ce.ap;
    }
};

// A theta range (deg), the AP at its ends and the phi half width (rad, as it is)
struct Range {
    double thetaMin, thetaMax, apMin, apMax, phiHalf;
    void Book(TTree* tree, const std::string& tag, bool withAP = true){
        tree->Branch(("theta" + tag + "Min").c_str(), &thetaMin);
        tree->Branch(("theta" + tag + "Max").c_str(), &thetaMax);
        if (withAP){
            tree->Branch(("ap" + tag + "Min").c_str(), &apMin);
            tree->Branch(("ap" + tag + "Max").c_str(), &apMax);
        }
        tree->Branch(("phi" + tag + "Half").c_str(), &phiHalf);
    }
    void Set(double thMin, double thMax, double phHalf, double apScale){
        thetaMin = Deg(thMin); thetaMax = Deg(thMax); phiHalf = phHalf;
        apMin = APFromT(kBeamMomentum, TFromAngle(kBeamMomentum, thMin), apScale);
        apMax = APFromT(kBeamMomentum, TFromAngle(kBeamMomentum, thMax), apScale);
    }
};

// five output trees per chunk, filled from one row so entries line up (friends)
struct ChunkTrees {
    int eventID;
    double zdcKEAllD; // the detector KE of the event (zdcKEAllD of AnglesRaw)
    Values ce, re, reD, diff, diffD;
    double thetaReLab, phiReLab, thetaReDLab, phiReDLab; // recon angles about the lab z axis (degrees), no neutron estimate
    Range rangeRe, rangeReD;  // est neutron range of the recon proton
    Range rangeB;             // the block grid range alone (est neutron frame)
    Range rangeLab;           // the block grid range about the lab z axis, no AP
    std::array<TTree*, 5> trees;

    ChunkTrees(){
        // zdcKEAllD bound to the detector KE, the two branches every tree starts with
        auto makeTree = [&](const char* name, const char* title){
            TTree* t = new TTree(name, title);
            t->Branch("fEvent", &eventID);
            t->Branch("zdcKEAllD", &zdcKEAllD);
            return t;
        };
        trees = {makeTree("CE_DE", "values from ChargeExchange directly"),
                 makeTree("CalcValsRe_DE", "Calculated AP and t from recon"),
                 makeTree("CalcValsReD_DE", "Calculated AP and t from recon Dectector Blocks"),
                 makeTree("CalcValsReDIFF_DE", "Difference Calculated AP and t from recon"),
                 makeTree("CalcValsReDDIFF_DE", "Difference Calculated AP and t from recon Dectector Blocks")};

        ce.Book(trees[0], "CE");

        re.Book(trees[1], "Re");
        trees[1]->Branch("thetaReLab", &thetaReLab);
        trees[1]->Branch("phiReLab", &phiReLab);
        rangeRe.Book(trees[1], "Re");

        reD.Book(trees[2], "ReD");
        trees[2]->Branch("thetaReDLab", &thetaReDLab);
        trees[2]->Branch("phiReDLab", &phiReDLab);
        rangeReD.Book(trees[2], "ReD");
        rangeB.Book(trees[2], "ReDB");
        rangeLab.Book(trees[2], "ReDLab", false);

        diff.Book(trees[3], "ReD");
        diffD.Book(trees[4], "ReD");
    }

    void Fill(int event, const CeAngles& truth, const Pick& pick, double apScale){
        const Angles& r = pick.recon;
        const Angles& d = pick.block;
        eventID = event;
        zdcKEAllD = pick.ZdcKEAllD;
        ce.Set(truth.theta, truth.phi, apScale);
        re.Set(r.LastTheta, r.LastPhi, apScale);
        reD.Set(d.LastTheta, d.LastPhi, apScale);
        phiReLab = Deg(r.LabPhi); thetaReLab = Deg(r.LabTheta);
        phiReDLab = Deg(d.LabPhi); thetaReDLab = Deg(d.LabTheta);
        rangeRe.Set(r.ThMin, r.ThMax, r.PhHalf, apScale);
        rangeReD.Set(d.ThMin, d.ThMax, d.PhHalf, apScale);
        rangeB.Set(d.ThBMin, d.ThBMax, d.PhBHalf, apScale);
        rangeLab.thetaMin = Deg(d.ThLMin); rangeLab.thetaMax = Deg(d.ThLMax); rangeLab.phiHalf = d.PhLHalf;
        diff.SetDifference(re, ce);
        diffD.SetDifference(reD, ce);
        for (TTree* tr : trees) tr->Fill();
    }
};

} // namespace apt

// CE angles per (event, track), last entry wins; one map per shard (event % nShards)
static std::vector<apt::CeMap> ReadCeAngles(ROOT::RDF::RNode df, unsigned nSlots, unsigned nShards, ROOT::TThreadExecutor& pool){
    const auto keepLast = [](apt::CeAngles& kept, const apt::CeAngles& row){if (row.entry >= kept.entry) kept = row;};
    std::vector<apt::CeMap> slotMaps(nSlots);
    df.ForeachSlot([&](unsigned slot,
    int eventID, int trackID, double LastPhiLab, double LastThetaLab, ULong64_t entry, double dx, double dy, double dz){
        // CE angles: lab proton angles relative to the TRUE neutron (rad, phi 0 to 2 pi)
        double LastTheta = 0, LastPhi = 0; CEAnglesNeu(LastThetaLab, LastPhiLab, dx, dy, dz, LastTheta, LastPhi);
        keepLast(slotMaps[slot][{eventID, trackID}], {entry, LastTheta, LastPhi});
    },{"fEvent", "TrackID", "LastPhiLab", "LastTheta", "entryNo", "CENDirX", "CENDirY", "CENDirZ"});

    std::vector<std::vector<std::vector<std::pair<apt::EventTrack, apt::CeAngles>>>> buckets(nSlots, std::vector<std::vector<std::pair<apt::EventTrack, apt::CeAngles>>>(nShards));
    pool.Foreach([&](unsigned slot){
        for (const auto &kv : slotMaps[slot]) buckets[slot][(unsigned)kv.first.first % nShards].emplace_back(kv.first, kv.second);
        slotMaps[slot].clear();
    }, ROOT::TSeqU(nSlots));
    std::vector<apt::CeMap> merged(nShards);
    pool.Foreach([&](unsigned shard){
        for (auto &slotBuckets : buckets) {
            for (const auto &kv : slotBuckets[shard]) keepLast(merged[shard][kv.first], kv.second);
            slotBuckets[shard].clear(); slotBuckets[shard].shrink_to_fit();
        }
    }, ROOT::TSeqU(nShards));
    return merged;
}

// CE pick per event: the recon track with most CE child hits, lowest trackNo on a tie
static std::map<int, apt::Pick> PickReconTracks(ROOT::RDF::RNode df, unsigned nSlots){
    const auto better = [](int nCE, int trackNo, const apt::Pick& cur){return nCE > cur.nCEUsed || (nCE == cur.nCEUsed && trackNo < cur.trackNo);};
    std::vector<std::map<int, apt::Pick>> slotPick(nSlots);
    df.ForeachSlot([&](unsigned slot,
    int eventID, double thetaRelN, double phiRelN, double thetaRelND, double phiRelND, double zdcKEAllD, double labPhi, double labTheta, double labPhiD, double labThetaD, double thMin, double thMax, double phHalf, double thMinD, double thMaxD, double phHalfD, double thBMinD, double thBMaxD, double phBHalfD, double thLMinD, double thLMaxD, double phLHalfD, int trackNo, int nCEUsed){
        auto it = slotPick[slot].find(eventID);
        if (it != slotPick[slot].end() && !better(nCEUsed, trackNo, it->second)) return;
        apt::Pick& p = it != slotPick[slot].end() ? it->second : slotPick[slot][eventID];
        p.nCEUsed = nCEUsed; p.trackNo = trackNo; p.ZdcKEAllD = zdcKEAllD;
        p.recon = {phiRelN, thetaRelN, labPhi, labTheta, thMin, thMax, phHalf};
        p.block = {phiRelND, thetaRelND, labPhiD, labThetaD, thMinD, thMaxD, phHalfD, thBMinD, thBMaxD, phBHalfD, thLMinD, thLMaxD, phLHalfD};
    },{"fEvent", "thetaRelN", "phiRelN", "thetaRelND", "phiRelND", KeVar("_DE"), "outPhi", "outTheta", "outDPhi", "outDTheta", "thetaRelNMin", "thetaRelNMax", "phiRelNHalf", "thetaRelNDMin", "thetaRelNDMax", "phiRelNDHalf", "thetaRelNDBMin", "thetaRelNDBMax", "phiRelNDBHalf", "thetaLabDBMin", "thetaLabDBMax", "phiLabDBHalf", "trackNo", "nCEUsed"});
    std::map<int, apt::Pick> pickOf;
    for (auto &m : slotPick){
        for (auto &[ev, p] : m){
            auto it = pickOf.find(ev);
            if (it == pickOf.end() || better(p.nCEUsed, p.trackNo, it->second)) pickOf[ev] = p;
        }
        m.clear();
    }
    return pickOf;
}

// TTree::Fill is not thread-safe: each chunk fills five own trees via TBufferMerger
// so their entries stay aligned; row order is arbitrary
static void WriteTrees(const std::vector<apt::CeMap>& ceShards, const std::map<int, apt::Pick>& pickOf, double apScale, unsigned nShards, ROOT::TThreadExecutor& pool){
    ROOT::TBufferMerger merger("cuts/cut_APandT.root", "RECREATE", 106); // zlib level 6 like the sim output (7run.cc)
    std::vector<const apt::CeMap::value_type*> ceTracks;
    for (const auto &shardMap : ceShards) for (const auto &kv : shardMap) ceTracks.push_back(&kv);
    const std::size_t nChunks = std::min<std::size_t>(ceTracks.size(), nShards * 4);
    pool.Foreach([&](unsigned chunk){
        auto outFile = merger.GetFile();
        apt::ChunkTrees out;
        for (std::size_t idx = chunk * ceTracks.size() / nChunks; idx < (chunk + 1) * ceTracks.size() / nChunks; idx++) {
            const int eventID = ceTracks[idx]->first.first;
            const auto pick = pickOf.find(eventID); // every CE track of the event gets the recon track picked for it
            if (pick == pickOf.end()) continue;
            out.Fill(eventID, ceTracks[idx]->second, pick->second, apScale);
        }
        outFile->Write();
    }, ROOT::TSeqU((unsigned)nChunks));
}

// Writes the detector-KE trees (_DE) of cut_APandT.root
static void CalcAPandTBoth(){
    const double apScale = ReadSettings().at("APScale"); // settings.csv from the sim
    ROOT::EnableImplicitMT(NThreads());

    // entryNo: true entry number (rdfentry_ is wrong under MT)
    ROOT::RDataFrame dfCEV0("ChargeExchange_values", "cuts/cut_CE.root");
    auto dfCEV = WithEntryNumber(dfCEV0, dfCEV0.GetNSlots());
    TTree* anglesRaw = OpenCut("cuts/cut_angles_all.root", kAngleTree); // AnglesRaw carries the event columns itself
    if (!anglesRaw){Error("CalcAPandT", "no AnglesRaw in cuts/cut_angles_all.root (run ReconAngleAll.cpp)"); return;}
    ROOT::RDataFrame dfAnglesAll(*anglesRaw);
    auto dfAngles = dfAnglesAll.Filter("isFromCE==1"); // recon tracks with a CE child hit (evClass 0 or 1)

    const unsigned nShards = std::max(1u, NThreads());
    ROOT::TThreadExecutor pool;
    const std::vector<apt::CeMap> ceShards = ReadCeAngles(dfCEV, dfCEV.GetNSlots(), nShards, pool);
    const std::map<int, apt::Pick> pickOf = PickReconTracks(dfAngles, dfAngles.GetNSlots());
    WriteTrees(ceShards, pickOf, apScale, nShards, pool);
}

// beam spread (settings.csv BeamMomentumSD) as relative errors on t and A_P
static void WriteBeamErrors(){
    printf("beam p = %.1f MeV/c, SD = %.1f MeV/c: sigma_t/t = %.3f %%, beam (A_max - A_min) / 2A = %.3f %% (also the relative beam error on P); model coefficients (A, k fit) (A_max - A_min) / 2A = %.3f %%\n", kBeamMomentum, kBeamMomentumSD, 100 * kBeamTFrac, 100 * kBeamAFrac, 100 * kModelAFrac);
    if (FILE* f = fopen("beam_errors.csv", "w")){
        fprintf(f, "BeamMomentum,BeamMomentumSD,sigma_t_over_t,sigma_A_over_A,sigma_A_over_A_model\n%.6f,%.6f,%.8g,%.8g,%.8g\n", kBeamMomentum, kBeamMomentumSD, kBeamTFrac, kBeamAFrac, kModelAFrac);
        fclose(f);
    }
}

// Writes beam_errors.csv and the _DE trees of cuts/cut_APandT.root
void CalcAPandT(){
    WriteBeamErrors();
    CalcAPandTBoth();
}
