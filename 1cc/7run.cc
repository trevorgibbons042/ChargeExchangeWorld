#include "7run.hh"
#include "3physics.hh"
#include "G4ProcessTable.hh"
#include "G4HadronicProcess.hh"
#include "G4CrossSectionDataStore.hh"
#include "G4ChargeExchangeNP.hh"
#include "G4ChargeExchange.hh"
#include "2construction.hh"
#include "5generator.hh"
#include "9stepping.hh"
#include "6detector.hh"
#include "G4RunManager.hh"
#include "G4Neutron.hh"
#include "G4ProcessManager.hh"
#include <filesystem>
#include <fstream>
#include <sstream>

MyRunAction::MyRunAction()
{
    fMessenger = new G4GenericMessenger(this, "/output/", "Output file settings");
    fMessenger->DeclareProperty("folder", outputFolder, "Folder for ROOT output files");
    fMessenger->DeclareProperty("print", printStatus, "Print run status lines (opening/writing/closing/end of run)");

    fCEMessenger = new G4GenericMessenger(this, "/CE/", "Charge exchange settings");
    fCEMessenger->DeclareProperty("NPCrossSectionFactor", NPCrossSectionFactor, "Factor on the neutronChargeExNP cross section (1 = regular value)");

    //CREATING EMPTY TABLES
    G4AnalysisManager *man = G4AnalysisManager::Instance();
    //man->SetNtupleMerging(true);
    man->SetCompressionLevel(6); // ROOT default is 1; the ntuples are mostly repeated ints and doubles on a grid, which zlib shrinks well at a higher level

    //6detector.cc
    man->CreateNtuple("ParticleInfo", "Position when Entering/Leaving Volume");
    man->CreateNtupleIColumn("fEvent");
    man->CreateNtupleIColumn("TrackID");
    man->CreateNtupleIColumn("ParentID");
    man->CreateNtupleIColumn("pdg");
    man->CreateNtupleIColumn("boundaryType");
    man->CreateNtupleDColumn("fX");
    man->CreateNtupleDColumn("fY");
    man->CreateNtupleDColumn("fZ");
    man->CreateNtupleDColumn("fKEnergy");
    man->CreateNtupleDColumn("fDx");
    man->CreateNtupleDColumn("fDy");
    man->CreateNtupleDColumn("fDz");
    man->CreateNtupleDColumn("fDEnergy");
    man->FinishNtuple(0);

    //9stepping.cc
    man->CreateNtuple("ChargeExchange_values", "ChargeExchange values");
    man->CreateNtupleIColumn("fEvent");
    man->CreateNtupleIColumn("TrackID");
    man->CreateNtupleDColumn("didChargeExchange");
    man->CreateNtupleDColumn("fX");
    man->CreateNtupleDColumn("fY");
    man->CreateNtupleDColumn("fZ");
    man->CreateNtupleDColumn("LastPhi");
    man->CreateNtupleDColumn("LastTheta");
    man->CreateNtupleDColumn("LastMomentum");
    man->CreateNtupleDColumn("LastT");
    man->CreateNtupleDColumn("LastAP");
    man->CreateNtupleDColumn("LastPhiLab");
    man->CreateNtupleSColumn("CECreator"); // process that created the CE track ("primary" for the beam neutron)
    man->CreateNtupleDColumn("CEPolX"); // polarization of the CE track in the world frame, x and y
    man->CreateNtupleDColumn("CEPolY");
    man->CreateNtupleDColumn("CEVertexZ"); // z where the CE neutron was made (track->GetVertexPosition(), the gun position for the beam neutron)
    man->CreateNtupleDColumn("CENDirX"); // direction of the CE neutron going into the CE (pre-step momentum direction, world frame)
    man->CreateNtupleDColumn("CENDirY");
    man->CreateNtupleDColumn("CENDirZ");
    //earlier non-transport steps of the CE neutron (9stepping.cc): hadElastic count, count of all other steps, the largest single step deflection (deg), its z (mm) and its process (1 hadElastic, 2 neutronInelastic, 3 nCapture, 9 other, 0 no earlier step)
    man->CreateNtupleIColumn("CEHistNElastic");
    man->CreateNtupleIColumn("CEHistNOther");
    man->CreateNtupleDColumn("CEHistMaxDef");
    man->CreateNtupleDColumn("CEHistMaxDefZ");
    man->CreateNtupleIColumn("CEHistMaxProc");
    man->FinishNtuple(1);

    //8event.cc: one row per event with the particles that reached the ZDC (every particle, no reconstruction needed)
    man->CreateNtuple("EventSummary", "Per-event ZDC and tracker counts");
    man->CreateNtupleIColumn("fEvent");
    man->CreateNtupleIColumn("nZdcCharged");
    man->CreateNtupleIColumn("nTrackerHitsEv"); // every charged tracker entry of every particle in the event (6detector.hh)
    man->CreateNtupleIColumn("nTrackerTracksEv"); // charged tracks that hit at least kMinTrackerPlanesSaved tracker planes
    man->CreateNtupleDColumn("hitTrackerZ", hitZ); // z (mm) of the tracker of every charged tracker hit of the event, one entry per hit, no position
    man->CreateNtupleDColumn("hitTrackerKE", hitKE); // KE (MeV) of that hit, same order
    man->CreateNtupleDColumn("zdcKEAll"); // true KE sum at the ZDC entry (MeV) of every particle, charged and neutral (neutral = zdcKEAll - finalKE)
    man->FinishNtuple(2);

    //6detector.hh FlushParticleInfo: TrackerHitsAll, every charged track that entered at least one tracker plane (ParticleInfo keeps only tracks with 2+ planes or CE protons), its tracker entries only.
    //Same columns as ParticleInfo except fKEnergy and fDEnergy (tracker hits carry no KE, the macros take it from the ZDC rows); boundaryType is always 0.
    man->CreateNtuple("TrackerHitsAll", "Tracker entries of every charged track that hit a tracker");
    man->CreateNtupleIColumn("fEvent");
    man->CreateNtupleIColumn("TrackID");
    man->CreateNtupleIColumn("ParentID");
    man->CreateNtupleIColumn("pdg");
    man->CreateNtupleIColumn("boundaryType");
    man->CreateNtupleDColumn("fX");
    man->CreateNtupleDColumn("fY");
    man->CreateNtupleDColumn("fZ");
    man->CreateNtupleDColumn("fDx");
    man->CreateNtupleDColumn("fDy");
    man->CreateNtupleDColumn("fDz");
    man->FinishNtuple(3);

};

MyRunAction::~MyRunAction()
{delete fMessenger; delete fCEMessenger;};

void MyRunAction::BeginOfRunAction(const G4Run* run)
{
    G4AnalysisManager* man = G4AnalysisManager::Instance();
    man->Reset();

    //the CE NP cross section dataset is built per thread inside G4ChargeExchangePhysics, so set its factor here on every thread
    auto* ceProcess = dynamic_cast<G4HadronicProcess*>(G4ProcessTable::GetProcessTable()->FindProcess("neutronChargeExNP", "neutron"));
    if (ceProcess != nullptr){
        for (auto* dataSet : ceProcess->GetCrossSectionDataStore()->GetDataSetList()){
            if (auto* npXS = dynamic_cast<G4ChargeExchangeNP*>(dataSet)){npXS->SetCrossSectionFactor(NPCrossSectionFactor);}
        }
    }
    MyPhysicsList::ApplyAPScale();

    G4int runID = run->GetRunID();
    std::stringstream strRunID;
    strRunID << runID;

    std::string folder = "root/" + outputFolder;

    std::filesystem::create_directories(folder);
    std::string fileName = "root/" + outputFolder + "/output" + strRunID.str() + ".root";
    
    if (printStatus){G4cout << "Opening: " << fileName << G4endl;}
    man->OpenFile(fileName);
    if (printStatus){G4cout << "Past open: " << G4endl;}
};

void MyRunAction::EndOfRunAction(const G4Run* run)
{
    //settings the analysis macros read (5rootMacros/FitCore.h ReadSettings), written once from the master
    if (IsMaster()){
        std::vector<std::pair<std::string, double>> values = {
            {"APScale", MyPhysicsList::GetAPScale()}, {"NPCrossSectionFactor", NPCrossSectionFactor},
            {"TotalNeutrons", run->GetNumberOfEventToBeProcessed()},
            {"PPValue", MyPrimaryGenerator::GetPPValue()}, {"PPSigma", MyPrimaryGenerator::GetPPSigma()},
            {"AnglePrecess", MyPrimaryGenerator::GetAnglePrecess()}, {"PrecessDeg", MyPrimaryGenerator::GetPrecessDeg()}, {"SolenoidDeg", MyPrimaryGenerator::GetSolenoidDeg()},
            {"IPAxisX", MyPrimaryGenerator::GetIPAxis().x()}, {"IPAxisY", MyPrimaryGenerator::GetIPAxis().y()}, {"IPAxisZ", MyPrimaryGenerator::GetIPAxis().z()},
            {"resStochastic", MySteppingAction::GetResStochastic()}, {"resConstant", MySteppingAction::GetResConstant()}};
        auto* detector = static_cast<const MyDetectorConstruction*>(G4RunManager::GetRunManager()->GetUserDetectorConstruction());
        for (const auto& value : detector->GetSettings()){values.push_back(value);}
        //incident neutron momentum (MeV/c) and kinetic energy (MeV), mean and standard deviation over the primaries, the analysis macros take the beam from here (FitCore.h)
        G4double meanMomentum, sdMomentum, meanKE, sdKE;
        MyPrimaryGenerator::GetBeamStats(meanMomentum, sdMomentum, meanKE, sdKE);
        values.push_back({"BeamMomentum", meanMomentum}); values.push_back({"BeamMomentumSD", sdMomentum});
        values.push_back({"BeamKE", meanKE}); values.push_back({"BeamKESD", sdKE});
        values.push_back({"MinTrackerPlanesSaved", kMinTrackerPlanesSaved}); //ParticleInfo only holds tracks with this many tracker planes hit, or CE protons (6detector.hh)
        //the nophysics macros inactivate neutronInelastic with the rest of the hadronic physics
        auto* neutronInelastic = G4ProcessTable::GetProcessTable()->FindProcess("neutronInelastic", "neutron");
        values.push_back({"NoPhysics", neutronInelastic != nullptr && !G4Neutron::Neutron()->GetProcessManager()->GetProcessActivation(neutronInelastic)});

        //a name starting with # still has its built-in default value (keep in sync with the defaults in the classes above)
        const std::map<std::string, double> defaults = {
            {"APScale", 1}, {"NPCrossSectionFactor", 1}, {"PPValue", 0}, {"PPSigma", 0}, {"AnglePrecess", 0}, {"PrecessDeg", 0}, {"SolenoidDeg", 0}, {"IPAxisX", 0}, {"IPAxisY", 1}, {"IPAxisZ", 0}, {"resStochastic", 0.30}, {"resConstant", 0},
            {"nBlocks", 4}, {"nBlocksTracking", 2}, {"nCols_blocks", 11}, {"nRows_blocks", 11}, {"nCols_detector", 11}, {"nRows_detector", 11},
            {"dz", 0.025}, {"CarbonThickness", 0.2}, {"randPosDetector", -1}, {"randPosScaling", 1}, {"trackerEfficiency", 0.95}, {"frontTrackers", 0}, {"NoPhysics", 0}};

        std::string names, row;
        for (const auto& [name, value] : values){
            auto defaultValue = defaults.find(name);
            names += (names.empty() ? "" : ",") + std::string(defaultValue != defaults.end() && defaultValue->second == value ? "#" : "") + name;
            row += (row.empty() ? "" : ",") + std::to_string(value);
        }
        std::filesystem::create_directories("root/" + outputFolder);
        std::ofstream("root/" + outputFolder + "/settings.csv") << names << "\n" << row << "\n";
    }

    ////Writes into root file
    G4AnalysisManager *man = G4AnalysisManager::Instance();
    if (printStatus){G4cout << "writing: " << G4endl;}
    man->Write();

    if (printStatus){G4cout << "closing: " << G4endl;}
    man->CloseFile();

    if (printStatus){G4cout << "End of Run" << G4endl<< G4endl<< G4endl<< G4endl<< G4endl<< G4endl;}
};

