#include "9stepping.hh"
#include "G4VVisManager.hh"
#include "G4Text.hh"
#include "G4Colour.hh"
#include "G4VisAttributes.hh"
#include "G4StepStatus.hh"

#include <cmath>
#include <cstdio>
#include "G4ChargeExchange.hh"
#include "G4HadronicProcess.hh"
#include "G4ChargeExchangeNP.hh"

G4double MySteppingAction::fResStochastic = 0.30;
G4double MySteppingAction::fResConstant = 0.0;

MySteppingAction::MySteppingAction(MyEventAction *eventAction)
{
    fEventAction = eventAction;

    fMessenger = new G4GenericMessenger(this, "/zdc/", "ZDC energy resolution");
    fMessenger->DeclareProperty("resStochastic", fResStochastic, "Stochastic term a in a/sqrt(E[GeV])");
    fMessenger->DeclareProperty("resConstant", fResConstant, "Constant term b");
};

MySteppingAction::~MySteppingAction(){
    delete fMessenger;
};

void MySteppingAction::UserSteppingAction(const G4Step *step){
    G4Track* track = step->GetTrack();
    G4int id = track->GetTrackID();
    G4int ParentID = track->GetParentID();
    G4double pdg = track->GetParticleDefinition()->GetPDGEncoding();

    auto* post = step->GetPostStepPoint();

    //tracker cell entry: the step ends on the cell boundary but starts in the world, so the SD never sees it.
    //checking pre-in-world also skips cell-to-cell crossings inside the tracker
    if (post->GetStepStatus() == fGeomBoundary && track->GetParticleDefinition()->GetPDGCharge() != 0.){
        const G4VPhysicalVolume* postVolume = post->GetPhysicalVolume();
        const G4VPhysicalVolume* preVolume = step->GetPreStepPoint()->GetPhysicalVolume();
        const G4LogicalVolume* trackLV = static_cast<const MyDetectorConstruction*>(
            G4RunManager::GetRunManager()->GetUserDetectorConstruction())->GetTrackVolume();

        if (postVolume && postVolume->GetLogicalVolume() == trackLV &&
            preVolume && preVolume->GetLogicalVolume() != trackLV){
            G4ThreeVector detectorCenter = post->GetTouchable()->GetTranslation(); //global center, cells sit inside a slab
            //only entries through the front face (z below the slab centre), a track coming in through the back face is not a track going in +z
            if (post->GetPosition().z() <= detectorCenter.z()){
                FillParticleInfo(track, 0, post->GetPosition(), post->GetKineticEnergy(), detectorCenter, post->GetKineticEnergy());
            }
        }
    }

    //cheap process-type check first, dynamic_cast only for hadronic steps
    const G4VProcess* definedProcess = post->GetProcessDefinedStep();
    const G4HadronicProcess* process = nullptr;
    if (definedProcess != nullptr && definedProcess->GetProcessType() == fHadronic){
        process = dynamic_cast<const G4HadronicProcess*>(definedProcess);
    }

    const bool isCE = process != nullptr && process->GetProcessName() == "neutronChargeExNP";

    //neutron history: every non-transport step of every neutron, kept until the neutron does the CE (then the tally goes into the CEHist* columns) or the event ends
    if (pdg == 2112){
        const G4int histEvt = G4RunManager::GetRunManager()->GetCurrentEvent()->GetEventID();
        if (histEvt != fHistEvent){
            fNeutronHistory.clear();
            fHistEvent = histEvt;
        }
        if (!isCE && definedProcess != nullptr){
            const G4String& procName = definedProcess->GetProcessName();
            if (procName != "Transportation" && procName != "CoupledTransportation"){
                NeutronHist& nh = fNeutronHistory[id];
                const G4double def = step->GetPreStepPoint()->GetMomentumDirection().angle(post->GetMomentumDirection())/deg;
                if (procName == "hadElastic") nh.nElastic++; else nh.nOther++;
                if (def >= nh.maxDef){ //>= so an inelastic step (the neutron is killed, def 0) still sets the process when nothing else did
                    nh.maxDef = def; nh.maxDefZ = post->GetPosition().z()/mm;
                    nh.maxProc = procName == "hadElastic" ? 1 : procName == "neutronInelastic" ? 2 : procName == "nCapture" ? 3 : 9;
                }
            }
        }
    }

    if (isCE){
        G4AnalysisManager *man = G4AnalysisManager::Instance();
        G4int evt = G4RunManager::GetRunManager()->GetCurrentEvent()->GetEventID();

        const G4ChargeExchange* modelNP = 
        dynamic_cast<const G4ChargeExchange*>
        (process->GetHadronicInteraction());

        
        if (modelNP != nullptr){
            G4ThreeVector reactionPosition = step->GetPostStepPoint()->GetPosition();

            const auto* secondaries = step->GetSecondaryInCurrentStep();
            G4double thetaCE = NAN, phiLabCE = NAN;

            for (const auto* secondary : *secondaries) {
                if (secondary->GetDefinition()->GetPDGEncoding() != 2212) {continue;}
                thetaCE =(secondary->GetMomentum()).theta();
                phiLabCE = (secondary->GetMomentum()).phi(); //lab phi of the same proton, LastPhi is the model's phi before the boost to lab
            }

            man->FillNtupleIColumn(1, 0, evt);
            man->FillNtupleIColumn(1, 1, id);
            man->FillNtupleDColumn(1, 2, 1);
            man->FillNtupleDColumn(1, 3, reactionPosition.getX());
            man->FillNtupleDColumn(1, 4, reactionPosition.getY());
            man->FillNtupleDColumn(1, 5, reactionPosition.getZ());
            man->FillNtupleDColumn(1, 6, modelNP->GetLastphinew());
            man->FillNtupleDColumn(1, 7, thetaCE);
            man->FillNtupleDColumn(1, 8, modelNP->GetLastmomentum());
            man->FillNtupleDColumn(1, 9, modelNP->GetLastT());
            man->FillNtupleDColumn(1, 10, modelNP->GetLastAP());
            man->FillNtupleDColumn(1, 11, phiLabCE);
            const auto* ceCreator = track->GetCreatorProcess();
            man->FillNtupleSColumn(1, 12, ceCreator ? ceCreator->GetProcessName() : "primary");
            const G4ThreeVector cePol = track->GetPolarization();
            man->FillNtupleDColumn(1, 13, cePol.x());
            man->FillNtupleDColumn(1, 14, cePol.y());
            man->FillNtupleDColumn(1, 15, track->GetVertexPosition().z());
            const G4ThreeVector ceNDir = step->GetPreStepPoint()->GetMomentumDirection();
            man->FillNtupleDColumn(1, 16, ceNDir.x());
            man->FillNtupleDColumn(1, 17, ceNDir.y());
            man->FillNtupleDColumn(1, 18, ceNDir.z());
            auto hist = fNeutronHistory.find(id);
            const NeutronHist nh = hist != fNeutronHistory.end() ? hist->second : NeutronHist();
            man->FillNtupleIColumn(1, 19, nh.nElastic);
            man->FillNtupleIColumn(1, 20, nh.nOther);
            man->FillNtupleDColumn(1, 21, nh.maxDef);
            man->FillNtupleDColumn(1, 22, nh.maxDefZ);
            man->FillNtupleIColumn(1, 23, nh.maxProc);
            if (hist != fNeutronHistory.end()) fNeutronHistory.erase(hist);
            man->AddNtupleRow(1);
        }
    }

    //ZDC entry: every particle is killed here, neutral ones too. A neutron that kept going could charge exchange inside the ZDC silicon,
    //and the CE proton born there crosses cell boundaries and would be recorded as a hit. Neutral KE goes to EventSummary only; ParticleInfo rows are charged only.
    auto* postVol = post->GetPhysicalVolume();
    if (post->GetStepStatus() == fGeomBoundary && postVol && static_cast<const MyDetectorConstruction*>(
            G4RunManager::GetRunManager()->GetUserDetectorConstruction())->IsZdcVolume(postVol->GetLogicalVolume())){ // by pointer, not by name
        fEventAction->AddZdcParticle(track->GetParticleDefinition()->GetPDGCharge() != 0., post->GetKineticEnergy()); //EventSummary: every particle, charged or not
        if (track->GetParticleDefinition()->GetPDGCharge() != 0.){
            G4ThreeVector Pos = post->GetPosition();
            G4double KE       = post->GetKineticEnergy();
            G4ThreeVector detectorCenter = post->GetTouchable()->GetTranslation(); //global center, cells sit inside a slab

            G4double relRes = std::sqrt(fResStochastic*fResStochastic/(KE/GeV) + fResConstant*fResConstant);
            FillParticleInfo(track, 2, Pos, KE, detectorCenter, std::max(0., G4RandGauss::shoot(KE, KE*relRes)));
        }

        track->SetTrackStatus(fStopAndKill);
    }

    //labeling
    /*
        G4String label = "T" + std::to_string(id) + " " + track->GetParticleDefinition()->GetParticleName();
        G4ThreeVector vertex = track->GetVertexPosition();
        G4ThreeVector dir = track->GetMomentumDirection();
        G4ThreeVector labelPosition;
        
        if(track->GetParentID() == 0){labelPosition = vertex + dir * -0.2*m;}
        else if(id == 2){labelPosition = vertex + dir * 0.5*m;}
        else{labelPosition = vertex + dir * 0.5*m;}

        G4Text text(label, labelPosition);
        text.SetScreenSize(14);

        G4double charge = track->GetParticleDefinition()->GetPDGCharge();
        
        if (charge > 0.0) {
            G4VisAttributes att(G4Colour(0.0, 0.0, 1.0));
            text.SetVisAttributes(att);}
        else if (charge < 0.0) {
            G4VisAttributes att(G4Colour(1.0, 0.0, 0.0));
            text.SetVisAttributes(att);}
        else{
            G4VisAttributes att(G4Colour(0.0, 1.0, 0.0));
            text.SetVisAttributes(att);}
        
        if (vis && charge > 0.0) {vis->Draw(text);}
        */
};
