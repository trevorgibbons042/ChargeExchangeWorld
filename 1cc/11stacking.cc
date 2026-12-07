#include "11stacking.hh"

#include "G4Track.hh"
#include "G4ParticleDefinition.hh"
#include <cstdlib>

MyStackingAction::MyStackingAction()
{
    fMessenger = new G4GenericMessenger(this, "/stack/", "Stacking Properties");
    fMessenger->DeclareProperty("killExtras", killExtras, "Kill gamma, e+-, mu+-, neutrino secondaries");
    fMessenger->DeclareProperty("killRecoils", killRecoils, "Kill secondary neutrons and ions (the CE recoil neutron or the recoil nucleus, B11 B12 B13 on carbon), so one beam neutron shows only the CE proton, default false");
};

MyStackingAction::~MyStackingAction()
{
    delete fMessenger;
};

G4ClassificationOfNewTrack MyStackingAction::ClassifyNewTrack(const G4Track* track)
{
    if (killExtras && track->GetParentID() > 0){
        //kill gamma, e+-, mu+-, neutrinos; hadrons stay so pion-made p/n are kept
        G4int apdg = std::abs(track->GetParticleDefinition()->GetPDGEncoding());
        if (apdg == 22 || apdg == 11 || apdg == 13 || apdg == 12 || apdg == 14 || apdg == 16){return fKill;}
    }
    if (killRecoils && track->GetParentID() > 0){
        const G4int pdg = track->GetParticleDefinition()->GetPDGEncoding();
        if (pdg == 2112 || pdg > 1000000000){return fKill;} //neutron, or an ion (PDG 10LZZZAAAI)
    }
    return fUrgent;
};
