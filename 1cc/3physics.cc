#include "3physics.hh"
#include "G4ChargeExchangePhysics.hh"

#include "G4LeptonConstructor.hh"
#include "G4MesonConstructor.hh"
#include "G4BaryonConstructor.hh"
#include "G4ShortLivedConstructor.hh"
#include "G4IonConstructor.hh"
#include "G4BosonConstructor.hh"

#include "G4HadronElasticPhysics.hh"
#include "G4HadronicParameters.hh"
#include "G4ChipsElasticModel.hh"

#include "G4ChargeExchangeNP.hh"
#include "G4ChargeExchange.hh"
#include "G4DiffractiveExcitation.hh"
#include "G4ProcessTable.hh"
#include "G4HadronicProcess.hh"

MyPhysicsList::MyPhysicsList()
{
    fCEMessenger = new G4GenericMessenger(this, "/CE/", "Charge exchange settings");
    fCEMessenger->DeclareProperty("APScale", APScale, "Factor on the analyzing power, AP is clamped to -1.0 at the low end (1 = regular value)");
    fCEMessenger->DeclareProperty("hydrogenOnly", hydrogenOnly, "true lets only hydrogen targets charge exchange, none on carbon (display only)");
    fCEMessenger->DeclareProperty("fixedTheta", fixedTheta, "CM scattering angle in rad given to every charge exchange event, only phi is sampled (0 = off, display only)");
    fCEMessenger->DeclareProperty("thetaScale", thetaScale, "Factor on 1 - cos(theta) of the charge exchange scattering, so theta grows by about its square root at small angles (1 = regular value, display only)");
    fCEMessenger->DeclareProperty("noFTFNeutronCE", noFTFNeutronCE, "true turns off the quark exchange (charge exchange) of neutrons inside the FTF model, your own neutronChargeExNP stays on");

    fCEMessenger->DeclareProperty("otherPhysics", otherPhysics, "true keeps the electromagnetic, hadronic and decay physics on, default false leaves only neutronChargeExNP");

    // only use physics u need, otherwise too laggy
    RegisterPhysics (new G4EmStandardPhysics());
    RegisterPhysics (new G4EmExtraPhysics());
    RegisterPhysics (new G4DecayPhysics());
    RegisterPhysics (new G4IonPhysics());
    RegisterPhysics (new G4StoppingPhysics());
    RegisterPhysics (new G4NeutronTrackingCut());
    RegisterPhysics (new G4HadronPhysicsFTFP_BERT_ATL());
    RegisterPhysics (new G4HadronElasticPhysics());

    auto* ChargeExchangePhysics = new G4ChargeExchangePhysics();
    //ChargeExchangePhysics->SetCrossSectionFactor(3e20);

    RegisterPhysics (ChargeExchangePhysics);
};

MyPhysicsList::~MyPhysicsList()
{delete fCEMessenger;};

G4double MyPhysicsList::APScale = 1.0;
G4double MyPhysicsList::thetaScale = 1.0;
G4double MyPhysicsList::fixedTheta = 0.0;
G4bool MyPhysicsList::hydrogenOnly = false;
G4bool MyPhysicsList::noFTFNeutronCE = false;
G4bool MyPhysicsList::otherPhysics = false;

//the NP models are per thread and built at /run/initialize, before the macro sets /CE/APScale, so this runs every run
//also pushes /CE/noFTFNeutronCE into the FTF model (one flag shared by all threads)
void MyPhysicsList::ApplyAPScale()
{
    G4DiffractiveExcitation::SetNoNeutronCE(noFTFNeutronCE);
    //default is charge exchange only, same as the old noPhys macros (/process/inactivate EM, Hadronic, Decay, then activate neutronChargeExNP)
    if (!otherPhysics){
        auto* table = G4ProcessTable::GetProcessTable();
        table->SetProcessActivation(fElectromagnetic, false);
        table->SetProcessActivation(fHadronic, false);
        table->SetProcessActivation(fDecay, false);
        table->SetProcessActivation("neutronChargeExNP", "neutron", true);    }
    auto* ceProcess = dynamic_cast<G4HadronicProcess*>(G4ProcessTable::GetProcessTable()->FindProcess("neutronChargeExNP", "neutron"));
    if (ceProcess != nullptr){
        for (auto* model : ceProcess->GetHadronicInteractionList()){
            if (auto* ceModel = dynamic_cast<G4ChargeExchange*>(model)){ceModel->SetAPScale(APScale); ceModel->SetScalingFactor(thetaScale/CLHEP::GeV); ceModel->SetFixedTheta(fixedTheta); ceModel->SetHydrogenOnly(hydrogenOnly);} //SetScalingFactor multiplies by GeV, so this stores thetaScale
        }
    }
};

/*
void MyPhysicsList::ConstructParticle(){
    G4BosonConstructor bosons;
    bosons.ConstructParticle();
    
    G4LeptonConstructor leptons;
    leptons.ConstructParticle();

    G4MesonConstructor mesons;
    mesons.ConstructParticle();

    G4BaryonConstructor baryons;
    baryons.ConstructParticle();

    G4ShortLivedConstructor shortLived;
    shortLived.ConstructParticle();

    G4IonConstructor ions;
    ions.ConstructParticle();
}
*/