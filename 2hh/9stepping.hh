#ifndef STEPPING_HH
#define STEPPING_HH

#include "G4UserSteppingAction.hh"
#include "G4Step.hh"
#include "G4GenericMessenger.hh"

#include <map>
#include <string>

#include "2construction.hh"
#include "8event.hh"

//root stuff
//#include "g4root.hh"
#include "G4AnalysisManager.hh"
#include "G4VNtupleManager.hh"

class MySteppingAction : public G4UserSteppingAction
{
public:
    MySteppingAction(MyEventAction* eventAction);
    ~MySteppingAction();

    virtual void UserSteppingAction(const G4Step*);
    static G4double GetResStochastic() {return fResStochastic;}
    static G4double GetResConstant() {return fResConstant;}

private:
    MyEventAction *fEventAction;

    //ZDC energy resolution: sigma/E = sqrt((a/sqrt(E[GeV]))^2 + b^2)
    G4GenericMessenger *fMessenger;
    static G4double fResStochastic; //static so the master can write them to settings.csv
    static G4double fResConstant;

    //earlier non-transport steps of a neutron (trackID of the current event -> tally), written to the CEHist* columns when that neutron does the CE.
    //Numbers and no string: ROOT sizes a string leaf from the first entry of a file, so a longer history is cut when RDataFrame reads it back
    struct NeutronHist {
        G4int nElastic = 0, nOther = 0; //hadElastic steps, every other non-transport step
        G4double maxDef = 0., maxDefZ = 0.; //largest single step deflection (deg) and the z (mm) of that step
        G4int maxProc = 0; //process of that step: 1 hadElastic, 2 neutronInelastic, 3 nCapture, 9 other
    };
    std::map<G4int, NeutronHist> fNeutronHistory;
    G4int fHistEvent = -1; //event the map belongs to, a new event clears it
};

#endif