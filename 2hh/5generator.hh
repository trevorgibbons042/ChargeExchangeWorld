#ifndef GENERATOR_HH
#define GENERATOR_HH

#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4ParticleGun.hh"
#include "G4SystemOfUnits.hh"

#include "G4ParticleTable.hh"
#include "G4GenericMessenger.hh"

class MyPrimaryGenerator : public G4VUserPrimaryGeneratorAction
{
public:
    MyPrimaryGenerator();
    ~MyPrimaryGenerator();
    virtual void GeneratePrimaries(G4Event*);
    void PrintPolarization();
    void PrintPPValue();
    void SetPPValue(G4double value);
    void SetPPSigma(G4double sigma);
    static G4double GetPPValue() {return PPValue;}
    static G4double GetPPSigma() {return PPSigma;}
    static G4double GetAnglePrecess() {return AnglePrecess;}
    static G4double GetPrecessDeg() {return PrecessDeg;}
    static G4double GetSolenoidDeg() {return SolenoidDeg;}
    static G4ThreeVector GetIPAxis() {return IPAxis;}
    //mean and standard deviation of the incident neutron momentum (MeV/c) and kinetic energy (MeV) over every primary of every worker thread, for settings.csv
    static void GetBeamStats(G4double& meanMomentum, G4double& sdMomentum, G4double& meanKE, G4double& sdKE);

private:
    G4ParticleGun *fParticleGun;
    G4GenericMessenger* fMessenger;
    G4GenericMessenger* fRandMessenger;
    std::vector<G4ThreeVector>  polarizationTable = {
    G4ThreeVector(0,1,0),
    G4ThreeVector(0,-1,0),
    G4ThreeVector(1,0,0),
    G4ThreeVector(-1,0,0),
    G4ThreeVector(0,0,1),
    G4ThreeVector(0,0,-1),

    G4ThreeVector(0.540302305868,0.841470984808,0),
    G4ThreeVector(-0.999135150273,0.0415806624333,0),
    G4ThreeVector(-0.818277111064,-0.574823946533,0),
    G4ThreeVector(-0.772764487556,0.634692875943,0),

    G4ThreeVector(0.2675,0.152,0.95149),

    G4ThreeVector(-0.49672,0.2675,0.82566),
    G4ThreeVector(0.60643,-0.58337,0.5403),
    G4ThreeVector(0.68033,0.5403,-0.49521),

    G4ThreeVector(0.53512,-0.41615,-0.73516),
    G4ThreeVector(-0.72017,0.62201,-0.30733),
    G4ThreeVector(-0.13274,-0.83094,0.5403),

    G4ThreeVector(-0.08132,-0.50905,-0.85689)};

    G4int PolarizationIndex = -1;
    G4bool PPOn = false;
    static G4double PPValue; //static so the master can write it to settings.csv
    static G4double PPSigma;
    //spin precession IP to polarimeter in degrees, static so the master can write them to settings.csv
    static G4double AnglePrecess; //1 = also rotate by the neutron-angle dependent table (PrecessionTable.hh), 0 = central rotation only
    static G4double PrecessDeg;   //about +y, dipoles and quads
    static G4double SolenoidDeg;  //about +x, detector solenoid, applied first
    static G4ThreeVector IPAxis; //IP spin axis of the polarized fraction, default +y
    G4int randPos = 1; //default on, /randGun/randPos -1 turns it off
    G4int randPAngle = 1; //default on, /randGun/randPAngle -1 turns it off
    G4double beamEnergy = 24.078084; //neutron kinetic energy in GeV, default is the old 25 GeV/c beam
    G4double EnergySD = 0;           //Gaussian sigma on the kinetic energy in GeV, 0 for none
    G4double startZ = 0;             //gun z offset in metres, /randGun/startZ (0 = the gun sits at z = 0)
};

#endif