#include "5generator.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"
#include "Randomize.hh"
#include <algorithm>
#include <cmath>
#include <mutex>
#include "G4RotationMatrix.hh"
#include "PrecessionTable.hh"
#include "PrecessionTable25.hh"

G4double MyPrimaryGenerator::PPValue = 0;
G4double MyPrimaryGenerator::PPSigma = 0;
G4double MyPrimaryGenerator::AnglePrecess = 0;
G4double MyPrimaryGenerator::PrecessDeg = 0;
G4double MyPrimaryGenerator::SolenoidDeg = 0;
G4ThreeVector MyPrimaryGenerator::IPAxis = G4ThreeVector(0,1,0);
namespace {
    //sums over every primary of every worker thread: n, momentum, momentum^2, KE, KE^2 (MeV/c, MeV)
    std::mutex beamMutex;
    G4double beamN = 0, beamP = 0, beamP2 = 0, beamKE = 0, beamKE2 = 0;
}

void MyPrimaryGenerator::GetBeamStats(G4double& meanMomentum, G4double& sdMomentum, G4double& meanKE, G4double& sdKE)
{
    std::lock_guard<std::mutex> lock(beamMutex);
    meanMomentum = beamN > 0 ? beamP/beamN : 0;
    meanKE = beamN > 0 ? beamKE/beamN : 0;
    sdMomentum = beamN > 0 ? std::sqrt(std::max(0.0, beamP2/beamN - meanMomentum*meanMomentum)) : 0;
    sdKE = beamN > 0 ? std::sqrt(std::max(0.0, beamKE2/beamN - meanKE*meanKE)) : 0;
}

MyPrimaryGenerator::MyPrimaryGenerator()
{
    fMessenger = new G4GenericMessenger(this, "/Polarization/", "Gun Properties");
    fMessenger->DeclareProperty("PolarizationIndex", PolarizationIndex, "Polarization Vector Index Number");
    fMessenger->DeclareMethod("PPValue", &MyPrimaryGenerator::SetPPValue, "Polarization fraction, -1.0 to 1.0");
    fMessenger->DeclareMethod("PPSigma", &MyPrimaryGenerator::SetPPSigma, "Gaussian sigma on polarization fraction, 0 or more; each event is clamped to -1.0 to 1.0");
    fMessenger->DeclareProperty("AnglePrecess", AnglePrecess, "1 = add the neutron-angle dependent precession table (d 50 GeV/u) on top of PrecessDeg, 2 = the 25 GeV/u table (PrecessionTable25.hh), 0 = off");
    fMessenger->DeclareProperty("PrecessDeg", PrecessDeg, "Spin rotation about +y from the dipoles and quads, degrees (IP to polarimeter)");
    fMessenger->DeclareProperty("SolenoidDeg", SolenoidDeg, "Spin rotation about +x from the detector solenoid, degrees, applied before PrecessDeg");
    fMessenger->DeclareProperty("IPAxis", IPAxis, "IP spin axis x y z for the PPValue branch, default 0 1 0");
    fMessenger->DeclareMethod("PrintPolarization", &MyPrimaryGenerator::PrintPolarization, "Printing Polarization from Polarization Index");
    fMessenger->DeclareMethod("PrintPPValue", &MyPrimaryGenerator::PrintPPValue, "Print PPValue and PPSigma");

    fRandMessenger = new G4GenericMessenger(this, "/randGun/", "random Gun Properties");
    fRandMessenger->DeclareProperty("randPAngle", randPAngle, "Is random angle on?");
    fRandMessenger->DeclareProperty("randPos", randPos, "Is random position on?");
    fRandMessenger->DeclareProperty("Energy", beamEnergy, "Neutron kinetic energy, GeV");
    fRandMessenger->DeclareProperty("EnergySD", EnergySD, "Gaussian sigma on the neutron kinetic energy, GeV (0 for none)");
    fRandMessenger->DeclareProperty("startZ", startZ, "Gun z position in metres (0 = default)");
    //number of particles per event (can do 1 run with bunch of events tho)
    fParticleGun = new G4ParticleGun(1);

    //type of particle
    G4ParticleTable *particleTable = G4ParticleTable::GetParticleTable();
    G4ParticleDefinition *particle = particleTable->FindParticle("neutron");
    fParticleGun->SetParticleDefinition(particle);
};

MyPrimaryGenerator::~MyPrimaryGenerator()
{
    delete fParticleGun;
    delete fMessenger;
    delete fRandMessenger;
};

void MyPrimaryGenerator::GeneratePrimaries(G4Event *anEvent)
{
    //put here if u want all runs to be the same, only ran with run starts
    G4ThreeVector polarization(0,0,0);

    G4double theta = 0;
    G4double phi = 0;
    G4double randX = 0;
    G4double randY = 0;
    G4double randZ = 0;

    if (randPAngle == 1){
    const G4double ax = G4RandGauss::shoot(0, 0.001), ay = G4RandGauss::shoot(0, 0.001); //beam divergence: gaussian, sigma 1 mrad in x and in y (rad)
    theta = std::atan(std::hypot(std::tan(ax), std::tan(ay)));
    phi = std::atan2(std::tan(ay), std::tan(ax));
    }

    G4ThreeVector mom(std::sin(theta)*std::cos(phi),
                std::sin(theta)*std::sin(phi),
                cos(theta));

    if (randPos == 1){
    randX = G4RandGauss::shoot(0, 0.011/2)*mm;
    randY = G4RandGauss::shoot(0, 0.006/2)*mm;
    randZ = G4RandGauss::shoot(0, 3.0/2)*cm;
    }

    G4ThreeVector pos(randX, randY, randZ + startZ*m);

    //kinetic energy from /randGun/Energy, smeared by a Gaussian of sigma /randGun/EnergySD (GeV), redrawn if it comes out not positive
    G4double kineticEnergy = beamEnergy*GeV;
    if (EnergySD > 0){
        do {kineticEnergy = G4RandGauss::shoot(beamEnergy, EnergySD)*GeV;} while (kineticEnergy <= 0);
    }
    //SetParticleMomentum prints a message on every call after the first, so the gun gets the kinetic energy, the momentum is for the beam stats.
    G4double mass = fParticleGun->GetParticleDefinition()->GetPDGMass();
    const G4double Momentum = std::sqrt(kineticEnergy*(kineticEnergy + 2*mass));
    fParticleGun->SetParticleEnergy(kineticEnergy);
    {
        std::lock_guard<std::mutex> lock(beamMutex);
        const G4double p = Momentum/MeV, ke = kineticEnergy/MeV;
        beamN++; beamP += p; beamP2 += p*p; beamKE += ke; beamKE2 += ke*ke;
    }

    fParticleGun->SetParticlePosition(pos);
    fParticleGun->SetParticleMomentumDirection(mom);

    //random isotropic spin for the unpolarized fraction, same draw as before
    if (PolarizationIndex > -1){
        polarization = polarizationTable.at(PolarizationIndex);
    } else if (PPOn){
        G4double PPNumber = PPValue;
        if (PPSigma > 0){
            PPNumber = std::clamp(G4RandGauss::shoot(PPValue, PPSigma), -1.0, 1.0);
        }
        if (G4UniformRand() < std::abs(PPNumber)){
            //polarized fraction: +-/IPAxis, the spin direction at the IP (default +-y)
            const G4ThreeVector axis = IPAxis.unit();
            polarization = PPNumber > 0 ? axis : -axis;
        }
        else{
            G4double RandomTheta = (G4UniformRand()*CLHEP::twopi - CLHEP::twopi/2);
            G4double RandomPhi = G4UniformRand()*CLHEP::twopi;
            polarization = G4ThreeVector(
            std::sin(RandomTheta)*std::cos(RandomPhi),
            std::sin(RandomTheta)*std::sin(RandomPhi),
            std::cos(RandomTheta));
        }
    }

    //spin precession from the IP to the polarimeter: detector solenoid (about x) first, then the dipoles and quads (about y). Both default to 0 degrees.
    G4RotationMatrix precession;
    precession.rotateX(SolenoidDeg*deg);
    precession.rotateY(PrecessDeg*deg);
    polarization = precession*polarization;
    if (AnglePrecess > 0 && mom.z() > 0){
        //bilinear interpolation of the angle dependent rotation, angles clamped to the table edge
        const bool t25 = AnglePrecess > 1.5; //AnglePrecess 2 = the 25 GeV/u table, 1 = the 50 GeV/u table (same grid size and step)
        const G4double fx = std::clamp((mom.x()/mom.z()/mrad + kPrecMax)/kPrecStep, 0.0, kPrecN - 1.0 - 1e-9);
        const G4double fy = std::clamp((mom.y()/mom.z()/mrad + kPrecMax)/kPrecStep, 0.0, kPrecN - 1.0 - 1e-9);
        const int ix = int(fx), iy = int(fy);
        const G4double ux = fx - ix, uy = fy - iy;
        G4double r[9];
        for (int k = 0; k < 9; k++){
            const double (*tb)[21][9] = t25 ? kPrecTab25 : kPrecTab;
            r[k] = (1-ux)*(1-uy)*tb[ix][iy][k] + ux*(1-uy)*tb[ix+1][iy][k] + (1-ux)*uy*tb[ix][iy+1][k] + ux*uy*tb[ix+1][iy+1][k];
        }
        const G4double length = polarization.mag();
        polarization = G4ThreeVector(r[0]*polarization.x() + r[1]*polarization.y() + r[2]*polarization.z(),
                                     r[3]*polarization.x() + r[4]*polarization.y() + r[5]*polarization.z(),
                                     r[6]*polarization.x() + r[7]*polarization.y() + r[8]*polarization.z());
        if (polarization.mag() > 0){polarization *= length/polarization.mag();} //interpolation shrinks the length slightly
    }

    fParticleGun->SetParticlePolarization(polarization);
    fParticleGun->GeneratePrimaryVertex(anEvent);
};

void MyPrimaryGenerator::PrintPolarization(){
    const G4ThreeVector& polarization = polarizationTable.at(PolarizationIndex);
    G4cout << "PolarizationIndex = " << PolarizationIndex
           << ", polarization = " << polarization
           << G4endl;
}

void MyPrimaryGenerator::SetPPValue(G4double value){
    if (value < -1.0 || value > 1.0){
        G4cerr << "PPValue " << value << " outside [-1, 1], ignored" << G4endl;
        return;
    }
    PPValue = value;
    PPOn = true;
}

void MyPrimaryGenerator::SetPPSigma(G4double sigma){
    if (sigma < 0){
        G4cerr << "PPSigma " << sigma << " is negative, ignored" << G4endl;
        return;
    }
    PPSigma = sigma;
}

void MyPrimaryGenerator::PrintPPValue(){
    G4cout << "PPValue = " << PPValue << ", PPSigma = " << PPSigma
           << ", on = " << PPOn << G4endl;
}