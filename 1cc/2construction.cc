#include "2construction.hh"
#include "Randomize.hh"
#include "G4SDManager.hh"

MyDetectorConstruction::MyDetectorConstruction()
{
    ////Messengar. allows us to make customized gui commands (like change number of rows on detector)    
    fMessenger = new G4GenericMessenger(this, "/detector/", "Detector Construction");
    fMessenger->DeclareProperty("nBlocks", nBlocks, "Number of Blocks");
    fMessenger->DeclareProperty("nBlocksTracking", nBlocksTracking, "Number of Tracking Blocks");
    fMessenger->DeclareProperty("nAdditionalTrackers", nAdditionalTrackers, "Extra trackers placed evenly between each pair of trackers face to face (the tracker behind a block and the next tracker in front of the next block or the ZDC), 0 = none");
    fMessenger->DeclareProperty("simpleWorld", simpleWorld, "true builds only a 1 m cube world with one CH2 slab (1 m x 1 m x CarbonThickness) at the centre, no trackers, no ZDC");
    fMessenger->DeclareProperty("patchCells", patchCells, "Display only, build just the N x N detector cells at the lower left corner (0 = all cells)");

    fMessenger->DeclareProperty("nCols_blocks", nCols, "Number of columns for tracking");
    fMessenger->DeclareProperty("nRows_blocks", nRows, "Number of rows for tracking");
    fMessenger->DeclareProperty("nCols_detector", nCols_detector, "Number of columns for detector");
    fMessenger->DeclareProperty("nRows_detector", nRows_detector, "Number of rows for detector");

    fMessenger->DeclareProperty("dz", dz, "Distance between trackers and blocks (in meters)");
    fMessenger->DeclareProperty("CarbonThickness", CarbonThickness, "Thickness of carbons (Meters)");
    fMessenger->DeclareProperty("TotalCarbonThickness", TotalCarbonThickness, "Total carbon of all blocks, split evenly (Meters, 0 = use CarbonThickness per block)");
    fMessenger->DeclareProperty("firstBlockZ", firstBlockZ, "Distance from the start of the block region to the front face of the first block (Meters); the other blocks are spread evenly from there to the ZDC face");
    fMessenger->DeclareProperty("zdcFrontZ", zdcFrontZ, "Distance from the gun (z = 0) to the front face of the ZDC (Meters)");
    fMessenger->DeclareProperty("blockRegion", blockRegion, "Length in front of the ZDC face that holds the blocks and trackers (Meters), the rest is empty drift");

    fMessenger->DeclareProperty("trackerEfficiency", gTrackerEfficiency, "Chance a tracker plane measures a charged particle entering it (1 = always, the default is 0.95)");
    fMessenger->DeclareProperty("randPosDetector", randPosDetector, "Is detector in random position?");
    fMessenger->DeclareProperty("randPosScaling", randPosScaling, "randPos Scaling Factor");

    //default values
    nBlocks = 6; //default 6 blocks sharing TotalCarbonThickness, /detector/nBlocks 0 leaves only the ZDC
    nBlocksTracking = 2;
    nAdditionalTrackers = 3;
    nCols = 11;
    nRows = 11;
    nCols_detector= 5;
    nRows_detector = 5;
    dz = 0.025;
    CarbonThickness = 0.2;
    TotalCarbonThickness = 0.4;
    firstBlockZ = 0.1;
    zdcFrontZ = 37.0;
    blockRegion = 7.7;


    DefineMaterial();
}

MyDetectorConstruction::~MyDetectorConstruction()
{
    delete fMessenger;
}

void MyDetectorConstruction::DefineMaterial(){
    //sets up material manager
    nist = G4NistManager::Instance();

    worldMat = nist->FindOrBuildMaterial("G4_Galactic");
    CMat = nist->FindOrBuildMaterial("G4_POLYETHYLENE"); //CH2 blocks, 0.94 g/cm3
    DMat = nist->FindOrBuildMaterial("G4_Si");
}

G4VPhysicalVolume *MyDetectorConstruction::Construct() //defines volume and material
{
    //resets geometry
    G4GeometryManager::GetInstance()->OpenGeometry();
    G4PhysicalVolumeStore::GetInstance()->Clean();
    G4LogicalVolumeStore::GetInstance()->Clean();
    G4SolidStore::GetInstance()->Clean();
    G4GeometryManager::GetInstance()->CloseGeometry();

    //simple test world: 1 m cube of vacuum with one CH2 slab (1 m x 1 m x CarbonThickness) at the centre, nothing sensitive
    if (simpleWorld){
        logicTrack = nullptr; logicDetector = nullptr; logicDetectorSlab = nullptr;
        solidWorld = new G4Box("solidWorld", 0.5*m, 0.5*m, 0.5*m);
        logicWorld = new G4LogicalVolume(solidWorld, worldMat, "logicWorld");
        physWorld = new G4PVPlacement(0, G4ThreeVector(), logicWorld, "physWorld", 0, false, 0, false);
        solidMat = new G4Box("solidMat", 0.25*m, 0.25*m, (CarbonThickness*m)/2); //0.5 m x 0.5 m face
        logicMat = new G4LogicalVolume(solidMat, CMat, "logicMat");
        physMat = new G4PVPlacement(nullptr, G4ThreeVector(0, 0, 0.1*m), logicMat, "physMat", logicWorld, false, 0, false); //centre shifted 0.1 m downstream
        return physWorld;
    }

    //world volume calculations, all values are half of width
    G4double xWorld = 0.5*m;
    G4double yWorld = 0.5*m;
    G4double detectorZ = 0.6*m;
    G4double zWorld = zdcFrontZ*m + detectorZ + 0.5*m; //centred on the gun at z = 0, holds the drift, the blocks and the ZDC
    solidWorld = new G4Box("solidWorld", xWorld, yWorld, zWorld);
    logicWorld = new G4LogicalVolume(solidWorld, worldMat, "logicWorld");
    physWorld = new G4PVPlacement(0, G4ThreeVector(0. ,0. ,0. ), logicWorld, "physWorld", 0, false, 0, false); 

    //material
    //ZDC: 0.6 m deep, its front face at z = zdcFrontZ (37 m by default), the end of the block region (stackSpread = 3 in settings.csv)
    G4ThreeVector detectorPos = G4ThreeVector(0,0, zdcFrontZ*m + detectorZ/2.0);
    G4double detectorX = 0.4*m;
    G4double detectorY = 0.4*m;

    if (TotalCarbonThickness > 0 && nBlocks > 0) CarbonThickness = TotalCarbonThickness / nBlocks; //per block, written to settings.csv as CarbonThickness
    solidMat = new G4Box("solidMat", 0.5 * m,0.5 * m, (CarbonThickness * m)/2);
    logicMat = new G4LogicalVolume(solidMat, CMat, "logicMat");

    G4double totalX = 0.4 * m;
    G4double totalY = 0.4 * m;
    G4double cellX = totalX / nCols;
    G4double cellY = totalY / nRows;
    G4double detectorThickness = 500 * um;

    //each grid of cells is one parameterised volume inside a slab, so a plane costs one volume, not nCols*nRows
    solidTrack = new G4Box("solidTrack",cellX / 2.0,cellY / 2.0,detectorThickness / 2.0);
    logicTrack = new G4LogicalVolume(solidTrack, DMat, "logicTrack");

    G4Box *solidTrackSlab = new G4Box("solidTrackSlab", totalX / 2.0, totalY / 2.0, detectorThickness / 2.0);
    G4LogicalVolume *logicTrackSlab = new G4LogicalVolume(solidTrackSlab, DMat, "logicTrackSlab");
    physTrack = new G4PVParameterised("physTrack", logicTrack, logicTrackSlab, kUndefined, nRows * nCols,
                    new GridParameterisation(nCols, cellX, cellY, totalX, totalY));

    //the block region is the last blockRegion in front of the ZDC face (the gun is at z = 0, the drift before the region is empty). The front face of the first block sits
    //firstBlockZ into the region, whatever nBlocks is; the front faces of the other blocks are spread evenly from there
    //to the ZDC front face (spacing = (ZDC face - first face) / nBlocks). Every block has a tracker dz behind it
    //and, except the first, one dz in front of it; one more tracker sits dz in front of the ZDC. dz is the gap between the edge of the block and the edge of the
    //tracker (the ZDC face and the tracker for the last one). nBlocksTracking is not used by this layout.
    G4double zdcFront = detectorPos.z() - detectorZ / 2.0;
    G4double firstFace = zdcFront - blockRegion * m + firstBlockZ * m;
    G4double spacing = nBlocks > 0 ? (zdcFront - firstFace) / nBlocks : 0.0;
    G4double trackerOffset = (CarbonThickness * m) / 2.0 + dz * m + detectorThickness / 2.0; //block centre to tracker centre
    G4int trackerIndex = 0;
    auto placeTracker = [&](G4double zTracker) {
        new G4PVPlacement(nullptr, G4ThreeVector(0, 0, zTracker), logicTrackSlab, "physTrackSlab",
                    logicWorld, false, trackerIndex, false);
        trackerIndex++;
    };

    for (G4int i = 0; i < nBlocks; i++) {
        G4double zCarbon = firstFace + i * spacing + (CarbonThickness * m) / 2.0; //front face + half the block
        physMat = new G4PVPlacement(nullptr,
            G4ThreeVector(0, 0, zCarbon), logicMat, "physMat",
            logicWorld,false,i,false);

        if (i > 0) placeTracker(zCarbon - trackerOffset);
        placeTracker(zCarbon + trackerOffset);

        //nAdditionalTrackers extra planes, evenly spaced between the tracker behind this block and the next tracker (in front of the next block, or in front of the ZDC)
        G4double zFrom = zCarbon + trackerOffset;
        G4double zTo = (i + 1 < nBlocks) ? firstFace + (i + 1) * spacing + (CarbonThickness * m) / 2.0 - trackerOffset
                                         : zdcFront - dz * m - detectorThickness / 2.0;
        for (G4int k = 1; k <= nAdditionalTrackers; k++) placeTracker(zFrom + (zTo - zFrom) * k / (nAdditionalTrackers + 1));
    }
    if (nBlocks > 0) placeTracker(zdcFront - dz * m - detectorThickness / 2.0); //no blocks, no trackers

    G4double cellXd = detectorX / nCols_detector;
    G4double cellYd = detectorY / nRows_detector;

    solidDetector = new G4Box("solidDetector", cellXd / 2.0, cellYd / 2.0, detectorZ / 2.0);
    logicDetector = new G4LogicalVolume(solidDetector, DMat, "logicDetector");

    //patchCells > 0 builds only the first patchCells x patchCells cells at the lower left corner of the grid (same pitch), so the GUI can draw it
    G4bool patch = patchCells > 0 && patchCells < nCols_detector && patchCells < nRows_detector;
    G4int detCols = patch ? patchCells : nCols_detector;
    G4int detRows = patch ? patchCells : nRows_detector;
    G4double slabX = detCols * cellXd;
    G4double slabY = detRows * cellYd;
    G4ThreeVector slabPos = detectorPos;
    if (patch) slabPos += G4ThreeVector(-detectorX / 2.0 + slabX / 2.0, -detectorY / 2.0 + slabY / 2.0, 0);

    G4Box *solidDetectorSlab = new G4Box("solidDetectorSlab", slabX / 2.0, slabY / 2.0, detectorZ / 2.0);
    logicDetectorSlab = new G4LogicalVolume(solidDetectorSlab, DMat, "logicDetectorSlab");
    physDetector = new G4PVParameterised("physDetector", logicDetector, logicDetectorSlab, kUndefined,
                    detRows * detCols,
                    new GridParameterisation(detCols, cellXd, cellYd, slabX, slabY));
    new G4PVPlacement(nullptr, slabPos, logicDetectorSlab, "physDetectorSlab", logicWorld, false, 0, false);

    return physWorld;
}

//this for making the detector (need here b/c we gonna use it to find boundaries)
void MyDetectorConstruction::ConstructSDandField(){
    //reuse the detector after /run/reinitializeGeometry, registering it again triggers DET1010
    auto* sensDet = static_cast<MySensitiveDetector*>(G4SDManager::GetSDMpointer()->FindSensitiveDetector("SensitiveDetector", false));
    if (!sensDet) {
        sensDet = new MySensitiveDetector("SensitiveDetector");
        G4SDManager::GetSDMpointer()->AddNewDetector(sensDet);
    }
    sensDet->SetTrackVolume(logicTrack); //refreshed each call, geometry rebuilds change the pointer

    //logicMat (CH2) is not sensitive: its hits are never recorded and cost a call per step
    if (logicDetector) logicDetector->SetSensitiveDetector(sensDet);
    if (logicTrack) logicTrack->SetSensitiveDetector(sensDet);
}