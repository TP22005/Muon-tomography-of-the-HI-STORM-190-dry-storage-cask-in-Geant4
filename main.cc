#include "ActionInitialization.hh"
#include "DetectorConstruction.hh"

#include "FTFP_BERT.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4RunManagerFactory.hh"
#include "G4UIExecutive.hh"
#include "G4UImanager.hh"
#include "G4VisExecutive.hh"

using namespace B1;

int main(int argc, char** argv)
{
    // No arguments -> interactive session; one argument -> batch macro
    G4UIExecutive* ui = nullptr;
    if (argc == 1) ui = new G4UIExecutive(argc, argv);

    auto* runManager =
        G4RunManagerFactory::CreateRunManager(G4RunManagerType::Default);

    runManager->SetUserInitialization(new DetectorConstruction());

    auto* physicsList = new FTFP_BERT(1);
    physicsList->ReplacePhysics(new G4EmStandardPhysics_option4());
    runManager->SetUserInitialization(physicsList);

    runManager->SetUserInitialization(new ActionInitialization());

    auto* UImanager = G4UImanager::GetUIpointer();
    G4VisManager* visManager = nullptr;
    int status = 0;

    if (!ui) {
        status = UImanager->ApplyCommand(G4String("/control/execute ") + argv[1]);
        if (status != 0) G4cerr << "Macro execution failed: " << status << G4endl;
    }
    else {
        visManager = new G4VisExecutive(argc, argv);
        visManager->Initialize();
        UImanager->ApplyCommand("/control/execute init_vis.mac");
        ui->SessionStart();
        delete ui;
    }

    delete visManager;
    delete runManager;
    return status == 0 ? 0 : 1;
}
