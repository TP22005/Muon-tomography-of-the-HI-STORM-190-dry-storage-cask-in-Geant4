#ifndef ActionInitialization_h
#define ActionInitialization_h 1
#include "G4GenericMessenger.hh"
#include "G4VUserActionInitialization.hh"
#include "globals.hh"
#include <memory>
namespace B1
{
class ActionInitialization : public G4VUserActionInitialization
{
public:
    ActionInitialization();
    ~ActionInitialization() override = default;
    void BuildForMaster() const override;
    void Build() const override;

    // /cask/gen/saveSource true|false : write muon_source.csv (default true)
    void SetSaveSource(G4bool v);

private:
    std::unique_ptr<G4GenericMessenger> fMessenger;
};
}
#endif
