#ifndef USTEEL02Material_h
#define USTEEL02Material_h

#include <UniaxialMaterial.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <OPS_Stream.h>
#include <usteel02/CloughSteel.h>

class USTEEL02Material : public UniaxialMaterial {
public:
    USTEEL02Material(int tag, double modulus, double yieldStrength, double hardening);
    USTEEL02Material();

    int setTrialStrain(double strain, double strainRate = 0.0) override;
    double getStrain(void) override;
    double getStress(void) override;
    double getTangent(void) override;
    double getInitialTangent(void) override;

    int commitState(void) override;
    int revertToLastCommit(void) override;
    int revertToStart(void) override;

    UniaxialMaterial* getCopy(void) override;
    const char* getClassType(void) const override { return "USTEEL02Material"; }

    int sendSelf(int commitTag, Channel& theChannel) override;
    int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker) override;
    void Print(OPS_Stream& s, int flag = 0) override;

private:
    usteel02::CloughSteel core_;
};

void* OPS_USTEEL02Material();

#endif
