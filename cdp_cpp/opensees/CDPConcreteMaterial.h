#ifndef CDP_CONCRETE_MATERIAL_H
#define CDP_CONCRETE_MATERIAL_H

#include <NDMaterial.h>
#include <Matrix.h>
#include <Vector.h>
#include <cdp/CDPModel.h>

#include <vector>

class CDPConcreteMaterial : public NDMaterial {
public:
    CDPConcreteMaterial();
    CDPConcreteMaterial(int tag, const std::vector<double>& properties, double characteristicLength = 1.0);
    ~CDPConcreteMaterial() override = default;

    const char* getClassType() const override { return "CDPConcrete"; }
    NDMaterial* getCopy() override;
    NDMaterial* getCopy(const char* type) override;
    int getOrder() const override { return 3; }
    const char* getType() const override { return "PlaneStress"; }

    int setTrialStrain(const Vector& strain) override;
    int setTrialStrain(const Vector& strain, const Vector& rate) override;
    int setTrialStrainIncr(const Vector& strainIncrement) override;
    int setTrialStrainIncr(const Vector& strainIncrement, const Vector& rate) override;

    const Vector& getStrain() override;
    const Vector& getStress() override;
    const Matrix& getTangent() override;
    const Matrix& getInitialTangent() override;

    int commitState() override;
    int revertToLastCommit() override;
    int revertToStart() override;

    void Print(OPS_Stream& stream, int flag) override;
    int sendSelf(int commitTag, Channel& channel) override;
    int recvSelf(int commitTag, Channel& channel, FEM_ObjectBroker& broker) override;

    Response* setResponse(const char** argv, int argc, OPS_Stream& output) override;
    int getResponse(int responseID, Information& information) override;
    int updateParameter(int parameterID, Information& information) override;

private:
    void synchronize();

    cdp::PlaneStressPoint point_;
    std::vector<double> properties_;
    double characteristicLength_ = 1.0;
    Vector strain_;
    Vector stress_;
    Matrix tangent_;
    Matrix initialTangent_;
    int stressDbTag_ = 0;
};

void* OPS_CDPConcreteMaterial();

#endif
