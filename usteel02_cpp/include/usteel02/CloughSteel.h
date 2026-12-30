#ifndef USTEEL02_CLOUGH_STEEL_H
#define USTEEL02_CLOUGH_STEEL_H

namespace usteel02 {

struct SteelState {
    double strain = 0.0;
    double stress = 0.0;
    double tangent = 0.0;
    double maximumStress = 0.0;
    double minimumStress = 0.0;
    double maximumStrain = 0.0;
    double minimumStrain = 0.0;
};

class CloughSteel {
public:
    CloughSteel();
    CloughSteel(double modulus, double yieldStrength, double hardeningRatio);

    int setTrialStrain(double strain);
    void commitState();
    void revertToLastCommit();
    void revertToStart();

    double getModulus() const { return modulus_; }
    double getYieldStrength() const { return yieldStrength_; }
    double getHardeningRatio() const { return hardeningRatio_; }
    double getStrain() const { return trial_.strain; }
    double getStress() const { return trial_.stress; }
    double getTangent() const { return trial_.tangent; }
    double getInitialTangent() const { return modulus_; }
    const SteelState& getTrialState() const { return trial_; }
    const SteelState& getCommittedState() const { return committed_; }

    void setProperties(double modulus, double yieldStrength, double hardeningRatio);
    void setCommittedState(const SteelState& state);

private:
    double modulus_ = 0.0;
    double yieldStrength_ = 0.0;
    double hardeningRatio_ = 0.0;
    SteelState committed_{};
    SteelState trial_{};
};

} // namespace usteel02

#endif
