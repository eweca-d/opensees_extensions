#ifndef CDP_MODEL_H
#define CDP_MODEL_H

#include <array>
#include <string>
#include <vector>

namespace cdp {

constexpr int stateSize = 27;
using State = std::array<double, stateSize>;
using Vector2 = std::array<double, 2>;
using Vector3 = std::array<double, 3>;
using Vector6 = std::array<double, 6>;
using Matrix33 = std::array<std::array<double, 3>, 3>;
using Matrix66 = std::array<std::array<double, 6>, 6>;

struct TableRow {
    double strain = 0.0;
    double stress = 0.0;
    double damage = 0.0;
    double kappa = 0.0;
};

struct Table {
    std::vector<TableRow> rows;
};

struct Parameters {
    double youngsModulus = 0.0;
    double poissonRatio = 0.0;
    double dilationAngle = 0.0;
    double tanDilationAngle = 0.0;
    double eccentricity = 0.1;
    double alpha = 0.0;
    double gamma = 0.0;
    double viscosity = 0.0;
    double tensionRecovery = 0.0;
    double compressionRecovery = 1.0;
    double initialTensileStrength = 0.0;
    double bulkModulus = 0.0;
    double shearModulus = 0.0;
    double density = 1.0;
    int tensionType = 0;
    bool finiteDifferenceTangent = false;
    std::array<Table, 2> tables;
    std::array<int, 4> rowCounts{};
};

struct Lookup {
    double effectiveStress = 0.0;
    double effectiveStressSlope = 0.0;
    double damage = 0.0;
    double damageSlope = 0.0;
};

struct StepResult {
    Vector3 stress{};
    Matrix33 tangent{};
    Matrix33 initialTangent{};
    State state{};
    int substeps = 0;
    double suggestedTimeFactor = 1.0;
};

Parameters parseParameters(const std::vector<double>& properties, double characteristicLength = 1.0);
Matrix33 elasticPlaneStressTangent(const Parameters& parameters);
Vector3 principalStresses(const Vector6& stress);
Vector3 principalStrains(const Vector6& engineeringStrain);

class PlaneStressPoint {
public:
    PlaneStressPoint();
    explicit PlaneStressPoint(std::vector<double> properties, double characteristicLength = 1.0);

    int setTrialStrain(const Vector3& strain, double timeIncrement);
    void commitState();
    void revertToLastCommit();
    void revertToStart();

    const Vector3& getStrain() const { return trialStrain_; }
    const Vector3& getStress() const { return trialResult_.stress; }
    const Matrix33& getTangent() const { return trialResult_.tangent; }
    const Matrix33& getInitialTangent() const { return initialTangent_; }
    const State& getTrialState() const { return trialResult_.state; }
    const State& getCommittedState() const { return committedState_; }
    const Vector3& getCommittedStrain() const { return committedStrain_; }
    const Vector3& getCommittedStress() const { return committedResult_.stress; }
    const Parameters& getParameters() const { return parameters_; }
    const std::vector<double>& getProperties() const { return properties_; }
    double getCharacteristicLength() const { return characteristicLength_; }
    int getSubsteps() const { return trialResult_.substeps; }

    void setCommittedState(const State& state) { committedState_ = state; committedResult_.state = state; }
    void setCommittedStrain(const Vector3& strain) { committedStrain_ = strain; }
    void setCommittedStress(const Vector3& stress) { committedResult_.stress = stress; }

private:
    std::vector<double> properties_;
    double characteristicLength_ = 1.0;
    Parameters parameters_;
    Vector3 committedStrain_{};
    Vector3 trialStrain_{};
    State committedState_{};
    StepResult committedResult_{};
    StepResult trialResult_{};
    Matrix33 initialTangent_{};
};

} // namespace cdp

#endif
