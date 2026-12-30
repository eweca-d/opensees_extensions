#ifndef CDP_INTERNAL_H
#define CDP_INTERNAL_H

#include <cdp/CDPModel.h>

namespace cdp::detail {

using Vector5 = std::array<double, 5>;
using Matrix23 = std::array<std::array<double, 3>, 2>;
using Matrix25 = std::array<std::array<double, 5>, 2>;
using Matrix35 = std::array<std::array<double, 5>, 3>;

struct UpdateResult {
    State state{};
    Vector6 effectiveStress{};
    Vector3 trialPrincipalStress{};
    Matrix33 eigenvectors{};
    Vector2 returnSolution{};
    int plastic = 0;
    int substeps = 0;
    bool failed = false;
};

struct ReturnResult {
    double multiplier = 0.0;
    double q = 0.0;
    double p = 0.0;
    double tensionKappa = 0.0;
    double compressionKappa = 0.0;
    bool converged = false;
};

struct ResidualData {
    Vector2 residual{};
    Matrix25 derivatives{};
    double tensionKappa = 0.0;
    double compressionKappa = 0.0;
    Vector5 tensionKappaDerivatives{};
    Vector5 compressionKappaDerivatives{};
    Vector3 principalStress{};
    Matrix35 stressDerivatives{};
    double p = 0.0;
};

struct CombinedStress {
    Vector6 stress{};
    double tensionDamage = 0.0;
    double compressionDamage = 0.0;
    double viscousFactor = 1.0;
};

double interpolate(double x, const std::vector<double>& xTable, const std::vector<double>& yTable);
Lookup lookup(const Parameters& parameters, int sense, double kappa);
double yieldFunction(const Parameters& parameters, double p, double q, double maximumStress, double tensionKappa, double compressionKappa);
double stressWeight(double s1, double s2, double s3);
void principalStresses(const Vector6& stress, Vector3& values, Matrix33& vectors);
void stressFromStrain(const Parameters& parameters, const Vector6& strain, Vector6& stress);
void strainFromStress(const Parameters& parameters, const Vector6& stress, Vector6& strain);
Matrix66 elasticMatrix(const Parameters& parameters);
void mapStress(const Vector6& stress, bool planeStress, Vector6& mapped);
CombinedStress combineStress(const Parameters& parameters, const Vector6& effectiveStress, const State& state, double oldViscousTensionDamage, double oldViscousCompressionDamage, double timeIncrement);
UpdateResult update(const Parameters& parameters, const Vector6& strainIncrement, const State& oldState);
ReturnResult returnMap(const Parameters& parameters, const Vector3& trialPrincipalStress, double oldTensionKappa, double oldCompressionKappa);
ResidualData residual(const Parameters& parameters, const Vector2& x, const Vector3& trialPrincipalStress, double oldTensionKappa, double oldCompressionKappa);
double solveQ(const Parameters& parameters, double multiplier, const Vector3& trialPrincipalStress, double oldTensionKappa, double oldCompressionKappa);
bool tangent(const Parameters& parameters, const UpdateResult& updateResult, const State& oldState, double oldViscousTensionDamage, double oldViscousCompressionDamage, double timeIncrement, double viscousFactor, Matrix66& result);
void symmetricDegeneracy(const Vector3& principalStress, double scale, Matrix33& stressDerivatives, Vector3& tensionKappaDerivatives, Vector3& compressionKappaDerivatives);

} // namespace cdp::detail

#endif
