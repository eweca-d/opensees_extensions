#include <cdp/CDPModel.h>

#include <algorithm>
#include <cmath>
#include <exception>
#include <iostream>
#include <vector>

namespace {

std::vector<double> properties()
{
    constexpr double E = 32938.0e6;
    return {
        E, 0.2, 38.0, 0.1, 1.16, 2.0 / 3.0, 0.05, 0.0, 0.2, 0.0,
        4.0, 4.0, 3.0, 3.0,
        3.0e6, 0.0,
        2.0e6, 1.5e-4,
        0.2e6, 8.0e-4,
        0.1e6, 2.0e-3,
        30.0e6, 0.0,
        20.0e6, 2.0e-3,
        5.0e6, 9.0e-3,
        2.0e6, 2.0e-2,
        0.0, 0.0,
        0.4, 2.0e-4,
        0.9, 8.0e-4,
        0.0, 0.0,
        0.3, 2.0e-3,
        0.8, 9.0e-3,
        0.0
    };
}

void require(bool condition, const char* message)
{
    if (!condition) {
        throw std::runtime_error(message);
    }
}

} // namespace

int main()
{
    try {
        const std::vector<double> props = properties();
        cdp::PlaneStressPoint point(props);
        const auto initial = point.getInitialTangent();
        const double E = props[0];
        const double nu = props[1];
        require(std::abs(initial[0][0] - E / (1.0 - nu * nu)) < 1.0e-6 * E, "initial elastic tangent");
        require(point.getCommittedState()[26] == 1.0, "initial substep state");

        const cdp::Vector3 elasticStrain{2.0e-5, -1.0e-5, 3.0e-5};
        require(point.setTrialStrain(elasticStrain, 0.05) == 0, "elastic update");
        require(std::abs(point.getStress()[0] - initial[0][0] * elasticStrain[0] - initial[0][1] * elasticStrain[1]) < 1.0e-6 * E, "elastic stress xx");
        require(std::abs(point.getStress()[2] - initial[2][2] * elasticStrain[2]) < 1.0e-6 * E, "elastic shear");
        require(std::abs(point.getTrialState()[12]) > 0.0, "out-of-plane total strain");
        point.commitState();

        require(point.setTrialStrain({2.0e-4, 0.0, 0.0}, 0.05) == 0, "tension update");
        require(point.getTrialState()[8] > 0.0, "tension damage");
        require(point.getTrialState()[16] > 0.0, "viscous tension damage");
        const auto savedStress = point.getStress();
        const auto savedState = point.getTrialState();
        point.commitState();
        require(point.setTrialStrain({3.0e-4, 0.0, 1.0e-4}, 0.05) == 0, "tension and shear update");
        point.revertToLastCommit();
        for (int i = 0; i < 3; ++i) {
            require(point.getStress()[i] == savedStress[i], "stress rollback");
        }
        require(point.getTrialState() == savedState, "state rollback");
        require(point.setTrialStrain({3.0e-4, 0.0, 1.0e-4}, 0.05) == 0, "repeated update");
        point.commitState();
        require(point.setTrialStrain({-1.0e-3, 0.0, -2.0e-4}, 0.05) == 0, "compression reversal");
        require(point.getTrialState()[9] >= 0.0, "compression damage state");
        require(point.getTrialState()[18] >= 0.0 && point.getTrialState()[18] <= 1.0, "combined damage range");
        point.commitState();

        cdp::PlaneStressPoint analytic(props);
        std::vector<double> finiteDifferenceProperties = props;
        finiteDifferenceProperties.back() = 1.0;
        cdp::PlaneStressPoint finiteDifference(finiteDifferenceProperties);
        double maximumTangentError = 0.0;
        for (const cdp::Vector3 strain : {cdp::Vector3{5.0e-5, 0.0, 2.0e-5}, cdp::Vector3{2.0e-4, 1.0e-5, -4.0e-5}, cdp::Vector3{-5.0e-4, 1.0e-5, 3.0e-5}}) {
            require(analytic.setTrialStrain(strain, 0.05) == 0, "analytic tangent path");
            require(finiteDifference.setTrialStrain(strain, 0.05) == 0, "finite-difference tangent path");
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) {
                    const double scale = std::max(std::abs(finiteDifference.getTangent()[i][j]), 1.0e-8 * E);
                    maximumTangentError = std::max(maximumTangentError, std::abs(analytic.getTangent()[i][j] - finiteDifference.getTangent()[i][j]) / scale);
                }
            }
            analytic.commitState();
            finiteDifference.commitState();
        }
        std::cout << "CDP maximum tangent relative error = " << maximumTangentError << '\n';
        require(maximumTangentError < 1.0e-4, "analytic versus finite-difference tangent");
        std::cout << "CDP material-point checks passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "CDP material-point check failed: " << error.what() << '\n';
        return 1;
    }
}
