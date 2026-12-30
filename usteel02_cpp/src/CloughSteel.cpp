#include <usteel02/CloughSteel.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace usteel02 {

CloughSteel::CloughSteel() = default;

CloughSteel::CloughSteel(double modulus, double yieldStrength, double hardeningRatio)
    : modulus_(modulus), yieldStrength_(yieldStrength), hardeningRatio_(hardeningRatio)
{
    if (modulus_ == 0.0) {
        throw std::invalid_argument("USTEEL02: elastic modulus must be nonzero");
    }
    revertToStart();
}

void CloughSteel::setProperties(double modulus, double yieldStrength, double hardeningRatio)
{
    if (modulus == 0.0) {
        throw std::invalid_argument("USTEEL02: elastic modulus must be nonzero");
    }
    modulus_ = modulus;
    yieldStrength_ = yieldStrength;
    hardeningRatio_ = hardeningRatio;
}

int CloughSteel::setTrialStrain(double strain)
{
    double currentStrain = committed_.strain;
    double stress = committed_.stress;
    double increment = strain - committed_.strain;
    double tangent = modulus_;
    trial_ = committed_;
    for (int iteration = 0; iteration < 100; ++iteration) {
        if (stress > trial_.maximumStress) {
            trial_.maximumStress = stress;
            trial_.maximumStrain = currentStrain;
        } else if (stress < trial_.minimumStress) {
            trial_.minimumStress = stress;
            trial_.minimumStrain = currentStrain;
        }
        const bool loading = stress * increment >= 0.0;
        const bool positive = stress > 0.0 || (stress == 0.0 && increment > 0.0);
        if (loading && positive) {
            const double tolerance = 1.0e-8 * std::max({1.0, std::abs(stress), std::abs(trial_.maximumStress)});
            if (std::abs(stress - trial_.maximumStress) < tolerance) {
                stress += modulus_ * hardeningRatio_ * increment;
                trial_.maximumStress = stress;
                trial_.maximumStrain = currentStrain + increment;
                tangent = modulus_ * hardeningRatio_;
                break;
            }
            if (currentStrain + increment > trial_.maximumStrain) {
                const double previous = trial_.maximumStrain;
                increment -= previous - currentStrain;
                currentStrain = previous;
                stress = trial_.maximumStress;
                continue;
            }
            const double denominator = trial_.maximumStrain - currentStrain;
            tangent = std::abs(denominator) < 1.0e-12
                ? modulus_ : (trial_.maximumStress - stress) / denominator;
            stress += tangent * increment;
            break;
        }
        if (loading && !positive) {
            const double tolerance = 1.0e-8 * std::max({1.0, std::abs(stress), std::abs(trial_.minimumStress)});
            if (std::abs(stress - trial_.minimumStress) < tolerance) {
                stress += modulus_ * hardeningRatio_ * increment;
                trial_.minimumStress = stress;
                trial_.minimumStrain = currentStrain + increment;
                tangent = modulus_ * hardeningRatio_;
                break;
            }
            if (currentStrain + increment < trial_.minimumStrain) {
                const double previous = trial_.minimumStrain;
                increment -= previous - currentStrain;
                currentStrain = previous;
                stress = trial_.minimumStress;
                continue;
            }
            const double denominator = trial_.minimumStrain - currentStrain;
            tangent = std::abs(denominator) < 1.0e-12
                ? modulus_ : (trial_.minimumStress - stress) / denominator;
            stress += tangent * increment;
            break;
        }
        const double trialStress = stress + modulus_ * increment;
        if ((positive && trialStress >= 0.0) || (!positive && trialStress <= 0.0)) {
            stress = trialStress;
            tangent = modulus_;
            break;
        }
        increment += stress / modulus_;
        currentStrain -= stress / modulus_;
        stress = 0.0;
    }
    if (!std::isfinite(stress) || !std::isfinite(tangent)) {
        trial_ = committed_;
        return -1;
    }
    trial_.strain = strain;
    trial_.stress = stress;
    trial_.tangent = tangent;
    return 0;
}

void CloughSteel::commitState()
{
    committed_ = trial_;
}

void CloughSteel::revertToLastCommit()
{
    trial_ = committed_;
}

void CloughSteel::revertToStart()
{
    committed_ = {};
    committed_.tangent = modulus_;
    committed_.maximumStress = yieldStrength_;
    committed_.minimumStress = -yieldStrength_;
    committed_.maximumStrain = yieldStrength_ / modulus_;
    committed_.minimumStrain = -yieldStrength_ / modulus_;
    trial_ = committed_;
}

void CloughSteel::setCommittedState(const SteelState& state)
{
    committed_ = state;
    trial_ = state;
}

} // namespace usteel02
