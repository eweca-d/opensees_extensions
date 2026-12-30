#include "CDPInternal.h"

#include <algorithm>
#include <cmath>

namespace cdp::detail {
namespace {

void trialInvariants(const Vector3& principalStress, double& p, double& q, Vector3& deviatoric)
{
    const double mean = (principalStress[0] + principalStress[1] + principalStress[2]) / 3.0;
    p = -mean;
    for (int i = 0; i < 3; ++i) {
        deviatoric[i] = principalStress[i] - mean;
    }
    q = std::sqrt(1.5 * (deviatoric[0] * deviatoric[0] + deviatoric[1] * deviatoric[1] + deviatoric[2] * deviatoric[2]));
}

} // namespace

ResidualData residual(const Parameters& parameters, const Vector2& x, const Vector3& trialPrincipalStress,
                      double oldTensionKappa, double oldCompressionKappa)
{
    ResidualData result;
    auto& R = result.residual;
    auto& dR = result.derivatives;
    auto& s = result.principalStress;
    auto& ds = result.stressDerivatives;
    auto& dkt = result.tensionKappaDerivatives;
    auto& dkc = result.compressionKappaDerivatives;
    const double alpha = parameters.alpha;
    const double gamma = parameters.gamma;
    const double K = parameters.bulkModulus;
    const double G = parameters.shearModulus;
    const double tanPsi = parameters.tanDilationAngle;
    constexpr double tiny = 1.0e-10;
    const double multiplier = x[0];
    const double q = x[1];
    double trialP, trialQ;
    Vector3 deviatoric;
    trialInvariants(trialPrincipalStress, trialP, trialQ, deviatoric);

    Matrix35 deviatoricDerivatives{};
    Vector5 pDerivatives{};
    Vector5 trialQDerivatives{};
    Vector5 potentialDerivatives{};
    Vector5 ratioDerivatives{};
    Vector5 maximumFlowDerivatives{};
    Vector5 minimumFlowDerivatives{};
    Vector5 maximumEquivalentStrainDerivatives{};
    Vector5 minimumEquivalentStrainDerivatives{};
    Vector5 weightDerivatives{};
    Vector5 positivePartDerivatives{};
    Vector5 negativePartDerivatives{};
    for (int j = 0; j < 3; ++j) {
        pDerivatives[2 + j] = -1.0 / 3.0;
        for (int i = 0; i < 3; ++i) {
            deviatoricDerivatives[i][2 + j] = -1.0 / 3.0;
        }
        deviatoricDerivatives[j][2 + j] += 1.0;
    }

    result.p = trialP + K * multiplier * tanPsi;
    pDerivatives[0] = K * tanPsi;
    const double asq = std::pow(parameters.eccentricity * parameters.initialTensileStrength * tanPsi, 2);
    const double potential = std::max(std::sqrt(asq + q * q), 1.0e-12);
    potentialDerivatives[1] = q / potential;

    R[0] = q * (1.0 + 3.0 * G * multiplier / potential) - trialQ;
    dR[0][0] = 3.0 * G * q / potential;
    dR[0][1] = 1.0 + 3.0 * G * multiplier * asq / std::pow(potential, 3);

    double ratio = 0.0;
    if (trialQ > tiny) {
        for (int j = 0; j < 3; ++j) {
            trialQDerivatives[2 + j] = 1.5 * deviatoric[j] / trialQ;
            dR[0][2 + j] = -trialQDerivatives[2 + j];
        }
        ratio = q / trialQ;
        ratioDerivatives[1] = 1.0 / trialQ;
        for (int j = 0; j < 3; ++j) {
            ratioDerivatives[2 + j] = -ratio * trialQDerivatives[2 + j] / trialQ;
        }
    }
    for (int i = 0; i < 3; ++i) {
        s[i] = -result.p + ratio * deviatoric[i];
        for (int variable = 0; variable < 5; ++variable) {
            ds[i][variable] = -pDerivatives[variable] + ratioDerivatives[variable] * deviatoric[i]
                + ratio * deviatoricDerivatives[i][variable];
        }
    }

    double maximumFlow = tanPsi / 3.0;
    double minimumFlow = tanPsi / 3.0;
    if (trialQ > tiny) {
        maximumFlow = 1.5 * ratio * deviatoric[0] / potential + tanPsi / 3.0;
        minimumFlow = 1.5 * ratio * deviatoric[2] / potential + tanPsi / 3.0;
        for (int variable = 0; variable < 5; ++variable) {
            maximumFlowDerivatives[variable] = 1.5 * (ratioDerivatives[variable] * deviatoric[0] / potential
                + ratio * deviatoricDerivatives[0][variable] / potential
                - ratio * deviatoric[0] * potentialDerivatives[variable] / std::pow(potential, 2));
            minimumFlowDerivatives[variable] = 1.5 * (ratioDerivatives[variable] * deviatoric[2] / potential
                + ratio * deviatoricDerivatives[2][variable] / potential
                - ratio * deviatoric[2] * potentialDerivatives[variable] / std::pow(potential, 2));
        }
    }
    const double maximumEquivalentStrain = multiplier * maximumFlow;
    const double minimumEquivalentStrain = multiplier * minimumFlow;
    for (int variable = 0; variable < 5; ++variable) {
        maximumEquivalentStrainDerivatives[variable] = multiplier * maximumFlowDerivatives[variable];
        minimumEquivalentStrainDerivatives[variable] = multiplier * minimumFlowDerivatives[variable];
    }
    maximumEquivalentStrainDerivatives[0] += maximumFlow;
    minimumEquivalentStrainDerivatives[0] += minimumFlow;

    const double denominator = std::abs(s[0]) + std::abs(s[1]) + std::abs(s[2]);
    double weight = 0.0;
    if (denominator >= tiny) {
        const double numerator = std::max(s[0], 0.0) + std::max(s[1], 0.0) + std::max(s[2], 0.0);
        weight = numerator / denominator;
        for (int variable = 0; variable < 5; ++variable) {
            double numeratorDerivative = 0.0;
            double denominatorDerivative = 0.0;
            for (int i = 0; i < 3; ++i) {
                if (s[i] > 0.0) {
                    numeratorDerivative += ds[i][variable];
                    denominatorDerivative += ds[i][variable];
                } else if (s[i] < 0.0) {
                    denominatorDerivative -= ds[i][variable];
                }
            }
            weightDerivatives[variable] = (numeratorDerivative * denominator - numerator * denominatorDerivative)
                / std::pow(denominator, 2);
        }
    }

    double tensionIncrement = weight * maximumEquivalentStrain;
    if (tensionIncrement > 0.0) {
        for (int variable = 0; variable < 5; ++variable) {
            dkt[variable] = weightDerivatives[variable] * maximumEquivalentStrain
                + weight * maximumEquivalentStrainDerivatives[variable];
        }
    } else {
        tensionIncrement = 0.0;
    }
    double compressionIncrement = (weight - 1.0) * minimumEquivalentStrain;
    if (compressionIncrement > 0.0) {
        for (int variable = 0; variable < 5; ++variable) {
            dkc[variable] = weightDerivatives[variable] * minimumEquivalentStrain
                + (weight - 1.0) * minimumEquivalentStrainDerivatives[variable];
        }
    } else {
        compressionIncrement = 0.0;
    }
    result.tensionKappa = oldTensionKappa + tensionIncrement;
    result.compressionKappa = oldCompressionKappa + compressionIncrement;

    Lookup tensionLookup = lookup(parameters, 1, result.tensionKappa);
    const Lookup compressionLookup = lookup(parameters, 2, result.compressionKappa);
    if (tensionLookup.effectiveStress < 1.0e-8) {
        tensionLookup.effectiveStress = 1.0e-8;
        tensionLookup.effectiveStressSlope = 0.0;
    }
    Vector5 tensionStressDerivatives{};
    Vector5 compressionStressDerivatives{};
    for (int variable = 0; variable < 5; ++variable) {
        tensionStressDerivatives[variable] = tensionLookup.effectiveStressSlope * dkt[variable];
        compressionStressDerivatives[variable] = compressionLookup.effectiveStressSlope * dkc[variable];
    }
    const double beta = compressionLookup.effectiveStress / tensionLookup.effectiveStress * (1.0 - alpha) - (1.0 + alpha);
    const double positivePart = std::max(s[0], 0.0);
    const double negativePart = std::max(-s[0], 0.0);
    if (s[0] > 0.0) {
        for (int variable = 0; variable < 5; ++variable) {
            positivePartDerivatives[variable] = ds[0][variable];
        }
    } else if (s[0] < 0.0) {
        for (int variable = 0; variable < 5; ++variable) {
            negativePartDerivatives[variable] = -ds[0][variable];
        }
    }
    R[1] = (q - 3.0 * alpha * result.p + beta * positivePart - gamma * negativePart)
        / (1.0 - alpha) - compressionLookup.effectiveStress;
    for (int variable = 0; variable < 5; ++variable) {
        const double betaDerivative = (1.0 - alpha) * (compressionStressDerivatives[variable] * tensionLookup.effectiveStress
            - compressionLookup.effectiveStress * tensionStressDerivatives[variable])
            / std::pow(tensionLookup.effectiveStress, 2);
        dR[1][variable] = (-3.0 * alpha * pDerivatives[variable] + betaDerivative * positivePart
            + beta * positivePartDerivatives[variable] - gamma * negativePartDerivatives[variable])
            / (1.0 - alpha) - compressionStressDerivatives[variable];
    }
    dR[1][1] += 1.0 / (1.0 - alpha);
    return result;
}

double solveQ(const Parameters& parameters, double multiplier, const Vector3& trialPrincipalStress,
              double oldTensionKappa, double oldCompressionKappa)
{
    double trialP, trialQ;
    Vector3 deviatoric;
    trialInvariants(trialPrincipalStress, trialP, trialQ, deviatoric);
    Vector2 x{multiplier, 0.0};
    double lo = 0.0;
    double flo = residual(parameters, x, trialPrincipalStress, oldTensionKappa, oldCompressionKappa).residual[0];
    if (std::abs(flo) < 1.0e-13) {
        return lo;
    }
    double hi = std::max(trialQ, 1.0);
    x[1] = hi;
    double fhi = residual(parameters, x, trialPrincipalStress, oldTensionKappa, oldCompressionKappa).residual[0];
    int tries = 0;
    while (flo * fhi > 0.0 && tries < 60) {
        hi *= 2.0;
        x[1] = hi;
        fhi = residual(parameters, x, trialPrincipalStress, oldTensionKappa, oldCompressionKappa).residual[0];
        ++tries;
    }
    double mid = 0.5 * (lo + hi);
    for (int iteration = 0; iteration < 100; ++iteration) {
        mid = 0.5 * (lo + hi);
        x[1] = mid;
        const double fm = residual(parameters, x, trialPrincipalStress, oldTensionKappa, oldCompressionKappa).residual[0];
        if (std::abs(fm) < 1.0e-13 || hi - lo < 1.0e-13 * std::max(hi, 1.0)) {
            break;
        }
        if (flo * fm <= 0.0) {
            hi = mid;
            fhi = fm;
        } else {
            lo = mid;
            flo = fm;
        }
    }
    return mid;
}

ReturnResult returnMap(const Parameters& parameters, const Vector3& trialPrincipalStress,
                       double oldTensionKappa, double oldCompressionKappa)
{
    double trialP, trialQ;
    Vector3 deviatoric;
    trialInvariants(trialPrincipalStress, trialP, trialQ, deviatoric);
    Vector2 x{1.0e-10, 0.5 * trialQ};
    const double tolerance = std::max({std::abs(trialP), std::abs(trialQ), 1.0}) * 1.0e-11;
    ReturnResult result;

    for (int iteration = 0; iteration < 60; ++iteration) {
        const ResidualData data = residual(parameters, x, trialPrincipalStress, oldTensionKappa, oldCompressionKappa);
        const double residualNorm = std::sqrt(data.residual[0] * data.residual[0] + data.residual[1] * data.residual[1]);
        if (residualNorm < tolerance) {
            result.multiplier = x[0];
            result.q = x[1];
            result.p = data.p;
            result.tensionKappa = data.tensionKappa;
            result.compressionKappa = data.compressionKappa;
            result.converged = true;
            return result;
        }
        const auto& derivative = data.derivatives;
        const double determinant = derivative[0][0] * derivative[1][1] - derivative[0][1] * derivative[1][0];
        if (std::abs(determinant) < 1.0e-30) {
            break;
        }
        const Vector2 increment{
            -(derivative[1][1] * data.residual[0] - derivative[0][1] * data.residual[1]) / determinant,
            -(-derivative[1][0] * data.residual[0] + derivative[0][0] * data.residual[1]) / determinant};
        double lineSearchFactor = 1.0;
        bool accepted = false;
        for (int lineSearch = 0; lineSearch < 30; ++lineSearch) {
            const Vector2 candidate{std::max(x[0] + lineSearchFactor * increment[0], 0.0),
                                    std::max(x[1] + lineSearchFactor * increment[1], 0.0)};
            const ResidualData candidateData = residual(parameters, candidate, trialPrincipalStress, oldTensionKappa, oldCompressionKappa);
            const double candidateNorm = std::sqrt(candidateData.residual[0] * candidateData.residual[0]
                + candidateData.residual[1] * candidateData.residual[1]);
            if (candidateNorm < (1.0 - 1.0e-4 * lineSearchFactor) * residualNorm) {
                x = candidate;
                accepted = true;
                break;
            }
            lineSearchFactor *= 0.5;
        }
        if (!accepted) {
            break;
        }
    }

    double lo = 0.0;
    double qlo = solveQ(parameters, lo, trialPrincipalStress, oldTensionKappa, oldCompressionKappa);
    ResidualData data = residual(parameters, {lo, qlo}, trialPrincipalStress, oldTensionKappa, oldCompressionKappa);
    double glo = data.residual[1];
    double hi = 1.0e-6;
    int tries = 0;
    double qhi = 0.0;
    double ghi = 0.0;
    while (true) {
        qhi = solveQ(parameters, hi, trialPrincipalStress, oldTensionKappa, oldCompressionKappa);
        data = residual(parameters, {hi, qhi}, trialPrincipalStress, oldTensionKappa, oldCompressionKappa);
        ghi = data.residual[1];
        if (!(glo * ghi > 0.0 && tries < 80 && hi <= 10.0)) {
            break;
        }
        hi *= 2.0;
        ++tries;
    }
    if (glo * ghi > 0.0) {
        return result;
    }
    double mid = 0.0;
    double qmid = 0.0;
    for (int iteration = 0; iteration < 200; ++iteration) {
        mid = 0.5 * (lo + hi);
        qmid = solveQ(parameters, mid, trialPrincipalStress, oldTensionKappa, oldCompressionKappa);
        data = residual(parameters, {mid, qmid}, trialPrincipalStress, oldTensionKappa, oldCompressionKappa);
        const double gmid = data.residual[1];
        if (std::abs(gmid) < tolerance || hi - lo < 1.0e-14 * std::max(hi, 1.0)) {
            break;
        }
        if (glo * gmid <= 0.0) {
            hi = mid;
            ghi = gmid;
        } else {
            lo = mid;
            glo = gmid;
        }
    }
    result.multiplier = mid;
    result.q = qmid;
    result.p = data.p;
    result.tensionKappa = data.tensionKappa;
    result.compressionKappa = data.compressionKappa;
    result.converged = true;
    return result;
}

UpdateResult update(const Parameters& parameters, const Vector6& strainIncrement, const State& oldState)
{
    UpdateResult result;
    result.state = oldState;
    Vector6 oldPlasticStrain{}, currentPlasticStrain{};
    Vector6 oldTotalStrain{}, currentTotalStrain{}, elasticStrain{}, trialStress{};
    for (int i = 0; i < 6; ++i) {
        oldPlasticStrain[i] = oldState[i + 2];
        oldTotalStrain[i] = oldState[i + 10];
        currentPlasticStrain[i] = oldPlasticStrain[i];
    }
    double currentTensionKappa = oldState[0];
    double currentCompressionKappa = oldState[1];
    double fractionDone = 0.0;
    double fractionStep = 1.0;
    constexpr double minimumFraction = 1.0e-4;
    constexpr int maximumAttempts = 60;
    int attempt = 0;
    Vector3 updatedPrincipalStress{};
    double newTensionKappa = currentTensionKappa;
    double newCompressionKappa = currentCompressionKappa;

    while (true) {
        ++attempt;
        if (attempt > maximumAttempts) {
            result.failed = true;
            return result;
        }
        fractionStep = std::min(fractionStep, 1.0 - fractionDone);
        for (int i = 0; i < 6; ++i) {
            currentTotalStrain[i] = oldTotalStrain[i] + (fractionDone + fractionStep) * strainIncrement[i];
            elasticStrain[i] = currentTotalStrain[i] - currentPlasticStrain[i];
        }
        stressFromStrain(parameters, elasticStrain, trialStress);
        Vector3 trialPrincipalStress;
        Matrix33 eigenvectors;
        principalStresses(trialStress, trialPrincipalStress, eigenvectors);
        double trialP, trialQ;
        Vector3 deviatoric;
        trialInvariants(trialPrincipalStress, trialP, trialQ, deviatoric);
        const double trialYield = yieldFunction(parameters, trialP, trialQ, trialPrincipalStress[0], currentTensionKappa, currentCompressionKappa);
        bool converged = false;
        if (trialYield <= 1.0e-9 * std::max({std::abs(trialPrincipalStress[0]), std::abs(trialPrincipalStress[2]), 1.0})) {
            updatedPrincipalStress = trialPrincipalStress;
            newTensionKappa = currentTensionKappa;
            newCompressionKappa = currentCompressionKappa;
            converged = true;
            result.plastic = 0;
            result.returnSolution = {0.0, trialQ};
        } else {
            const ReturnResult returned = returnMap(parameters, trialPrincipalStress, currentTensionKappa, currentCompressionKappa);
            if (returned.converged) {
                for (int i = 0; i < 3; ++i) {
                    updatedPrincipalStress[i] = -returned.p + (trialQ > 1.0e-10 ? returned.q / trialQ * deviatoric[i] : 0.0);
                }
                newTensionKappa = returned.tensionKappa;
                newCompressionKappa = returned.compressionKappa;
                result.plastic = 1;
                result.returnSolution = {returned.multiplier, returned.q};
                converged = true;
            }
        }
        if (!converged) {
            fractionStep *= 0.5;
            if (fractionStep < minimumFraction) {
                result.failed = true;
                return result;
            }
            continue;
        }

        result.trialPrincipalStress = trialPrincipalStress;
        result.eigenvectors = eigenvectors;
        const Matrix33& n = eigenvectors;
        Matrix33 stressTensor{};
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                stressTensor[i][j] = n[i][0] * n[j][0] * updatedPrincipalStress[0]
                    + n[i][1] * n[j][1] * updatedPrincipalStress[1]
                    + n[i][2] * n[j][2] * updatedPrincipalStress[2];
            }
        }
        result.effectiveStress = {stressTensor[0][0], stressTensor[1][1], stressTensor[2][2],
                                  stressTensor[0][1], stressTensor[1][2], stressTensor[0][2]};
        strainFromStress(parameters, result.effectiveStress, elasticStrain);
        for (int i = 0; i < 6; ++i) {
            currentPlasticStrain[i] = currentTotalStrain[i] - elasticStrain[i];
        }
        currentTensionKappa = newTensionKappa;
        currentCompressionKappa = newCompressionKappa;
        ++result.substeps;
        fractionDone += fractionStep;
        if (fractionDone < 0.999999999) {
            continue;
        }
        break;
    }

    result.state[0] = currentTensionKappa;
    result.state[1] = currentCompressionKappa;
    for (int i = 0; i < 6; ++i) {
        result.state[i + 2] = currentPlasticStrain[i];
        result.state[i + 10] = currentTotalStrain[i];
        result.state[i + 20] = result.effectiveStress[i];
    }
    result.state[8] = lookup(parameters, 1, currentTensionKappa).damage;
    result.state[9] = lookup(parameters, 2, currentCompressionKappa).damage;
    result.state[19] = stressWeight(updatedPrincipalStress[0], updatedPrincipalStress[1], updatedPrincipalStress[2]);
    return result;
}

} // namespace cdp::detail
