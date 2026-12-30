#include "CDPInternal.h"

#include <algorithm>
#include <cmath>

namespace cdp::detail {

void symmetricDegeneracy(const Vector3& principalStress, double scale, Matrix33& stressDerivatives,
                         Vector3& tensionKappaDerivatives, Vector3& compressionKappaDerivatives)
{
    constexpr std::array<std::array<int, 3>, 6> permutations{{
        {0, 1, 2}, {1, 0, 2}, {0, 2, 1}, {2, 1, 0}, {1, 2, 0}, {2, 0, 1}
    }};
    const double tolerance = 1.0e-7 * scale;
    const bool equal12 = std::abs(principalStress[0] - principalStress[1]) <= tolerance;
    const bool equal23 = std::abs(principalStress[1] - principalStress[2]) <= tolerance;
    if (!equal12 && !equal23) {
        return;
    }
    const int permutationKind = equal12 && equal23 ? 6 : (equal12 ? 2 : 3);
    Matrix33 averagedStressDerivatives{};
    Vector3 averagedTensionKappa{};
    Vector3 averagedCompressionKappa{};
    int acceptedPermutations = 0;
    for (int k = 0; k < 6; ++k) {
        if (permutationKind == 6 || (permutationKind == 2 && (k == 0 || k == 1))
            || (permutationKind == 3 && (k == 0 || k == 2))) {
            ++acceptedPermutations;
            for (int a = 0; a < 3; ++a) {
                const int i = permutations[k][a];
                averagedTensionKappa[a] += tensionKappaDerivatives[i];
                averagedCompressionKappa[a] += compressionKappaDerivatives[i];
                for (int b = 0; b < 3; ++b) {
                    averagedStressDerivatives[a][b] += stressDerivatives[i][permutations[k][b]];
                }
            }
        }
    }
    for (int a = 0; a < 3; ++a) {
        tensionKappaDerivatives[a] = averagedTensionKappa[a] / acceptedPermutations;
        compressionKappaDerivatives[a] = averagedCompressionKappa[a] / acceptedPermutations;
        for (int b = 0; b < 3; ++b) {
            stressDerivatives[a][b] = averagedStressDerivatives[a][b] / acceptedPermutations;
        }
    }
}

bool tangent(const Parameters& parameters, const UpdateResult& updateResult, const State& oldState,
             double oldViscousTensionDamage, double oldViscousCompressionDamage, double /* timeIncrement */,
             double viscousFactor, Matrix66& result)
{
    const Vector3& trialPrincipalStress = updateResult.trialPrincipalStress;
    const Matrix33& eigenvectors = updateResult.eigenvectors;
    const State& newState = updateResult.state;
    const Vector6& effectiveStress = updateResult.effectiveStress;
    Matrix33 principalDerivatives{};
    Vector3 tensionKappaDerivatives{};
    Vector3 compressionKappaDerivatives{};
    Vector3 principalStress{};

    if (updateResult.plastic == 1) {
        const ResidualData data = residual(parameters, updateResult.returnSolution, trialPrincipalStress, oldState[0], oldState[1]);
        const auto& dR = data.derivatives;
        const double determinant = dR[0][0] * dR[1][1] - dR[0][1] * dR[1][0];
        if (std::abs(determinant) < 1.0e-30) {
            return false;
        }
        Matrix23 implicitDerivatives{};
        for (int j = 0; j < 3; ++j) {
            const double rhs1 = -dR[0][2 + j];
            const double rhs2 = -dR[1][2 + j];
            implicitDerivatives[0][j] = (dR[1][1] * rhs1 - dR[0][1] * rhs2) / determinant;
            implicitDerivatives[1][j] = (-dR[1][0] * rhs1 + dR[0][0] * rhs2) / determinant;
        }
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                principalDerivatives[i][j] = data.stressDerivatives[i][2 + j]
                    + data.stressDerivatives[i][0] * implicitDerivatives[0][j]
                    + data.stressDerivatives[i][1] * implicitDerivatives[1][j];
            }
        }
        for (int j = 0; j < 3; ++j) {
            tensionKappaDerivatives[j] = data.tensionKappaDerivatives[2 + j]
                + data.tensionKappaDerivatives[0] * implicitDerivatives[0][j]
                + data.tensionKappaDerivatives[1] * implicitDerivatives[1][j];
            compressionKappaDerivatives[j] = data.compressionKappaDerivatives[2 + j]
                + data.compressionKappaDerivatives[0] * implicitDerivatives[0][j]
                + data.compressionKappaDerivatives[1] * implicitDerivatives[1][j];
        }
        principalStress = data.principalStress;
    } else {
        principalStress = trialPrincipalStress;
        for (int i = 0; i < 3; ++i) {
            principalDerivatives[i][i] = 1.0;
        }
    }

    double scale = std::max({std::abs(trialPrincipalStress[0]), std::abs(trialPrincipalStress[2]), 1.0e-300});
    symmetricDegeneracy(trialPrincipalStress, scale, principalDerivatives, tensionKappaDerivatives, compressionKappaDerivatives);

    const Lookup tensionLookup = lookup(parameters, 1, newState[0]);
    const Lookup compressionLookup = lookup(parameters, 2, newState[1]);
    double viscousTensionDamage = tensionLookup.damage;
    double viscousCompressionDamage = compressionLookup.damage;
    double tensionDamageFactor = 1.0;
    double compressionDamageFactor = 1.0;
    if (parameters.viscosity > 0.0) {
        viscousTensionDamage = (1.0 - viscousFactor) * oldViscousTensionDamage + viscousFactor * tensionLookup.damage;
        viscousCompressionDamage = (1.0 - viscousFactor) * oldViscousCompressionDamage + viscousFactor * compressionLookup.damage;
        tensionDamageFactor = viscousFactor;
        compressionDamageFactor = viscousFactor;
        if (viscousTensionDamage < oldViscousTensionDamage) {
            viscousTensionDamage = oldViscousTensionDamage;
            tensionDamageFactor = 0.0;
        }
        if (viscousCompressionDamage < oldViscousCompressionDamage) {
            viscousCompressionDamage = oldViscousCompressionDamage;
            compressionDamageFactor = 0.0;
        }
    }

    const double denominator = std::abs(principalStress[0]) + std::abs(principalStress[1]) + std::abs(principalStress[2]);
    Vector3 weightDerivatives{};
    double weight = 0.0;
    if (denominator >= 1.0e-10) {
        const double numerator = std::max(principalStress[0], 0.0) + std::max(principalStress[1], 0.0) + std::max(principalStress[2], 0.0);
        weight = numerator / denominator;
        for (int i = 0; i < 3; ++i) {
            if (principalStress[i] > 0.0) {
                weightDerivatives[i] = (denominator - numerator) / std::pow(denominator, 2);
            } else if (principalStress[i] < 0.0) {
                weightDerivatives[i] = numerator / std::pow(denominator, 2);
            }
        }
    }
    Vector3 weightStrainDerivatives{};
    for (int j = 0; j < 3; ++j) {
        for (int i = 0; i < 3; ++i) {
            weightStrainDerivatives[j] += weightDerivatives[i] * principalDerivatives[i][j];
        }
    }
    const double st = 1.0 - parameters.tensionRecovery * weight;
    const double sc = 1.0 - parameters.compressionRecovery * (1.0 - weight);
    const double A = 1.0 - st * viscousCompressionDamage;
    const double B = 1.0 - sc * viscousTensionDamage;
    const double degradation = 1.0 - A * B;
    const double partialTension = A * sc;
    const double partialCompression = st * B;
    const double partialWeight = -(parameters.tensionRecovery * viscousCompressionDamage * B
        - parameters.compressionRecovery * viscousTensionDamage * A);
    Vector3 damagePrincipalDerivatives{};
    for (int j = 0; j < 3; ++j) {
        damagePrincipalDerivatives[j] = partialTension * tensionDamageFactor * tensionLookup.damageSlope * tensionKappaDerivatives[j]
            + partialCompression * compressionDamageFactor * compressionLookup.damageSlope * compressionKappaDerivatives[j]
            + partialWeight * weightStrainDerivatives[j];
    }

    const double sqrt2 = std::sqrt(2.0);
    std::array<std::array<double, 3>, 6> principalProjections{};
    for (int i = 0; i < 3; ++i) {
        Vector3 direction{};
        for (int k = 0; k < 3; ++k) {
            direction[k] = eigenvectors[k][i];
        }
        principalProjections[0][i] = direction[0] * direction[0];
        principalProjections[1][i] = direction[1] * direction[1];
        principalProjections[2][i] = direction[2] * direction[2];
        principalProjections[3][i] = sqrt2 * direction[0] * direction[1];
        principalProjections[4][i] = sqrt2 * direction[1] * direction[2];
        principalProjections[5][i] = sqrt2 * direction[0] * direction[2];
    }
    constexpr std::array<std::array<int, 2>, 3> pairs{{{0, 1}, {0, 2}, {1, 2}}};
    std::array<std::array<double, 3>, 6> shearProjections{};
    Vector3 rotationDerivatives{};
    for (int m = 0; m < 3; ++m) {
        const int ip = pairs[m][0];
        const int jp = pairs[m][1];
        Vector3 ni{}, nj{};
        for (int k = 0; k < 3; ++k) {
            ni[k] = eigenvectors[k][ip];
            nj[k] = eigenvectors[k][jp];
        }
        shearProjections[0][m] = ni[0] * nj[0];
        shearProjections[1][m] = ni[1] * nj[1];
        shearProjections[2][m] = ni[2] * nj[2];
        shearProjections[3][m] = sqrt2 * 0.5 * (ni[0] * nj[1] + ni[1] * nj[0]);
        shearProjections[4][m] = sqrt2 * 0.5 * (ni[1] * nj[2] + ni[2] * nj[1]);
        shearProjections[5][m] = sqrt2 * 0.5 * (ni[0] * nj[2] + ni[2] * nj[0]);
        if (std::abs(trialPrincipalStress[ip] - trialPrincipalStress[jp]) > 1.0e-7 * scale) {
            rotationDerivatives[m] = (principalStress[ip] - principalStress[jp])
                / (trialPrincipalStress[ip] - trialPrincipalStress[jp]);
        } else {
            rotationDerivatives[m] = 0.5 * (principalDerivatives[ip][ip] - principalDerivatives[ip][jp]
                + principalDerivatives[jp][jp] - principalDerivatives[jp][ip]);
        }
    }

    Matrix66 eigenTangent{};
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) {
            for (int ip = 0; ip < 3; ++ip) {
                for (int jp = 0; jp < 3; ++jp) {
                    eigenTangent[i][j] += principalDerivatives[ip][jp] * principalProjections[i][ip] * principalProjections[j][jp];
                }
            }
            for (int m = 0; m < 3; ++m) {
                eigenTangent[i][j] += 2.0 * rotationDerivatives[m] * shearProjections[i][m] * shearProjections[j][m];
            }
        }
    }
    const Matrix66 elastic = elasticMatrix(parameters);
    Matrix66 transformed{};
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) {
            transformed[i][j] = eigenTangent[i][j];
            if (j >= 3) {
                transformed[i][j] *= sqrt2;
            }
            if (i >= 3) {
                transformed[i][j] /= sqrt2;
            }
        }
    }
    Matrix66 effectiveTangent{};
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) {
            for (int k = 0; k < 6; ++k) {
                effectiveTangent[i][j] += transformed[i][k] * elastic[k][j];
            }
        }
    }
    Vector6 damagePrincipalStrain{};
    for (int m = 0; m < 6; ++m) {
        for (int j = 0; j < 3; ++j) {
            damagePrincipalStrain[m] += damagePrincipalDerivatives[j] * principalProjections[m][j];
        }
        if (m >= 3) {
            damagePrincipalStrain[m] *= sqrt2;
        }
    }
    Vector6 damageStrainDerivatives{};
    for (int k = 0; k < 6; ++k) {
        for (int m = 0; m < 6; ++m) {
            damageStrainDerivatives[k] += damagePrincipalStrain[m] * elastic[m][k];
        }
    }
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) {
            result[i][j] = (1.0 - degradation) * effectiveTangent[i][j] - effectiveStress[i] * damageStrainDerivatives[j];
        }
    }
    return true;
}

} // namespace cdp::detail
