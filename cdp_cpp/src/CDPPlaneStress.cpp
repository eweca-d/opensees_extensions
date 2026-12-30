#include "CDPInternal.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cdp {
namespace {

struct PlaneEvaluation {
    detail::UpdateResult update;
    detail::CombinedStress combined;
    bool failed = false;
};

PlaneEvaluation evaluate(const Parameters& parameters, const Vector6& strainIncrement, const State& oldState,
                         double oldViscousTensionDamage, double oldViscousCompressionDamage, double timeIncrement)
{
    PlaneEvaluation evaluation;
    Vector6 increment = strainIncrement;
    increment[2] = -parameters.poissonRatio / (1.0 - parameters.poissonRatio) * (increment[0] + increment[1]);
    double oldOutOfPlaneStrain = 0.0;
    double oldOutOfPlaneStress = 0.0;
    for (int iteration = 0; iteration < 40; ++iteration) {
        evaluation.update = detail::update(parameters, increment, oldState);
        if (evaluation.update.failed) {
            evaluation.failed = true;
            return evaluation;
        }
        evaluation.combined = detail::combineStress(parameters, evaluation.update.effectiveStress, evaluation.update.state,
            oldViscousTensionDamage, oldViscousCompressionDamage, timeIncrement);
        const double outOfPlaneStress = evaluation.combined.stress[2];
        const double scale = std::max({std::abs(evaluation.combined.stress[0]), std::abs(evaluation.combined.stress[1]),
                                       std::abs(evaluation.combined.stress[3]), parameters.initialTensileStrength});
        if (std::abs(outOfPlaneStress) <= 1.0e-11 * scale) {
            return evaluation;
        }
        Matrix66 fullTangent{};
        bool analytic = false;
        if (evaluation.update.substeps == 1 && !parameters.finiteDifferenceTangent) {
            analytic = detail::tangent(parameters, evaluation.update, oldState, oldViscousTensionDamage,
                oldViscousCompressionDamage, timeIncrement, evaluation.combined.viscousFactor, fullTangent);
        }
        double derivative;
        if (analytic) {
            derivative = fullTangent[2][2];
        } else if (iteration > 0 && std::abs(increment[2] - oldOutOfPlaneStrain) > 1.0e-300) {
            derivative = (outOfPlaneStress - oldOutOfPlaneStress) / (increment[2] - oldOutOfPlaneStrain);
        } else {
            const double nu = parameters.poissonRatio;
            derivative = (1.0 - evaluation.update.state[18]) * parameters.youngsModulus * (1.0 - nu)
                / ((1.0 + nu) * (1.0 - 2.0 * nu));
        }
        if (std::abs(derivative) < 1.0e-12 * parameters.youngsModulus) {
            derivative = 1.0e-12 * parameters.youngsModulus;
        }
        oldOutOfPlaneStrain = increment[2];
        oldOutOfPlaneStress = outOfPlaneStress;
        increment[2] -= outOfPlaneStress / derivative;
    }

    const double elasticEstimate = -parameters.poissonRatio / (1.0 - parameters.poissonRatio) * (increment[0] + increment[1]);
    double bestTensionStrain = elasticEstimate;
    double bestCompressionStrain = elasticEstimate;
    double negativeValue = 0.0;
    double positiveValue = 0.0;
    bool haveNegative = false;
    bool havePositive = false;
    auto evaluateResidual = [&](double strain33, double& residual) {
        increment[2] = strain33;
        evaluation.update = detail::update(parameters, increment, oldState);
        if (evaluation.update.failed) {
            evaluation.failed = true;
            return false;
        }
        evaluation.combined = detail::combineStress(parameters, evaluation.update.effectiveStress, evaluation.update.state,
            oldViscousTensionDamage, oldViscousCompressionDamage, timeIncrement);
        residual = evaluation.combined.stress[2];
        const double scale = std::max({std::abs(evaluation.combined.stress[0]), std::abs(evaluation.combined.stress[1]),
                                       std::abs(evaluation.combined.stress[3]), parameters.initialTensileStrength});
        return std::abs(residual) <= 1.0e-11 * scale;
    };

    double value = 0.0;
    if (evaluateResidual(elasticEstimate, value)) {
        return evaluation;
    }
    if (evaluation.failed) {
        return evaluation;
    }
    if (value < 0.0) {
        haveNegative = true;
        bestCompressionStrain = elasticEstimate;
        negativeValue = value;
    } else {
        havePositive = true;
        bestTensionStrain = elasticEstimate;
        positiveValue = value;
    }
    if (evaluateResidual(0.0, value)) {
        return evaluation;
    }
    if (evaluation.failed) {
        return evaluation;
    }
    if (value < 0.0) {
        haveNegative = true;
        bestCompressionStrain = 0.0;
        negativeValue = value;
    } else {
        havePositive = true;
        bestTensionStrain = 0.0;
        positiveValue = value;
    }

    double span = std::max({1.0e-6, std::abs(increment[0]), std::abs(increment[1]), std::abs(elasticEstimate)});
    for (int expansion = 0; expansion < 40 && !(haveNegative && havePositive); ++expansion) {
        for (int side = -1; side <= 1; side += 2) {
            const double trial = elasticEstimate + side * span;
            if (evaluateResidual(trial, value)) {
                return evaluation;
            }
            if (evaluation.failed) {
                return evaluation;
            }
            if (value < 0.0) {
                if (!haveNegative || std::abs(trial - elasticEstimate) < std::abs(bestCompressionStrain - elasticEstimate)) {
                    haveNegative = true;
                    bestCompressionStrain = trial;
                    negativeValue = value;
                }
            } else {
                if (!havePositive || std::abs(trial - elasticEstimate) < std::abs(bestTensionStrain - elasticEstimate)) {
                    havePositive = true;
                    bestTensionStrain = trial;
                    positiveValue = value;
                }
            }
            if (haveNegative && havePositive) {
                break;
            }
        }
        span *= 2.0;
    }
    if (!haveNegative || !havePositive) {
        evaluation.failed = true;
        return evaluation;
    }

    double lo, hi, flo;
    if (bestCompressionStrain < bestTensionStrain) {
        lo = bestCompressionStrain;
        flo = negativeValue;
        hi = bestTensionStrain;
    } else {
        lo = bestTensionStrain;
        flo = positiveValue;
        hi = bestCompressionStrain;
    }
    for (int iteration = 0; iteration < 80; ++iteration) {
        const double mid = 0.5 * (lo + hi);
        if (evaluateResidual(mid, value)) {
            return evaluation;
        }
        if (evaluation.failed) {
            return evaluation;
        }
        if (flo * value <= 0.0) {
            hi = mid;
        } else {
            lo = mid;
            flo = value;
        }
    }
    evaluation.failed = true;
    return evaluation;
}

Matrix33 elasticTangent(const Parameters& parameters, double factor)
{
    const Matrix33 elastic = elasticPlaneStressTangent(parameters);
    Matrix33 result{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            result[i][j] = factor * elastic[i][j];
        }
    }
    return result;
}

StepResult compute(const Parameters& parameters, const Vector3& strainIncrement, const State& oldState, double timeIncrement)
{
    StepResult result;
    result.initialTangent = elasticPlaneStressTangent(parameters);
    const double oldViscousTensionDamage = oldState[16];
    const double oldViscousCompressionDamage = oldState[17];
    Vector6 increment{strainIncrement[0], strainIncrement[1], 0.0, strainIncrement[2], 0.0, 0.0};
    PlaneEvaluation evaluation = evaluate(parameters, increment, oldState, oldViscousTensionDamage, oldViscousCompressionDamage, timeIncrement);
    if (evaluation.failed) {
        result.suggestedTimeFactor = 0.25;
        result.tangent = result.initialTangent;
        result.state = oldState;
        return result;
    }

    State& state = evaluation.update.state;
    state[16] = evaluation.combined.tensionDamage;
    state[17] = evaluation.combined.compressionDamage;
    const double st = 1.0 - parameters.tensionRecovery * state[19];
    const double sc = 1.0 - parameters.compressionRecovery * (1.0 - state[19]);
    const double degradation = 1.0 - (1.0 - st * state[17]) * (1.0 - sc * state[16]);
    state[18] = degradation;
    state[26] = static_cast<double>(evaluation.update.substeps);
    result.state = state;
    result.substeps = evaluation.update.substeps;
    result.stress = {evaluation.combined.stress[0], evaluation.combined.stress[1], evaluation.combined.stress[3]};

    Matrix66 fullTangent{};
    bool analytic = false;
    if (evaluation.update.substeps == 1 && !parameters.finiteDifferenceTangent) {
        analytic = detail::tangent(parameters, evaluation.update, oldState, oldViscousTensionDamage,
            oldViscousCompressionDamage, timeIncrement, evaluation.combined.viscousFactor, fullTangent);
    }
    if (analytic) {
        for (int i = 0; i < 6; ++i) {
            for (int j = 0; j < 6; ++j) {
                if (i != 2 && j != 2) {
                    fullTangent[i][j] -= fullTangent[i][2] * fullTangent[2][j] / fullTangent[2][2];
                }
            }
        }
        constexpr std::array<int, 3> internal{0, 1, 3};
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                result.tangent[i][j] = fullTangent[internal[i]][internal[j]];
            }
        }
        return result;
    }

    double maximumIncrement = 0.0;
    for (double component : strainIncrement) {
        maximumIncrement = std::max(maximumIncrement, std::abs(component));
    }
    double perturbation = std::max(1.0e-4 * parameters.initialTensileStrength / parameters.youngsModulus, 1.0e-9);
    if (perturbation > 1.0e-2 * maximumIncrement && maximumIncrement > 0.0 && 1.0e-2 * maximumIncrement > 1.0e-9) {
        perturbation = 1.0e-2 * maximumIncrement;
    }
    constexpr std::array<int, 3> internal{0, 1, 3};
    for (int column = 0; column < 3; ++column) {
        Vector6 plus = increment;
        plus[internal[column]] += perturbation;
        const PlaneEvaluation positive = evaluate(parameters, plus, oldState, oldViscousTensionDamage,
            oldViscousCompressionDamage, timeIncrement);
        if (positive.failed) {
            result.tangent = elasticTangent(parameters, std::max(1.0 - degradation, 1.0e-4));
            return result;
        }
        Vector6 minus = increment;
        minus[internal[column]] -= perturbation;
        const PlaneEvaluation negative = evaluate(parameters, minus, oldState, oldViscousTensionDamage,
            oldViscousCompressionDamage, timeIncrement);
        if (negative.failed) {
            result.tangent = elasticTangent(parameters, std::max(1.0 - degradation, 1.0e-4));
            return result;
        }
        result.tangent[0][column] = (positive.combined.stress[0] - negative.combined.stress[0]) / (2.0 * perturbation);
        result.tangent[1][column] = (positive.combined.stress[1] - negative.combined.stress[1]) / (2.0 * perturbation);
        result.tangent[2][column] = (positive.combined.stress[3] - negative.combined.stress[3]) / (2.0 * perturbation);
    }
    return result;
}

} // namespace

int PlaneStressPoint::setTrialStrain(const Vector3& strain, double timeIncrement)
{
    const Vector3 increment{strain[0] - committedStrain_[0], strain[1] - committedStrain_[1], strain[2] - committedStrain_[2]};
    StepResult result = compute(parameters_, increment, committedState_, timeIncrement);
    if (result.suggestedTimeFactor < 1.0) {
        revertToLastCommit();
        return -1;
    }
    trialStrain_ = strain;
    trialResult_ = result;
    return 0;
}

} // namespace cdp
