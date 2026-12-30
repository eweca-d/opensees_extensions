#include "CDPInternal.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace cdp {
namespace {

constexpr std::size_t maximumTableRows = 400;

int propertyCount(double value, int minimum)
{
    return std::max(static_cast<int>(value + 0.5), minimum);
}

double interpolation(double x, const std::vector<double>& abscissae, const std::vector<double>& ordinates, double* slope = nullptr)
{
    if (slope != nullptr) {
        *slope = 0.0;
    }
    const int count = static_cast<int>(abscissae.size());
    if (count <= 1) {
        return ordinates.front();
    }
    if (x <= abscissae.front()) {
        return ordinates.front();
    }
    if (x >= abscissae.back()) {
        return ordinates.back();
    }
    for (int i = 0; i < count - 1; ++i) {
        if (x >= abscissae[i] && x <= abscissae[i + 1]) {
            if (abscissae[i + 1] == abscissae[i]) {
                return ordinates[i];
            }
            const double localSlope = (ordinates[i + 1] - ordinates[i]) / (abscissae[i + 1] - abscissae[i]);
            if (slope != nullptr) {
                *slope = localSlope;
            }
            return ordinates[i] + localSlope * (x - abscissae[i]);
        }
    }
    return ordinates.back();
}

Table mergeNodes(const std::vector<double>& stress, const std::vector<double>& strain,
                 const std::vector<double>& damageStrain, const std::vector<double>& damage,
                 double youngsModulus)
{
    std::vector<double> nodes = strain;
    for (std::size_t i = 0; i < damageStrain.size(); ++i) {
        if (damageStrain[i] > strain.front() && damageStrain[i] < strain.back()) {
            nodes.push_back(damageStrain[i]);
        }
    }
    for (std::size_t i = 1; i < nodes.size(); ++i) {
        const double value = nodes[i];
        std::size_t j = i;
        while (j > 0 && nodes[j - 1] > value) {
            nodes[j] = nodes[j - 1];
            --j;
        }
        nodes[j] = value;
    }
    std::size_t uniqueCount = 1;
    for (std::size_t i = 1; i < nodes.size(); ++i) {
        if (nodes[i] > nodes[uniqueCount - 1] * (1.0 + 1.0e-12) + 1.0e-300) {
            nodes[uniqueCount++] = nodes[i];
        }
    }
    nodes.resize(uniqueCount);
    if (nodes.size() > maximumTableRows) {
        throw std::invalid_argument("CDPConcrete: merged table exceeds 400 rows");
    }

    Table table;
    table.rows.reserve(nodes.size());
    for (double node : nodes) {
        const double nodeStress = interpolation(node, strain, stress);
        const double nodeDamage = std::clamp(interpolation(node, damageStrain, damage), 0.0, 0.99);
        table.rows.push_back({node, nodeStress, nodeDamage,
                              node - nodeDamage / (1.0 - nodeDamage) * nodeStress / youngsModulus});
    }
    for (std::size_t i = 1; i < table.rows.size(); ++i) {
        table.rows[i].kappa = std::max(table.rows[i].kappa, table.rows[i - 1].kappa);
    }
    return table;
}

void jacobi3(const Matrix33& input, Vector3& values, Matrix33& vectors)
{
    Matrix33 a = input;
    vectors = {};
    for (int i = 0; i < 3; ++i) {
        vectors[i][i] = 1.0;
    }
    constexpr std::array<int, 3> pIndices{0, 0, 1};
    constexpr std::array<int, 3> qIndices{1, 2, 2};
    for (int sweep = 0; sweep < 60; ++sweep) {
        const double off = std::abs(a[0][1]) + std::abs(a[0][2]) + std::abs(a[1][2]);
        const double scale = std::max({std::abs(a[0][0]), std::abs(a[1][1]), std::abs(a[2][2]), 1.0e-300});
        if (off < 1.0e-13 * scale) {
            break;
        }
        for (int k = 0; k < 3; ++k) {
            const int p = pIndices[k];
            const int q = qIndices[k];
            if (std::abs(a[p][q]) <= 1.0e-300) {
                continue;
            }
            const double theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
            const double t = theta >= 0.0
                ? 1.0 / (theta + std::sqrt(theta * theta + 1.0))
                : -1.0 / (-theta + std::sqrt(theta * theta + 1.0));
            const double c = 1.0 / std::sqrt(t * t + 1.0);
            const double s = t * c;
            const double tau = s / (1.0 + c);
            const double apq = a[p][q];
            const double app = a[p][p];
            const double aqq = a[q][q];
            a[p][p] = app - t * apq;
            a[q][q] = aqq + t * apq;
            a[p][q] = 0.0;
            a[q][p] = 0.0;
            for (int i = 0; i < 3; ++i) {
                if (i != p && i != q) {
                    const double akp = a[i][p];
                    const double akq = a[i][q];
                    a[i][p] = akp - s * (akq + tau * akp);
                    a[p][i] = a[i][p];
                    a[i][q] = akq + s * (akp - tau * akq);
                    a[q][i] = a[i][q];
                }
            }
            for (int i = 0; i < 3; ++i) {
                const double vkp = vectors[i][p];
                const double vkq = vectors[i][q];
                vectors[i][p] = vkp - s * (vkq + tau * vkp);
                vectors[i][q] = vkq + s * (vkp - tau * vkq);
            }
        }
    }
    for (int i = 0; i < 3; ++i) {
        values[i] = a[i][i];
    }
}

void sortDescending(Vector3& values, Matrix33& vectors)
{
    for (int i = 0; i < 2; ++i) {
        int largest = i;
        for (int j = i + 1; j < 3; ++j) {
            if (values[j] > values[largest]) {
                largest = j;
            }
        }
        if (largest != i) {
            std::swap(values[i], values[largest]);
            for (int j = 0; j < 3; ++j) {
                std::swap(vectors[j][i], vectors[j][largest]);
            }
        }
    }
}

} // namespace

namespace detail {

void principalStresses(const Vector6& stress, Vector3& values, Matrix33& vectors)
{
    const Matrix33 tensor{{{stress[0], stress[3], stress[5]},
                           {stress[3], stress[1], stress[4]},
                           {stress[5], stress[4], stress[2]}}};
    jacobi3(tensor, values, vectors);
    sortDescending(values, vectors);
}

} // namespace detail

Parameters parseParameters(const std::vector<double>& properties, double characteristicLength)
{
    if (properties.size() < 14) {
        throw std::invalid_argument("CDPConcrete: at least 14 material properties are required");
    }
    Parameters parameters;
    parameters.youngsModulus = properties[0];
    parameters.poissonRatio = properties[1];
    const double dilationDegrees = std::clamp(properties[2], 0.0, 89.9);
    parameters.dilationAngle = dilationDegrees * 3.14159265358979 / 180.0;
    parameters.tanDilationAngle = std::tan(parameters.dilationAngle);
    parameters.eccentricity = properties[3] <= 0.0 || properties[3] > 1.0 ? 0.1 : properties[3];
    const double biaxialRatio = properties[4] <= 1.0 ? 1.16 : properties[4];
    const double kc = properties[5] <= 0.5 || properties[5] > 1.0 ? 2.0 / 3.0 : properties[5];
    parameters.alpha = (biaxialRatio - 1.0) / (2.0 * biaxialRatio - 1.0);
    parameters.gamma = 3.0 * (1.0 - kc) / (2.0 * kc - 1.0);
    parameters.viscosity = std::max(properties[6], 0.0);
    parameters.tensionRecovery = properties[7] < 0.0 || properties[7] > 1.0 ? 0.0 : properties[7];
    parameters.compressionRecovery = properties[8] < 0.0 || properties[8] > 1.0 ? 1.0 : properties[8];
    parameters.tensionType = std::max(static_cast<int>(properties[9] + 0.5), 0) % 10;
    parameters.bulkModulus = parameters.youngsModulus / (3.0 * (1.0 - 2.0 * parameters.poissonRatio));
    parameters.shearModulus = parameters.youngsModulus / (2.0 * (1.0 + parameters.poissonRatio));

    int tensionRows = propertyCount(properties[10], 1);
    int compressionRows = propertyCount(properties[11], 1);
    const int suppliedTensionDamageRows = propertyCount(properties[12], 0);
    const int suppliedCompressionDamageRows = propertyCount(properties[13], 0);
    int tensionDamageRows = suppliedTensionDamageRows;
    int compressionDamageRows = suppliedCompressionDamageRows;
    if (std::max({tensionRows, compressionRows, tensionDamageRows, compressionDamageRows}) > static_cast<int>(maximumTableRows)) {
        throw std::invalid_argument("CDPConcrete: a material table exceeds 400 rows");
    }
    const long long requiredProperties = 14LL + 2LL * (tensionRows + compressionRows + tensionDamageRows + compressionDamageRows);
    if (static_cast<long long>(properties.size()) < requiredProperties) {
        throw std::invalid_argument("CDPConcrete: insufficient properties for the declared table rows");
    }

    std::size_t offset = 14;
    std::vector<double> tensionStress(tensionRows), tensionStrain(tensionRows);
    for (int i = 0; i < tensionRows; ++i) {
        tensionStress[i] = properties[offset++];
        tensionStrain[i] = properties[offset++];
    }
    std::vector<double> compressionStress(compressionRows), compressionStrain(compressionRows);
    for (int i = 0; i < compressionRows; ++i) {
        compressionStress[i] = properties[offset++];
        compressionStrain[i] = properties[offset++];
    }
    std::vector<double> tensionDamageStrain, tensionDamage;
    if (tensionDamageRows > 0) {
        tensionDamageStrain.resize(tensionDamageRows);
        tensionDamage.resize(tensionDamageRows);
        for (int i = 0; i < tensionDamageRows; ++i) {
            tensionDamage[i] = properties[offset++];
            tensionDamageStrain[i] = properties[offset++];
        }
    } else {
        tensionDamageRows = 2;
        tensionDamageStrain = {0.0, 1.0e10};
        tensionDamage = {0.0, 0.0};
    }
    std::vector<double> compressionDamageStrain, compressionDamage;
    if (compressionDamageRows > 0) {
        compressionDamageStrain.resize(compressionDamageRows);
        compressionDamage.resize(compressionDamageRows);
        for (int i = 0; i < compressionDamageRows; ++i) {
            compressionDamage[i] = properties[offset++];
            compressionDamageStrain[i] = properties[offset++];
        }
    } else {
        compressionDamageRows = 2;
        compressionDamageStrain = {0.0, 1.0e10};
        compressionDamage = {0.0, 0.0};
    }
    if (properties.size() > offset) {
        parameters.finiteDifferenceTangent = properties[offset] > 0.5;
    }
    if (parameters.tensionType == 1 && characteristicLength > 1.0e-12) {
        for (double& strain : tensionStrain) {
            strain /= characteristicLength;
        }
        if (suppliedTensionDamageRows > 0) {
            for (double& strain : tensionDamageStrain) {
                strain /= characteristicLength;
            }
        }
    }
    parameters.tables[0] = mergeNodes(tensionStress, tensionStrain, tensionDamageStrain, tensionDamage, parameters.youngsModulus);
    parameters.tables[1] = mergeNodes(compressionStress, compressionStrain, compressionDamageStrain, compressionDamage, parameters.youngsModulus);
    parameters.rowCounts = {static_cast<int>(parameters.tables[0].rows.size()),
                            static_cast<int>(parameters.tables[1].rows.size()),
                            tensionDamageRows, compressionDamageRows};
    parameters.initialTensileStrength = tensionStress.front();
    if (parameters.initialTensileStrength <= 0.0) {
        parameters.initialTensileStrength = 1.0e-3 * parameters.youngsModulus;
    }
    return parameters;
}

namespace detail {

double interpolate(double x, const std::vector<double>& xTable, const std::vector<double>& yTable)
{
    return interpolation(x, xTable, yTable);
}

Lookup lookup(const Parameters& parameters, int sense, double kappa)
{
    const Table& table = parameters.tables[sense - 1];
    const auto& rows = table.rows;
    Lookup result;
    if (kappa <= rows.front().kappa) {
        result.damage = rows.front().damage;
        result.effectiveStress = rows.front().stress / (1.0 - result.damage);
        return result;
    }
    if (kappa >= rows.back().kappa) {
        result.damage = rows.back().damage;
        result.effectiveStress = rows.back().stress / (1.0 - result.damage);
        return result;
    }
    std::size_t segment = 0;
    for (std::size_t i = 0; i + 1 < rows.size(); ++i) {
        if (kappa >= rows[i].kappa && kappa <= rows[i + 1].kappa) {
            segment = i;
            break;
        }
    }
    const TableRow& lower = rows[segment];
    const TableRow& upper = rows[segment + 1];
    if (upper.kappa <= lower.kappa || upper.strain <= lower.strain) {
        result.damage = lower.damage;
        result.effectiveStress = lower.stress / (1.0 - lower.damage);
        return result;
    }
    const double stressSlope = (upper.stress - lower.stress) / (upper.strain - lower.strain);
    const double damageSlope = (upper.damage - lower.damage) / (upper.strain - lower.strain);
    double lo = lower.strain;
    double hi = upper.strain;
    double strain = lower.strain + (upper.strain - lower.strain) * (kappa - lower.kappa) / (upper.kappa - lower.kappa);
    for (int iteration = 0; iteration < 60; ++iteration) {
        const double stress = lower.stress + stressSlope * (strain - lower.strain);
        const double damage = lower.damage + damageSlope * (strain - lower.strain);
        const double remaining = 1.0 - damage;
        const double g = strain - damage * stress / (remaining * parameters.youngsModulus) - kappa;
        if (std::abs(g) <= 1.0e-14 * std::max(std::abs(kappa), upper.strain)) {
            break;
        }
        const double derivative = 1.0 - (damageSlope * stress * remaining + damage * stressSlope * remaining + damage * stress * damageSlope)
            / (remaining * remaining * parameters.youngsModulus);
        if (g > 0.0) {
            hi = strain;
        } else {
            lo = strain;
        }
        strain = derivative > 1.0e-12 ? strain - g / derivative : 0.5 * (lo + hi);
        if (strain <= lo || strain >= hi) {
            strain = 0.5 * (lo + hi);
        }
    }
    const double stress = lower.stress + stressSlope * (strain - lower.strain);
    const double damage = lower.damage + damageSlope * (strain - lower.strain);
    const double remaining = 1.0 - damage;
    const double derivative = 1.0 - (damageSlope * stress * remaining + damage * stressSlope * remaining + damage * stress * damageSlope)
        / (remaining * remaining * parameters.youngsModulus);
    result.damage = damage;
    result.effectiveStress = stress / remaining;
    if (derivative > 1.0e-12) {
        result.effectiveStressSlope = (stressSlope * remaining + stress * damageSlope) / (remaining * remaining) / derivative;
        result.damageSlope = damageSlope / derivative;
    }
    return result;
}

double yieldFunction(const Parameters& parameters, double p, double q, double maximumStress, double tensionKappa, double compressionKappa)
{
    const double tensionStrength = std::max(lookup(parameters, 1, tensionKappa).effectiveStress, 1.0e-8);
    const double compressionStrength = lookup(parameters, 2, compressionKappa).effectiveStress;
    const double beta = compressionStrength / tensionStrength * (1.0 - parameters.alpha) - (1.0 + parameters.alpha);
    return (q - 3.0 * parameters.alpha * p + beta * std::max(maximumStress, 0.0)
            - parameters.gamma * std::max(-maximumStress, 0.0)) / (1.0 - parameters.alpha) - compressionStrength;
}

double stressWeight(double s1, double s2, double s3)
{
    const double numerator = std::max(s1, 0.0) + std::max(s2, 0.0) + std::max(s3, 0.0);
    const double denominator = std::abs(s1) + std::abs(s2) + std::abs(s3);
    return denominator < 1.0e-10 ? 0.0 : numerator / denominator;
}

void stressFromStrain(const Parameters& parameters, const Vector6& strain, Vector6& stress)
{
    const double nu = parameters.poissonRatio;
    const double factor = parameters.youngsModulus / ((1.0 + nu) * (1.0 - 2.0 * nu));
    stress[0] = factor * ((1.0 - nu) * strain[0] + nu * strain[1] + nu * strain[2]);
    stress[1] = factor * (nu * strain[0] + (1.0 - nu) * strain[1] + nu * strain[2]);
    stress[2] = factor * (nu * strain[0] + nu * strain[1] + (1.0 - nu) * strain[2]);
    for (int i = 3; i < 6; ++i) {
        stress[i] = factor * ((1.0 - 2.0 * nu) / 2.0) * strain[i];
    }
}

void strainFromStress(const Parameters& parameters, const Vector6& stress, Vector6& strain)
{
    const double E = parameters.youngsModulus;
    const double nu = parameters.poissonRatio;
    strain[0] = (stress[0] - nu * stress[1] - nu * stress[2]) / E;
    strain[1] = (-nu * stress[0] + stress[1] - nu * stress[2]) / E;
    strain[2] = (-nu * stress[0] - nu * stress[1] + stress[2]) / E;
    for (int i = 3; i < 6; ++i) {
        strain[i] = 2.0 * (1.0 + nu) * stress[i] / E;
    }
}

Matrix66 elasticMatrix(const Parameters& parameters)
{
    Matrix66 matrix{};
    const double nu = parameters.poissonRatio;
    const double factor = parameters.youngsModulus / ((1.0 + nu) * (1.0 - 2.0 * nu));
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            matrix[i][j] = factor * nu;
        }
        matrix[i][i] = factor * (1.0 - nu);
        matrix[i + 3][i + 3] = factor * (1.0 - 2.0 * nu) / 2.0;
    }
    return matrix;
}

void mapStress(const Vector6& stress, bool planeStress, Vector6& mapped)
{
    mapped = {};
    mapped[0] = stress[0];
    mapped[1] = stress[1];
    if (planeStress) {
        mapped[2] = stress[3];
    } else {
        mapped[2] = stress[2];
        mapped[3] = stress[3];
        mapped[4] = stress[5];
        mapped[5] = stress[4];
    }
}

CombinedStress combineStress(const Parameters& parameters, const Vector6& effectiveStress, const State& state,
                             double oldViscousTensionDamage, double oldViscousCompressionDamage, double timeIncrement)
{
    CombinedStress result;
    if (parameters.viscosity > 0.0) {
        result.viscousFactor = timeIncrement / (parameters.viscosity + timeIncrement);
        result.tensionDamage = (1.0 - result.viscousFactor) * oldViscousTensionDamage + result.viscousFactor * state[8];
        result.compressionDamage = (1.0 - result.viscousFactor) * oldViscousCompressionDamage + result.viscousFactor * state[9];
        result.tensionDamage = std::max(result.tensionDamage, oldViscousTensionDamage);
        result.compressionDamage = std::max(result.compressionDamage, oldViscousCompressionDamage);
    } else {
        result.tensionDamage = state[8];
        result.compressionDamage = state[9];
    }
    const double st = 1.0 - parameters.tensionRecovery * state[19];
    const double sc = 1.0 - parameters.compressionRecovery * (1.0 - state[19]);
    const double degradation = 1.0 - (1.0 - st * result.compressionDamage) * (1.0 - sc * result.tensionDamage);
    for (int i = 0; i < 6; ++i) {
        result.stress[i] = (1.0 - degradation) * effectiveStress[i];
    }
    return result;
}

} // namespace detail

Matrix33 elasticPlaneStressTangent(const Parameters& parameters)
{
    if (parameters.youngsModulus == 0.0) {
        return {};
    }
    const Matrix66 elastic = detail::elasticMatrix(parameters);
    Matrix33 tangent{};
    constexpr std::array<int, 3> components{0, 1, 3};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            const int row = components[i];
            const int column = components[j];
            tangent[i][j] = elastic[row][column] - elastic[row][2] * elastic[2][column] / elastic[2][2];
        }
    }
    return tangent;
}

Vector3 principalStresses(const Vector6& stress)
{
    Vector3 principal;
    Matrix33 vectors;
    detail::principalStresses(stress, principal, vectors);
    return principal;
}

Vector3 principalStrains(const Vector6& engineeringStrain)
{
    Vector6 stressMetric = engineeringStrain;
    for (int i = 3; i < 6; ++i) {
        stressMetric[i] *= 0.5;
    }
    return principalStresses(stressMetric);
}

PlaneStressPoint::PlaneStressPoint()
    : initialTangent_(elasticPlaneStressTangent(parameters_))
{
}

PlaneStressPoint::PlaneStressPoint(std::vector<double> properties, double characteristicLength)
    : properties_(std::move(properties)),
      characteristicLength_(characteristicLength),
      parameters_(parseParameters(properties_, characteristicLength_)),
      initialTangent_(elasticPlaneStressTangent(parameters_))
{
    revertToStart();
}

void PlaneStressPoint::commitState()
{
    committedStrain_ = trialStrain_;
    committedState_ = trialResult_.state;
    committedResult_ = trialResult_;
}

void PlaneStressPoint::revertToLastCommit()
{
    trialStrain_ = committedStrain_;
    trialResult_ = committedResult_;
}

void PlaneStressPoint::revertToStart()
{
    committedStrain_ = {};
    trialStrain_ = {};
    committedState_ = {};
    committedResult_ = {};
    trialResult_ = {};
    committedResult_.initialTangent = initialTangent_;
    trialResult_.initialTangent = initialTangent_;
    committedResult_.tangent = initialTangent_;
    trialResult_.tangent = initialTangent_;
    if (parameters_.youngsModulus != 0.0 && setTrialStrain({}, 0.0) != 0) {
        throw std::runtime_error("CDPConcrete: failed to initialize the elastic state");
    }
    commitState();
}

} // namespace cdp
