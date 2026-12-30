#include "CDPConcreteMaterial.h"

#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <ID.h>
#include <Information.h>
#include <MaterialResponse.h>
#include <OPS_Globals.h>
#include <elementAPI.h>

#include <algorithm>
#include <cmath>
#include <exception>
#include <initializer_list>
#include <string>
#include <vector>

namespace {

constexpr int damageResponse = 5601;
constexpr int equivalentPlasticStrainResponse = 5602;
constexpr int stateResponse = 5603;
constexpr int viscousDamageResponse = 5604;
constexpr int stiffnessRecoveryResponse = 5605;
constexpr int principalStressResponse = 5606;
constexpr int principalStrainResponse = 5607;
constexpr int plasticStrainResponse = 5608;
constexpr int outOfPlaneStrainResponse = 5609;

Vector vectorOf(std::initializer_list<double> values)
{
    Vector result(static_cast<int>(values.size()));
    int index = 0;
    for (double value : values) {
        result(index++) = value;
    }
    return result;
}

Response* materialResponse(CDPConcreteMaterial* material, int id, int size, const char* name, OPS_Stream& output)
{
    if (id == damageResponse) {
        output.tag("NdMaterialOutput");
        output.attr("matType", material->getClassType());
        output.attr("matTag", material->getTag());
        output.tag("ResponseType", name);
        output.endTag();
    }
    Vector value(size);
    return new MaterialResponse(material, id, value);
}

} // namespace

void* OPS_CDPConcreteMaterial()
{
    int tag = 0;
    int count = 1;
    if (OPS_GetNumRemainingInputArgs() < 15 || OPS_GetIntInput(&count, &tag) < 0) {
        opserr << "Want: nDMaterial CDPConcrete tag? E? nu? psi? ecc? fb0/fc0? Kc? mu? wt? wc? itype? ntt? ntc? ntdt? ntdc? ...tables... <itang?>" << endln;
        return nullptr;
    }
    count = OPS_GetNumRemainingInputArgs();
    std::vector<double> properties(count);
    if (OPS_GetDoubleInput(&count, properties.data()) < 0) {
        opserr << "CDPConcrete: invalid material properties" << endln;
        return nullptr;
    }
    try {
        return new CDPConcreteMaterial(tag, properties);
    } catch (const std::exception& error) {
        opserr << error.what() << endln;
        return nullptr;
    }
}

CDPConcreteMaterial::CDPConcreteMaterial()
    : NDMaterial(0, ND_TAG_CDPConcreteMaterial),
      strain_(3), stress_(3), tangent_(3, 3), initialTangent_(3, 3)
{
}

CDPConcreteMaterial::CDPConcreteMaterial(int tag, const std::vector<double>& properties, double characteristicLength)
    : NDMaterial(tag, ND_TAG_CDPConcreteMaterial),
      point_(properties, characteristicLength),
      properties_(properties),
      characteristicLength_(characteristicLength),
      strain_(3), stress_(3), tangent_(3, 3), initialTangent_(3, 3)
{
    synchronize();
}

NDMaterial* CDPConcreteMaterial::getCopy()
{
    return new CDPConcreteMaterial(getTag(), properties_, characteristicLength_);
}

NDMaterial* CDPConcreteMaterial::getCopy(const char* type)
{
    if (std::string(type) == "PlaneStress" || std::string(type) == "PlaneStress2D") {
        return getCopy();
    }
    return nullptr;
}

int CDPConcreteMaterial::setTrialStrain(const Vector& strain)
{
    if (strain.Size() != 3) {
        opserr << "CDPConcrete: expected three plane-stress strain components" << endln;
        return -1;
    }
    const cdp::Vector3 target{strain(0), strain(1), strain(2)};
    const int status = point_.setTrialStrain(target, std::abs(ops_Dt));
    synchronize();
    if (status != 0) {
        tangent_ = initialTangent_;
        return -1;
    }
    return 0;
}

int CDPConcreteMaterial::setTrialStrain(const Vector& strain, const Vector&)
{
    return setTrialStrain(strain);
}

int CDPConcreteMaterial::setTrialStrainIncr(const Vector& strainIncrement)
{
    if (strainIncrement.Size() != 3) {
        return -1;
    }
    Vector target = strain_;
    target += strainIncrement;
    return setTrialStrain(target);
}

int CDPConcreteMaterial::setTrialStrainIncr(const Vector& strainIncrement, const Vector&)
{
    return setTrialStrainIncr(strainIncrement);
}

const Vector& CDPConcreteMaterial::getStrain()
{
    return strain_;
}

const Vector& CDPConcreteMaterial::getStress()
{
    return stress_;
}

const Matrix& CDPConcreteMaterial::getTangent()
{
    return tangent_;
}

const Matrix& CDPConcreteMaterial::getInitialTangent()
{
    return initialTangent_;
}

int CDPConcreteMaterial::commitState()
{
    point_.commitState();
    return 0;
}

int CDPConcreteMaterial::revertToLastCommit()
{
    point_.revertToLastCommit();
    synchronize();
    return 0;
}

int CDPConcreteMaterial::revertToStart()
{
    point_.revertToStart();
    synchronize();
    return 0;
}

void CDPConcreteMaterial::synchronize()
{
    for (int i = 0; i < 3; ++i) {
        strain_(i) = point_.getStrain()[i];
        stress_(i) = point_.getStress()[i];
        for (int j = 0; j < 3; ++j) {
            tangent_(i, j) = point_.getTangent()[i][j];
            initialTangent_(i, j) = point_.getInitialTangent()[i][j];
        }
    }
}

void CDPConcreteMaterial::Print(OPS_Stream& stream, int flag)
{
    if (flag == OPS_PRINT_PRINTMODEL_MATERIAL) {
        stream << "CDPConcrete tag: " << getTag() << ", properties: ";
        for (double property : properties_) {
            stream << property << " ";
        }
        stream << endln;
    }
    if (flag == OPS_PRINT_PRINTMODEL_JSON) {
        stream << "\t\t\t{\"name\": \"" << getTag() << "\", \"type\": \"CDPConcrete\", \"properties\": [";
        for (std::size_t i = 0; i < properties_.size(); ++i) {
            if (i != 0) {
                stream << ", ";
            }
            stream << properties_[i];
        }
        stream << "]}";
    }
}

int CDPConcreteMaterial::sendSelf(int commitTag, Channel& channel)
{
    int dataTag = getDbTag();
    if (stressDbTag_ == 0) {
        stressDbTag_ = channel.getDbTag();
    }
    static ID identifier(4);
    identifier(0) = getTag();
    identifier(1) = static_cast<int>(properties_.size());
    identifier(2) = stressDbTag_;
    identifier(3) = 1;
    int status = channel.sendID(dataTag, commitTag, identifier);
    if (status < 0) {
        return status;
    }
    Vector data(static_cast<int>(properties_.size()) + 34);
    int index = 0;
    data(index++) = characteristicLength_;
    for (double property : properties_) {
        data(index++) = property;
    }
    for (double value : point_.getCommittedStrain()) {
        data(index++) = value;
    }
    for (double value : point_.getCommittedStress()) {
        data(index++) = value;
    }
    for (double value : point_.getCommittedState()) {
        data(index++) = value;
    }
    return channel.sendVector(dataTag, commitTag, data);
}

int CDPConcreteMaterial::recvSelf(int commitTag, Channel& channel, FEM_ObjectBroker&)
{
    static ID identifier(4);
    int status = channel.recvID(getDbTag(), commitTag, identifier);
    if (status < 0 || identifier(3) != 1) {
        return status < 0 ? status : -1;
    }
    const int propertyCount = identifier(1);
    Vector data(propertyCount + 34);
    status = channel.recvVector(getDbTag(), commitTag, data);
    if (status < 0 || data.Size() != propertyCount + 34) {
        return status < 0 ? status : -1;
    }
    try {
        int index = 0;
        characteristicLength_ = data(index++);
        properties_.resize(propertyCount);
        for (double& property : properties_) {
            property = data(index++);
        }
        point_ = cdp::PlaneStressPoint(properties_, characteristicLength_);
        cdp::Vector3 committedStrain{};
        cdp::Vector3 committedStress{};
        cdp::State committedState{};
        for (double& value : committedStrain) {
            value = data(index++);
        }
        for (double& value : committedStress) {
            value = data(index++);
        }
        for (double& value : committedState) {
            value = data(index++);
        }
        point_.setCommittedStrain(committedStrain);
        point_.setCommittedStress(committedStress);
        point_.setCommittedState(committedState);
        point_.revertToLastCommit();
        setTag(identifier(0));
        stressDbTag_ = identifier(2);
        synchronize();
    } catch (const std::exception& error) {
        opserr << "CDPConcrete::recvSelf: " << error.what() << endln;
        return -1;
    }
    return 0;
}

Response* CDPConcreteMaterial::setResponse(const char** argv, int argc, OPS_Stream& output)
{
    if (argc != 1) {
        return NDMaterial::setResponse(argv, argc, output);
    }
    const std::string name(argv[0]);
    if (name == "Damage" || name == "damage") {
        return materialResponse(this, damageResponse, 3, "Damage", output);
    }
    if (name == "equivalentPlasticStrain") {
        return materialResponse(this, equivalentPlasticStrainResponse, 2, "EquivalentPlasticStrain", output);
    }
    if (name == "statev") {
        return materialResponse(this, stateResponse, cdp::stateSize, "StateVariables", output);
    }
    if (name == "viscousDamage") {
        return materialResponse(this, viscousDamageResponse, 2, "ViscousDamage", output);
    }
    if (name == "stiffnessRecovery") {
        return materialResponse(this, stiffnessRecoveryResponse, 2, "StiffnessRecovery", output);
    }
    if (name == "principalStress") {
        return materialResponse(this, principalStressResponse, 3, "PrincipalStress", output);
    }
    if (name == "principalStrain") {
        return materialResponse(this, principalStrainResponse, 3, "PrincipalStrain", output);
    }
    if (name == "plasticStrain") {
        return materialResponse(this, plasticStrainResponse, 4, "PlasticStrain", output);
    }
    if (name == "outOfPlaneStrain") {
        return materialResponse(this, outOfPlaneStrainResponse, 1, "OutOfPlaneStrain", output);
    }
    return NDMaterial::setResponse(argv, argc, output);
}

int CDPConcreteMaterial::getResponse(int responseID, Information& information)
{
    const cdp::State& state = point_.getTrialState();
    switch (responseID) {
    case damageResponse:
        return information.setVector(vectorOf({state[8], state[9], state[18]}));
    case equivalentPlasticStrainResponse:
        return information.setVector(vectorOf({state[0], state[1]}));
    case stateResponse: {
        Vector values(cdp::stateSize);
        for (int i = 0; i < cdp::stateSize; ++i) {
            values(i) = state[i];
        }
        return information.setVector(values);
    }
    case viscousDamageResponse:
        return information.setVector(vectorOf({state[16], state[17]}));
    case stiffnessRecoveryResponse:
        return information.setVector(vectorOf({1.0 - point_.getParameters().tensionRecovery * state[19],
            1.0 - point_.getParameters().compressionRecovery * (1.0 - state[19])}));
    case principalStressResponse: {
        cdp::Vector6 effectiveStress{};
        for (int i = 0; i < 6; ++i) {
            effectiveStress[i] = (1.0 - state[18]) * state[20 + i];
        }
        const cdp::Vector3 principal = cdp::principalStresses(effectiveStress);
        return information.setVector(vectorOf({principal[0], principal[1], principal[2]}));
    }
    case principalStrainResponse: {
        cdp::Vector6 totalStrain{};
        for (int i = 0; i < 6; ++i) {
            totalStrain[i] = state[10 + i];
        }
        const cdp::Vector3 principal = cdp::principalStrains(totalStrain);
        return information.setVector(vectorOf({principal[0], principal[1], principal[2]}));
    }
    case plasticStrainResponse:
        return information.setVector(vectorOf({state[2], state[3], state[4], state[5]}));
    case outOfPlaneStrainResponse:
        return information.setVector(vectorOf({state[12]}));
    default:
        return NDMaterial::getResponse(responseID, information);
    }
}

int CDPConcreteMaterial::updateParameter(int parameterID, Information& information)
{
    if (parameterID == 2000) {
        ops_Dt = information.theDouble;
        return 0;
    }
    if (parameterID >= 2100 && parameterID < 2100 + cdp::stateSize) {
        cdp::State state = point_.getCommittedState();
        state[parameterID - 2100] = information.theDouble;
        point_.setCommittedState(state);
        point_.revertToLastCommit();
        synchronize();
        return 0;
    }
    if (parameterID >= 2200 && parameterID < 2203) {
        cdp::Vector3 strain = point_.getCommittedStrain();
        strain[parameterID - 2200] = information.theDouble;
        point_.setCommittedStrain(strain);
        point_.revertToLastCommit();
        synchronize();
        return 0;
    }
    if (parameterID >= 2300 && parameterID < 2303) {
        cdp::Vector3 stress = point_.getCommittedStress();
        stress[parameterID - 2300] = information.theDouble;
        point_.setCommittedStress(stress);
        point_.revertToLastCommit();
        synchronize();
        return 0;
    }
    return -1;
}
