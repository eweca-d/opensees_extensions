#include "USTEEL02Material.h"

#include <Vector.h>
#include <classTags.h>
#include <elementAPI.h>
#include <OPS_Globals.h>

#include <exception>

void* OPS_USTEEL02Material()
{
    int tag = 0;
    int count = 1;
    if (OPS_GetNumRemainingInputArgs() < 4 || OPS_GetIntInput(&count, &tag) < 0) {
        opserr << "Want: uniaxialMaterial USTEEL02 tag? E? fy? b?" << endln;
        return nullptr;
    }
    double properties[3];
    count = 3;
    if (OPS_GetDoubleInput(&count, properties) < 0) {
        opserr << "USTEEL02: invalid material properties" << endln;
        return nullptr;
    }
    try {
        return new USTEEL02Material(tag, properties[0], properties[1], properties[2]);
    } catch (const std::exception& error) {
        opserr << error.what() << endln;
        return nullptr;
    }
}

USTEEL02Material::USTEEL02Material(int tag, double modulus, double yieldStrength, double hardeningRatio)
    : UniaxialMaterial(tag, MAT_TAG_USTEEL02Material), core_(modulus, yieldStrength, hardeningRatio)
{
}

USTEEL02Material::USTEEL02Material()
    : UniaxialMaterial(0, MAT_TAG_USTEEL02Material)
{
}

int USTEEL02Material::setTrialStrain(double strain, double)
{
    return core_.setTrialStrain(strain);
}

double USTEEL02Material::getStrain(void)
{
    return core_.getStrain();
}

double USTEEL02Material::getStress(void)
{
    return core_.getStress();
}

double USTEEL02Material::getTangent(void)
{
    return core_.getTangent();
}

double USTEEL02Material::getInitialTangent(void)
{
    return core_.getModulus();
}

int USTEEL02Material::commitState(void)
{
    core_.commitState();
    return 0;
}

int USTEEL02Material::revertToLastCommit(void)
{
    core_.revertToLastCommit();
    return 0;
}

int USTEEL02Material::revertToStart(void)
{
    core_.revertToStart();
    return 0;
}

UniaxialMaterial* USTEEL02Material::getCopy(void)
{
    return new USTEEL02Material(*this);
}

int USTEEL02Material::sendSelf(int commitTag, Channel& theChannel)
{
    const auto& state = core_.getCommittedState();
    Vector data(11);
    data(0) = static_cast<double>(getTag());
    data(1) = core_.getModulus();
    data(2) = core_.getYieldStrength();
    data(3) = core_.getHardeningRatio();
    data(4) = state.strain;
    data(5) = state.stress;
    data(6) = state.tangent;
    data(7) = state.maximumStress;
    data(8) = state.minimumStress;
    data(9) = state.maximumStrain;
    data(10) = state.minimumStrain;
    return theChannel.sendVector(getDbTag(), commitTag, data);
}

int USTEEL02Material::recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker&)
{
    Vector data(11);
    if (theChannel.recvVector(getDbTag(), commitTag, data) < 0) {
        return -1;
    }
    setTag(static_cast<int>(data(0)));
    core_.setProperties(data(1), data(2), data(3));
    core_.setCommittedState({data(4), data(5), data(6), data(7), data(8), data(9), data(10)});
    return 0;
}

void USTEEL02Material::Print(OPS_Stream& s, int)
{
    s << "USTEEL02Material, tag: " << getTag() << ", E: " << core_.getModulus()
      << ", fy: " << core_.getYieldStrength() << ", hardening: " << core_.getHardeningRatio() << "\n";
}
