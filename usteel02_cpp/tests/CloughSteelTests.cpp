#include <usteel02/CloughSteel.h>

#include <cmath>
#include <exception>
#include <iostream>

namespace {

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
        constexpr double E = 203.0e9;
        constexpr double fy = 435.0e6;
        constexpr double hardening = 0.001;
        usteel02::CloughSteel steel(E, fy, hardening);
        require(steel.getInitialTangent() == E, "initial tangent");
        require(steel.getCommittedState().maximumStress == fy, "positive yield envelope");
        require(steel.getCommittedState().minimumStress == -fy, "negative yield envelope");
        require(steel.setTrialStrain(fy / E) == 0, "yield update");
        require(std::abs(steel.getStress() - fy) < 1.0e-6, "yield stress");
        require(steel.setTrialStrain(0.003) == 0, "hardening update");
        const double expected = fy + E * hardening * (0.003 - fy / E);
        require(std::abs(steel.getStress() - expected) < 1.0e-6, "hardening stress");
        require(steel.getTangent() == E * hardening, "hardening tangent");
        steel.commitState();

        require(steel.setTrialStrain(-0.0025) == 0, "compression reversal");
        require(steel.getStress() < 0.0, "compression stress");
        steel.commitState();
        const auto saved = steel.getCommittedState();
        require(steel.setTrialStrain(0.004) == 0, "nested reversal");
        steel.revertToLastCommit();
        require(steel.getTrialState().strain == saved.strain, "strain rollback");
        require(steel.getTrialState().stress == saved.stress, "stress rollback");
        require(steel.getTrialState().maximumStress == saved.maximumStress, "positive history rollback");
        require(steel.getTrialState().minimumStress == saved.minimumStress, "negative history rollback");

        for (double strain : {0.001, 0.003, 0.0, -0.003, 0.002, 0.0, 0.004, -0.004, 0.001, -0.001, 0.004}) {
            require(steel.setTrialStrain(strain) == 0, "cyclic path");
            require(std::isfinite(steel.getStress()), "finite cyclic stress");
            require(std::isfinite(steel.getTangent()), "finite cyclic tangent");
            steel.commitState();
        }
        usteel02::CloughSteel restored;
        restored.setProperties(E, fy, hardening);
        restored.setCommittedState(steel.getCommittedState());
        require(restored.setTrialStrain(0.002) == 0, "restored update");
        require(steel.setTrialStrain(0.002) == 0, "continued update");
        require(restored.getStress() == steel.getStress(), "restored stress");
        require(restored.getTangent() == steel.getTangent(), "restored tangent");
        std::cout << "USTEEL02 material-point checks passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "USTEEL02 check failed: " << error.what() << '\n';
        return 1;
    }
}
