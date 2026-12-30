set(CDP_CPP_ROOT "${CMAKE_CURRENT_LIST_DIR}/..")
target_sources(OPS_Material PRIVATE
    "${CDP_CPP_ROOT}/src/CDPTables.cpp"
    "${CDP_CPP_ROOT}/src/CDPPlasticity.cpp"
    "${CDP_CPP_ROOT}/src/CDPTangent.cpp"
    "${CDP_CPP_ROOT}/src/CDPPlaneStress.cpp"
    "${CDP_CPP_ROOT}/opensees/CDPConcreteMaterial.cpp"
    "${CDP_CPP_ROOT}/opensees/CDPConcreteMaterial.h"
)
target_include_directories(OPS_Material PUBLIC
    "${CDP_CPP_ROOT}/include"
    "${CDP_CPP_ROOT}/opensees"
)
target_compile_features(OPS_Material PRIVATE cxx_std_17)
