set(USTEEL02_CPP_ROOT "${CMAKE_CURRENT_LIST_DIR}/..")
target_sources(OPS_Material PRIVATE
    "${USTEEL02_CPP_ROOT}/src/CloughSteel.cpp"
    "${USTEEL02_CPP_ROOT}/opensees/USTEEL02Material.cpp"
    "${USTEEL02_CPP_ROOT}/opensees/USTEEL02Material.h"
)
target_include_directories(OPS_Material PUBLIC
    "${USTEEL02_CPP_ROOT}/include"
    "${USTEEL02_CPP_ROOT}/opensees"
)
target_compile_features(OPS_Material PRIVATE cxx_std_17)
