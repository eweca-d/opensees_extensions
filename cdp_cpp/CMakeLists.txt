cmake_minimum_required(VERSION 3.20)
project(CDPConcrete CXX)

option(CDP_BUILD_TESTS "Build the CDP material-point checks" ON)

add_library(cdp_concrete
    src/CDPTables.cpp
    src/CDPPlasticity.cpp
    src/CDPTangent.cpp
    src/CDPPlaneStress.cpp
)
add_library(CDP::Concrete ALIAS cdp_concrete)
target_compile_features(cdp_concrete PUBLIC cxx_std_17)
target_include_directories(cdp_concrete PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)
if(MSVC)
    target_compile_options(cdp_concrete PRIVATE /W4 /permissive-)
else()
    target_compile_options(cdp_concrete PRIVATE -Wall -Wextra -Wpedantic)
endif()

if(CDP_BUILD_TESTS)
    enable_testing()
    add_executable(cdp_material_tests tests/CDPModelTests.cpp)
    target_link_libraries(cdp_material_tests PRIVATE CDP::Concrete)
    add_test(NAME cdp_material_tests COMMAND cdp_material_tests)
endif()

include(GNUInstallDirs)
install(TARGETS cdp_concrete EXPORT CDPConcreteTargets)
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(EXPORT CDPConcreteTargets NAMESPACE CDP:: DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/CDPConcrete)
