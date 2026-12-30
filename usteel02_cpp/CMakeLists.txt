cmake_minimum_required(VERSION 3.20)
project(USTEEL02 CXX)

option(USTEEL02_BUILD_TESTS "Build USTEEL02 material-point checks" ON)

add_library(usteel02 src/CloughSteel.cpp)
add_library(USTEEL02::Clough ALIAS usteel02)
target_compile_features(usteel02 PUBLIC cxx_std_17)
target_include_directories(usteel02 PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)
if(MSVC)
    target_compile_options(usteel02 PRIVATE /W4 /permissive-)
else()
    target_compile_options(usteel02 PRIVATE -Wall -Wextra -Wpedantic)
endif()

if(USTEEL02_BUILD_TESTS)
    enable_testing()
    add_executable(usteel02_material_tests tests/CloughSteelTests.cpp)
    target_link_libraries(usteel02_material_tests PRIVATE USTEEL02::Clough)
    add_test(NAME usteel02_material_tests COMMAND usteel02_material_tests)
endif()

include(GNUInstallDirs)
install(TARGETS usteel02 EXPORT USTEEL02Targets)
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(EXPORT USTEEL02Targets NAMESPACE USTEEL02:: DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/USTEEL02)
