cmake_minimum_required(VERSION 3.16)

project(PHYSim
  VERSION 1.1.0
  DESCRIPTION "LTE/NR physical-layer link-level simulator"
  LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Debug Release RelWithDebInfo MinSizeRel)

option(PHY_BUILD_APP "Build the phy_sim command-line application" ON)
option(PHY_BUILD_CONFORMANCE "Build the phy_conformance curve comparison tool" ON)
option(PHY_BUILD_WEB "Build the phy_web dashboard server" ON)
option(PHY_BUILD_TESTS "Build the unit test executable and CTest entry" ON)
option(PHY_NATIVE_ARCH "Use -march=native for Release on supported x86 compilers" ON)
option(PHY_STATIC_MINGW_RUNTIME "Statically link libgcc/libstdc++ on MinGW" ON)

find_package(Threads REQUIRED)
include(GNUInstallDirs)

file(GLOB_RECURSE PHY_LIB_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp")
if(NOT PHY_LIB_SOURCES)
  message(FATAL_ERROR "No library sources found under ${CMAKE_CURRENT_SOURCE_DIR}/src")
endif()

add_library(phy STATIC ${PHY_LIB_SOURCES})
add_library(PHYSim::phy ALIAS phy)

target_include_directories(phy
  PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_compile_features(phy PUBLIC cxx_std_20)
target_link_libraries(phy PUBLIC Threads::Threads)
if(WIN32)
  # M7 HttpServer uses WinSock; link once on the library interface.
  target_link_libraries(phy PUBLIC ws2_32)
endif()

if(MSVC)
  target_compile_options(phy PRIVATE /W4 /permissive-)
else()
  target_compile_options(phy PRIVATE -Wall -Wextra -Wno-unused-parameter)
endif()

# Match build.ps1 Release behavior on x86 GCC/Clang, but stay portable elsewhere.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang"
   AND PHY_NATIVE_ARCH
   AND CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64|i.86")
  target_compile_options(phy PRIVATE $<$<CONFIG:Release>:-march=native>)
endif()

# Avoid libgomp/libgcc/libstdc++ runtime DLL dependencies on MinGW, like build.ps1.
if(MINGW AND PHY_STATIC_MINGW_RUNTIME)
  target_link_options(phy INTERFACE -static-libgcc -static-libstdc++)
endif()

set_target_properties(phy PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin"
  ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/lib")

if(PHY_BUILD_APP)
  add_executable(phy_sim apps/phy_sim.cpp)
  target_link_libraries(phy_sim PRIVATE phy)
  set_target_properties(phy_sim PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")
endif()

if(PHY_BUILD_CONFORMANCE)
  add_executable(phy_conformance apps/phy_conformance.cpp)
  target_link_libraries(phy_conformance PRIVATE phy)
  set_target_properties(phy_conformance PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")
endif()

if(PHY_BUILD_WEB)
  add_executable(phy_web apps/phy_web.cpp)
  target_link_libraries(phy_web PRIVATE phy)
  set_target_properties(phy_web PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")
endif()

if(PHY_BUILD_TESTS)
  enable_testing()
  add_executable(phy_tests tests/test_main.cpp)
  target_link_libraries(phy_tests PRIVATE phy)
  set_target_properties(phy_tests PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")

  # Reference data files are opened relative to the repository root.
  add_test(NAME phy_tests
    COMMAND phy_tests
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

  add_custom_target(check
    COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure
    DEPENDS phy_tests
    WORKING_DIRECTORY "${CMAKE_BINARY_DIR}"
    COMMENT "Running PHYSim unit tests via CTest")
endif()

install(TARGETS phy ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(DIRECTORY configs/ DESTINATION ${CMAKE_INSTALL_DATADIR}/physim/configs)
if(PHY_BUILD_APP)
  install(TARGETS phy_sim RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endif()
if(PHY_BUILD_CONFORMANCE)
  install(TARGETS phy_conformance RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endif()
if(PHY_BUILD_WEB)
  install(TARGETS phy_web RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  install(DIRECTORY web/ DESTINATION ${CMAKE_INSTALL_DATADIR}/physim/web)
endif()
