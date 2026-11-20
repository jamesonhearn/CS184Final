cmake_minimum_required(VERSION 3.10)
project(AirChamber CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)   # lets VS Code IntelliSense find the headers

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Debug)
endif()

# Put the executable in <project>/bin whatever the platform / generator
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/bin)
foreach(cfg Debug Release RelWithDebInfo MinSizeRel)
  string(TOUPPER ${cfg} CFG)
  set(CMAKE_RUNTIME_OUTPUT_DIRECTORY_${CFG} ${PROJECT_SOURCE_DIR}/bin)
endforeach()

add_library(air_chamber src/air_chamber.cpp)
target_include_directories(air_chamber PUBLIC include)
add_executable(air_test src/main.cpp)
target_link_libraries(air_test PRIVATE air_chamber)

add_executable(geometry_test src/geometry_test.cpp src/tube_geometry.cpp)
target_include_directories(geometry_test PRIVATE include ${PROJECT_SOURCE_DIR}/../CGL/include)  # CGL::Vector3D

include(CTest)
if(BUILD_TESTING)
  add_executable(air_checks tests/air_checks.cpp)
  target_link_libraries(air_checks PRIVATE air_chamber)
  add_test(NAME air_solver COMMAND air_checks solver)
  add_test(NAME air_boundaries COMMAND air_checks boundaries)
  add_test(NAME air_acceptance COMMAND air_checks acceptance)
  add_test(NAME air_scenarios COMMAND air_test)
  add_test(NAME tube_geometry COMMAND geometry_test)
endif()

foreach(target air_chamber air_test air_checks geometry_test)
  if(TARGET ${target})
    if(MSVC)
      target_compile_options(${target} PRIVATE /W4)
    else()
      target_compile_options(${target} PRIVATE -Wall -Wextra)
    endif()
  endif()
endforeach()
