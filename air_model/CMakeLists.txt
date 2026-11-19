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

add_executable(air_test src/main.cpp src/air_chamber.cpp)

target_include_directories(air_test PRIVATE include)

if(MSVC)
  target_compile_options(air_test PRIVATE /W4)
else()
  target_compile_options(air_test PRIVATE -Wall -Wextra)
endif()
