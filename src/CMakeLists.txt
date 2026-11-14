cmake_minimum_required(VERSION 3.5)

include(${PROJECT_SOURCE_DIR}/cmake/SurfaceContactDependency.cmake)
find_package(Threads REQUIRED)

add_library(simulation_core STATIC
    cloth.cpp FabricMechanics.cpp clothMesh.cpp SimulationCore.cpp SimulationWorker.cpp TubeScene.cpp SurfaceContact.cpp
    ${PROJECT_SOURCE_DIR}/CGL/src/vector3D.cpp)
target_include_directories(simulation_core PUBLIC
    ${PROJECT_SOURCE_DIR}/CGL/include ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(simulation_core PRIVATE ${PROJECT_SOURCE_DIR}/CGL/include/CGL)
target_compile_features(simulation_core PUBLIC cxx_std_11)
target_link_libraries(simulation_core PRIVATE tight_inclusion::tight_inclusion)
target_link_libraries(simulation_core PUBLIC Threads::Threads)

add_executable(tube_verify tubeVerification.cpp)
target_link_libraries(tube_verify simulation_core)
add_executable(surface_contact_verify surfaceContactVerification.cpp)
target_link_libraries(surface_contact_verify simulation_core)
add_executable(fabric_verify fabricVerification.cpp)
target_link_libraries(fabric_verify simulation_core)
add_executable(compressed_strip_diagnostic compressedStripDiagnostic.cpp)
target_link_libraries(compressed_strip_diagnostic simulation_core)
if(BUILD_TESTING)
  add_test(NAME diagnostic_compressed_strip COMMAND compressed_strip_diagnostic)
  add_test(NAME diagnostic_high_resolution_tube COMMAND tube_verify
    ${PROJECT_SOURCE_DIR}/scene/verification/highResolutionTube.json)
  set_tests_properties(diagnostic_compressed_strip diagnostic_high_resolution_tube
    PROPERTIES TIMEOUT 600 LABELS "mechanics_diagnostic")
  add_test(NAME fabric_drape_worker COMMAND fabric_verify)
  set_tests_properties(fabric_drape_worker PROPERTIES TIMEOUT 120)
  add_test(NAME surface_contact COMMAND surface_contact_verify)
  set_tests_properties(surface_contact PROPERTIES TIMEOUT 120)
  foreach(scenario gravity_collapse hanging_drape zero_gravity_relaxation)
    add_test(NAME tube_${scenario} COMMAND tube_verify
      ${PROJECT_SOURCE_DIR}/scene/verification/${scenario}.json)
    set_tests_properties(tube_${scenario} PROPERTIES TIMEOUT 120)
  endforeach()
  add_test(NAME tube_grounded_collapse COMMAND tube_verify
    ${PROJECT_SOURCE_DIR}/scene/groundedTube.json)
  set_tests_properties(tube_grounded_collapse PROPERTIES TIMEOUT 300)
endif()

if(NOT BUILD_VIEWER)
  return()
endif()

# Cloth simulation source
set(CLOTHSIM_VIEWER_SOURCE
    # Cloth simulation objects

    # Collision objects
    collision/sphere.cpp
    collision/plane.cpp

    # Application
    main.cpp
    clothSimulator.cpp

    # Miscellaneous
    # png.cpp
    misc/sphere_drawing.cpp
    misc/file_utils.cpp

    # Camera
    camera.cpp
)

# Windows-only sources
if(WIN32)
list(APPEND CLOTHSIM_VIEWER_SOURCE
    # For get-opt
    misc/getopt.c
)
endif(WIN32)

#-------------------------------------------------------------------------------
# Embed resources
#-------------------------------------------------------------------------------

# embed_resources(CLOTHSIM_SHADERS
#   shaders/vert.glsl
#   shaders/normalFrag.glsl
#   shaders/wireframeFrag.glsl
# )

#-------------------------------------------------------------------------------
# Set definitions
#-------------------------------------------------------------------------------
add_definitions(${NANOGUI_EXTRA_DEFS})

#-------------------------------------------------------------------------------
# Set include directories
#-------------------------------------------------------------------------------
include_directories(
  ${CGL_INCLUDE_DIRS}
  ${FREETYPE_INCLUDE_DIRS}
  ${NANOGUI_EXTRA_INCS}
)

#-------------------------------------------------------------------------------
# Set link directories
#-------------------------------------------------------------------------------
link_directories(
  ${CGL_LIBRARY_DIRS}
  ${FREETYPE_LIBRARY_DIRS}
)

#-------------------------------------------------------------------------------
# Add executable
#-------------------------------------------------------------------------------
add_executable(clothsim ${CLOTHSIM_VIEWER_SOURCE})

target_link_libraries(clothsim
    simulation_core
    CGL ${CGL_LIBRARIES}
    nanogui ${NANOGUI_EXTRA_LIBS}
    ${FREETYPE_LIBRARIES}
    ${CMAKE_THREADS_INIT}
)

#-------------------------------------------------------------------------------
# Platform-specific configurations for target
#-------------------------------------------------------------------------------
if(APPLE)
  set_property( TARGET clothsim APPEND_STRING PROPERTY COMPILE_FLAGS
                "-Wno-deprecated-declarations -Wno-c++11-extensions")
endif(APPLE)

# Put executable in build directory root
set(EXECUTABLE_OUTPUT_PATH ..)

# Install to project root
install(TARGETS clothsim DESTINATION ${ClothSim_SOURCE_DIR})
