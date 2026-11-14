# Tight Inclusion: MIT-licensed continuous collision detection.
# Pinned revision; requires CMake 3.18 and C++17 for surface-contact builds.
if(CMAKE_VERSION VERSION_LESS 3.18)
  message(FATAL_ERROR "Surface contact requires CMake 3.18 or newer")
endif()
include(FetchContent)
set(_contact_parent_shared ${BUILD_SHARED_LIBS})
set(BUILD_SHARED_LIBS OFF)
if(NOT TARGET Eigen3::Eigen)
  add_library(contact_eigen INTERFACE)
  target_include_directories(contact_eigen SYSTEM INTERFACE
	${PROJECT_SOURCE_DIR}/ext/nanogui/ext/eigen)
  add_library(Eigen3::Eigen ALIAS contact_eigen)
endif()
FetchContent_Declare(contact_spdlog
  GIT_REPOSITORY https://github.com/gabime/spdlog.git
	GIT_TAG v1.15.3 GIT_SHALLOW TRUE)
set(SPDLOG_INSTALL OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(contact_spdlog)
FetchContent_Declare(tight_inclusion
  GIT_REPOSITORY https://github.com/Continuous-Collision-Detection/Tight-Inclusion.git
  GIT_TAG 6f84001a790a9d3362b7c13d410037140d83fa2c)
set(TIGHT_INCLUSION_WITH_DOUBLE_PRECISION ON CACHE BOOL "" FORCE)
set(TIGHT_INCLUSION_WITH_RATIONAL OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(tight_inclusion)
set(BUILD_SHARED_LIBS ${_contact_parent_shared})
