#ifndef TUBE_SCENE_H
#define TUBE_SCENE_H
#include "cloth.h"
#include "json.hpp"
#include <string>

struct TubeScene {
  std::string scenario;
  double dt_s = 0.001;
  int steps = 300;
  double initial_radial_strain = 0;
  double initial_lean_m = 0;
  double cross_section_ratio = 1;
  GroundSettings ground;
  Vector3D gravity = Vector3D(0, -9.81, 0);
  static TubeScene load(const nlohmann::json &config, Cloth &cloth, ClothParameters &parameters);
  void initialize(Cloth &cloth) const;
  void perturb(Cloth &cloth) const;
};
#endif
