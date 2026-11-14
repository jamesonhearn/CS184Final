#include "TubeScene.h"
#include <cmath>
#include <stdexcept>

namespace {
void require(bool condition, const char *message) {
  if (!condition) throw std::invalid_argument(message);
}
}
TubeScene TubeScene::load(const nlohmann::json &config, Cloth &cloth, ClothParameters &parameters) {
  TubeScene scene;
  scene.scenario = config.at("scenario").get<std::string>();
  require(scene.scenario == "gravity_collapse" || scene.scenario == "hanging_drape" ||
		  scene.scenario == "zero_gravity_relaxation" ||
		  scene.scenario == "grounded_collapse", "Unknown verification scenario");
  const auto &tube = config.at("tube");
  cloth.width = tube.at("circumference_m").get<double>();
  cloth.height = tube.at("height_m").get<double>();
  cloth.num_width_points = tube.at("circumferential_points").get<int>();
  cloth.num_height_points = tube.at("axial_points").get<int>();
  cloth.thickness = tube.at("legacy_contact_clearance_m").get<double>();
  scene.cross_section_ratio=tube.value("cross_section_ratio",1.0);
  require(std::isfinite(scene.cross_section_ratio) && scene.cross_section_ratio>0 &&
          scene.cross_section_ratio<=1,"Tube cross_section_ratio must be in (0,1]");
  cloth.orientation = VERTICAL; cloth.wrap_width = true;
  require(std::isfinite(cloth.width) && cloth.width > 0 && std::isfinite(cloth.height) &&
		  cloth.height > 0 && cloth.num_width_points >= 4 && cloth.num_width_points <= 512 &&
		  cloth.num_height_points >= 3 && cloth.num_height_points <= 512 &&
		  std::isfinite(cloth.thickness) && cloth.thickness >= 0, "Invalid tube geometry");
  std::string attachment = tube.at("attachment").get<std::string>();
  require(attachment == "base" || attachment == "top" || attachment == "none", "Invalid attachment");
  cloth.pinned.clear();
  if (attachment != "none") {
	int row = attachment == "base" ? 0 : cloth.num_height_points-1;
	for (int x=0; x<cloth.num_width_points; ++x) cloth.pinned.push_back({x,row});
  }
  require(((scene.scenario != "gravity_collapse" && scene.scenario != "grounded_collapse") || attachment == "base") &&
		  (scene.scenario != "hanging_drape" || attachment == "top"), "Scenario attachment mismatch");
  parameters.use_fabric_mechanics = true;
  FabricMaterial &m = parameters.material;
  const auto &material = config.at("material");
  m.surface_density_kg_m2 = material.at("surface_density_kg_m2").get<double>();
  m.circumferential_stiffness_n_m = material.at("circumferential_stiffness_n_m").get<double>();
  m.axial_stiffness_n_m = material.at("axial_stiffness_n_m").get<double>();
  m.shear_stiffness_n_m = material.at("shear_stiffness_n_m").get<double>();
  m.bending_rigidity_n_m = material.at("bending_rigidity_n_m").get<double>();
  m.damping_rate_per_s = material.at("damping_rate_per_s").get<double>();
  m.solver_iterations = material.at("solver_iterations").get<int>();
  m.solver_tolerance = material.at("solver_tolerance_m").get<double>();
  m.tension_only_stretch = material.value("tension_only_stretch",false);
  m.strain_limit = material.value("strain_limit",0.0);
  std::string reference = material.at("bending_reference").get<std::string>();
  require(reference == "flat" || reference == "initial", "Invalid bending reference");
	m.flat_bending_reference = reference == "flat";
  if (material.find("contact") != material.end()) {
	const auto &c=material.at("contact");
	m.contact.enabled=c.value("enabled",true);
	m.contact.distance_m=c.value("distance_m",m.contact.distance_m);
	m.contact.friction=c.value("friction",m.contact.friction);
	m.contact.tolerance_m=c.value("tolerance_m",m.contact.tolerance_m);
	m.contact.iterations=c.value("iterations",m.contact.iterations);
  }
  m.validate();
  const auto &run = config.at("run");
  scene.dt_s = run.at("dt_s").get<double>();
  scene.steps = run.at("steps").get<int>();
  scene.initial_radial_strain = run.at("initial_radial_strain").get<double>();
  scene.initial_lean_m = run.value("initial_lean_m",0.0);
  if (config.find("ground") != config.end()) {
    const auto &ground = config.at("ground");
    scene.ground.enabled = ground.value("enabled",true);
    scene.ground.height_m = ground.at("height_m").get<double>();
    scene.ground.friction = ground.at("friction").get<double>();
  }
  scene.ground.validate();
  require(std::isfinite(scene.initial_lean_m) &&
          std::abs(scene.initial_lean_m) <= 0.1*cloth.height,
          "Initial lean must be finite and at most 10% of tube height");
  require(scene.scenario != "grounded_collapse" ||
          (scene.ground.enabled && scene.ground.height_m == 0.0),
          "Grounded collapse requires the base ring and ground at y=0");
  auto g = run.at("gravity_m_s2").get<std::vector<double>>();
  require(g.size() == 3, "Gravity requires three components");
  scene.gravity = Vector3D(g[0],g[1],g[2]);
  require(std::isfinite(scene.dt_s) && scene.dt_s > 0 && scene.steps > 0 && scene.steps <= 1000000 &&
		  std::isfinite(scene.initial_radial_strain) && scene.initial_radial_strain > -1 &&
		  std::isfinite(g[0]) && std::isfinite(g[1]) && std::isfinite(g[2]), "Invalid run configuration");
  require(scene.scenario != "zero_gravity_relaxation" || scene.gravity.norm2() == 0,
		  "Relaxation requires zero gravity");
  return scene;
}
void TubeScene::initialize(Cloth &cloth) const {
  cloth.buildGrid();
  if (cross_section_ratio!=1) {
    for (auto &p:cloth.point_masses) p.position.x*=cross_section_ratio;
    double perimeter=0;
    for (int x=0;x<cloth.num_width_points;++x)
      perimeter+=(cloth.point_masses[(x+1)%cloth.num_width_points].position-
                  cloth.point_masses[x].position).norm();
    for (auto &p:cloth.point_masses) {
      p.position.x*=cloth.width/perimeter; p.position.z*=cloth.width/perimeter;
      p.start_position=p.position; p.last_position=p.position;
    }
    for (auto &spring:cloth.springs)
      spring.rest_length=(spring.pm_a->position-spring.pm_b->position).norm();
  }
  cloth.buildClothMesh();
  cloth.surface_contact.set_ground(ground);
  cloth.fabric_mechanics.initialize(cloth.point_masses,cloth.clothMesh->triangles,cloth.width,cloth.height);
  cloth.fabric_reference_initialized = true;
  perturb(cloth);
}
void TubeScene::perturb(Cloth &cloth) const {
  for (PointMass &p : cloth.point_masses) if (!p.pinned) {
	p.position.x *= 1+initial_radial_strain;
	p.position.z *= 1+initial_radial_strain;
	if (initial_lean_m != 0.0) {
	  const double curvature = 2.0*initial_lean_m/(cloth.height*cloth.height);
	  const double angle = curvature*p.position.y;
	  const double radial = p.position.x;
	  p.position.x = (1.0-std::cos(angle))/curvature + radial*std::cos(angle);
	  p.position.y = std::sin(angle)/curvature - radial*std::sin(angle);
	}
	p.last_position = p.position;
  }
}
