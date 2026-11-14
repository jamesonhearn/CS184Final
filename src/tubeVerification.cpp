#include "SimulationCore.h"
#include "TubeScene.h"
#include "json.hpp"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <string>

using json = nlohmann::json;
namespace {
void require(bool condition, const std::string &message) {
  if (!condition) throw std::runtime_error(message);
}
void check(const SimulationMetrics &m, double expected_mass) {
  require(m.geometry.nonfinite_point_count == 0, "Nonfinite geometry");
  require(m.geometry.degenerate_triangle_count == 0, "Degenerate triangle");
  require(std::abs(m.mass_kg-expected_mass) <= 1e-10*expected_mass, "Mass accounting mismatch");
  require(m.max_pin_displacement_m <= 1e-12, "Pinned boundary moved");
}
void print(const char *phase, const SimulationMetrics &m) {
  std::cout << std::setprecision(12) << "[" << phase << "] time_s=" << m.time_seconds
			<< " steps=" << m.steps << " mass_kg=" << m.mass_kg
			<< " kinetic_j=" << m.kinetic_energy_j << " elastic_j=" << m.elastic_energy_j
			<< " gravity_j=" << m.gravitational_energy_j
			<< " min_area_m2=" << m.geometry.min_triangle_area
			<< " pin_error_m=" << m.max_pin_displacement_m
			<< " solver_update_m=" << m.max_solver_update_m
			<< " iterations=" << m.solver_iterations
			<< " contact_candidates=" << m.contact.candidates
			<< " ccd_hits=" << m.contact.ccd_hits
			<< " limited_moves=" << m.contact.limited_moves
            << " max_strain=" << m.strain.max_directional_strain
            << " area_ratio=" << m.strain.area_ratio
            << " min_area_ratio=" << m.strain.min_triangle_area_ratio
			<< " contact_penetration_m=" << m.contact.max_penetration_m << std::endl;
}
double mean_height(const Cloth &cloth, const FabricMaterial &material) {
  double height = 0, mass = 0;
  for (size_t i=0; i<cloth.point_masses.size(); ++i) {
    const double vertex_mass = cloth.fabric_mechanics.mass(i,material);
    height += vertex_mass*cloth.point_masses[i].position.y;
    mass += vertex_mass;
  }
  return height/mass;
}
void check_ground(const Cloth &cloth, const TubeScene &scene, const FabricMaterial &material) {
  if (!scene.ground.enabled) return;
  for (const auto &p : cloth.point_masses) {
    const double floor = scene.ground.height_m + (p.pinned ? 0 : 0.5*material.contact.distance_m);
    require(p.position.y >= floor-material.contact.tolerance_m,"Tube penetrated ground");
  }
}
void check_dimensions(const SimulationMetrics &state) {
  if (state.strain.max_directional_strain>0.05 || std::abs(state.strain.area_ratio-1)>0.05 ||
      state.strain.min_triangle_area_ratio<0.9) print("strain_failed",state);
  require(state.strain.max_directional_strain<=0.05,"Fabric directions changed length by more than 5%");
  require(std::abs(state.strain.area_ratio-1)<=0.05,"Fabric surface area changed by more than 5%");
  require(state.strain.min_triangle_area_ratio>=0.9,"Local fabric element lost more than 10% of its area");
}
}
int main(int argc, char **argv) {
  try {
	require(argc == 2, "Usage: tube_verify <verification-scene.json>");
	std::ifstream input(argv[1]); require(input.good(), "Cannot read verification scene");
	json config; input >> config;
	const bool observation_only=config.value("observation_only",false);
	Cloth cloth;
	ClothParameters parameters;
	TubeScene scene = TubeScene::load(config, cloth, parameters);
	FabricMaterial &m = parameters.material;
	const double dt = scene.dt_s;
	const int steps = scene.steps;
	const Vector3D gravity = scene.gravity;
	scene.initialize(cloth);
	const size_t expected_triangles = 2*cloth.num_width_points*(cloth.num_height_points-1);
	const size_t expected_hinges = cloth.num_width_points*(3*cloth.num_height_points-4);
	require(cloth.fabric_mechanics.triangle_count() == expected_triangles, "Tube triangle topology mismatch");
	require(cloth.fabric_mechanics.hinge_count() == expected_hinges, "Tube hinge/seam topology mismatch");
	const double expected_mass = cloth.width*cloth.height*m.surface_density_kg_m2;
	SimulationCore core;
	SimulationMetrics initial = core.metrics(cloth,parameters,gravity);
	check(initial,expected_mass); print("initial",initial);
	const double initial_height = mean_height(cloth,m);
	double max_update = 0; int exhausted = 0;
	for (int i=0; i<steps; ++i) {
	  core.step(cloth,parameters,dt,gravity);
	  SimulationMetrics state = core.metrics(cloth,parameters,gravity); check(state,expected_mass);
	  check_ground(cloth,scene,m);
		if (scene.scenario=="grounded_collapse" && !observation_only) check_dimensions(state);
	  max_update = std::max(max_update,state.max_solver_update_m);
	  if (state.max_solver_update_m >= m.solver_tolerance) ++exhausted;
	  if (scene.scenario == "grounded_collapse" && (i+1)%100 == 0)
	    print("progress",state);
	}
	SimulationMetrics final = core.metrics(cloth,parameters,gravity); print("final",final);
	const double height_drop = initial_height-mean_height(cloth,m);
	double maximum_height = 0;
	for (const auto &p : cloth.point_masses) maximum_height=std::max(maximum_height,p.position.y);
	std::cout << "[motion] mean_height_drop_m=" << height_drop
	          << " maximum_height_m=" << maximum_height << '\n';
	if (scene.scenario == "grounded_collapse" && !observation_only)
	  require(height_drop >= 0.25*cloth.height && maximum_height <= 0.75*cloth.height,
	          "Unsupported grounded tube did not substantially collapse");
	std::vector<Vector3D> positions;
	for (const auto &p : cloth.point_masses) positions.push_back(p.position);
	core.reset(cloth);
	SimulationMetrics reset = core.metrics(cloth,parameters,gravity);
	require(reset.steps == 0 && reset.time_seconds == 0 && reset.kinetic_energy_j == 0, "Reset state mismatch");
	for (const auto &p : cloth.point_masses) require((p.position-p.start_position).norm() == 0,"Reset position mismatch");
	scene.perturb(cloth);
	for (int i=0; i<steps; ++i) core.step(cloth,parameters,dt,gravity);
	double replay_error = 0;
	for (size_t i=0; i<positions.size(); ++i)
	  replay_error = std::max(replay_error,(positions[i]-cloth.point_masses[i].position).norm());
	require(replay_error <= 1e-12, "Deterministic replay mismatch");
	std::cout << "[numerical_checks] PASS replay_error_m=" << replay_error
			  << " max_solver_update_m=" << max_update << " steps_above_update_tolerance=" << exhausted
			  << '/' << steps << '\n';
	std::cout << "[limitations] Uncalibrated textile; surface contact enabled, no general convergence certification."
			  << " Energy changes and motion are model observations, not real-world validation.\n";
	return 0;
  } catch (const std::exception &e) {
	std::cerr << "[verification_failed] " << e.what() << '\n'; return 1;
  }
}
