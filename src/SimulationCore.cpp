#include "SimulationCore.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

void SimulationCore::step(Cloth &cloth, ClothParameters &parameters, double dt,
							const Vector3D &gravity, vector<CollisionObject *> *collisions,
						  int contact_substeps) {
	if (contact_substeps < 1 || !std::isfinite(dt) || dt <= 0 || !std::isfinite(gravity.x) ||
	  !std::isfinite(gravity.y) || !std::isfinite(gravity.z))
	throw std::invalid_argument("Invalid fixed timestep or gravity");
  vector<CollisionObject *> empty;
  // Preserve the legacy point-contact correction cadence for viewer callers.
	cloth.simulate(1.0 / (dt * contact_substeps), contact_substeps, &parameters,
				 {gravity}, collisions ? collisions : &empty);
  time_seconds += dt;
  ++steps;
}

void SimulationCore::reset(Cloth &cloth) {
  cloth.reset();
  time_seconds = 0;
  steps = 0;
}

SimulationMetrics SimulationCore::metrics(const Cloth &cloth, const ClothParameters &parameters,
										  const Vector3D &gravity) const {
  SimulationMetrics m;
  m.time_seconds = time_seconds; m.steps = steps;
  m.geometry = cloth.compute_geometry_diagnostics();
	m.contact = cloth.surface_contact.diagnostics();
  if (!parameters.use_fabric_mechanics || !cloth.fabric_reference_initialized)
	return m;
  m.elastic_energy_j = cloth.fabric_mechanics.elastic_energy(cloth.point_masses,parameters.material,
      parameters.enable_structural_constraints,parameters.enable_shearing_constraints,
      parameters.enable_bending_constraints);
  m.strain = cloth.fabric_mechanics.strain_diagnostics(cloth.point_masses);
  m.max_solver_update_m = cloth.fabric_mechanics.last_max_update();
  m.solver_iterations = cloth.fabric_mechanics.last_iterations();
  for (size_t i=0; i<cloth.point_masses.size(); ++i) {
	const PointMass &p = cloth.point_masses[i];
	double mass = cloth.fabric_mechanics.mass(i,parameters.material);
	const Vector3D &v = cloth.fabric_mechanics.velocities.at(i);
	if (!std::isfinite(v.x) || !std::isfinite(v.y) || !std::isfinite(v.z))
	  throw std::runtime_error("Nonfinite simulation velocity");
	m.mass_kg += mass;
	m.kinetic_energy_j += 0.5*mass*v.norm2();
	m.gravitational_energy_j -= mass*dot(gravity,p.position);
	if (p.pinned) m.max_pin_displacement_m = std::max(m.max_pin_displacement_m,(p.position-p.start_position).norm());
  }
  if (!std::isfinite(m.elastic_energy_j) || !std::isfinite(m.kinetic_energy_j) ||
	  !std::isfinite(m.gravitational_energy_j)) throw std::runtime_error("Nonfinite simulation energy");
  return m;
}
