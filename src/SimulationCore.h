#ifndef SIMULATION_CORE_H
#define SIMULATION_CORE_H
#include "cloth.h"
#include <cstdint>

struct SimulationMetrics {
  double time_seconds = 0;
  uint64_t steps = 0;
  double mass_kg = 0;
  double kinetic_energy_j = 0;
  double elastic_energy_j = 0;
  double gravitational_energy_j = 0;
  double max_pin_displacement_m = 0;
  double max_solver_update_m = 0;
  int solver_iterations = 0;
  Cloth::GeometryDiagnostics geometry;
  ContactDiagnostics contact;
  FabricStrainDiagnostics strain;
};

class SimulationCore {
public:
  void step(Cloth &cloth, ClothParameters &parameters, double dt,
			const Vector3D &gravity, vector<CollisionObject *> *collisions = nullptr,
			int contact_substeps = 1);
  void reset(Cloth &cloth);
  SimulationMetrics metrics(const Cloth &cloth, const ClothParameters &parameters,
							const Vector3D &gravity) const;
private:
  double time_seconds = 0;
  uint64_t steps = 0;
};
#endif
