#include "SimulationWorker.h"
#include <chrono>
#include <stdexcept>

void SimulationSnapshot::apply(Cloth &cloth) const {
  if (points.size()!=cloth.point_masses.size())
    throw std::invalid_argument("Simulation snapshot topology mismatch");
  for (size_t i=0;i<points.size();++i) {
    cloth.point_masses[i].position=points[i].position;
    cloth.point_masses[i].last_position=points[i].last_position;
  }
  cloth.fabric_mechanics.velocities=velocities;
}
SimulationWorker::SimulationWorker(const Cloth &source, const GroundSettings &ground) {
  physics.width=source.width; physics.height=source.height;
  physics.num_width_points=source.num_width_points;
  physics.num_height_points=source.num_height_points;
  physics.thickness=source.thickness; physics.orientation=source.orientation;
  physics.wrap_width=source.wrap_width; physics.pinned=source.pinned;
  physics.buildGrid();
  if (physics.point_masses.size()!=source.point_masses.size())
    throw std::invalid_argument("Simulation worker topology mismatch");
  for (size_t i=0;i<source.point_masses.size();++i) {
    const auto &p=source.point_masses[i];
    auto &q=physics.point_masses[i];
    q.position=p.position; q.last_position=p.last_position;
    q.start_position=p.start_position; q.pinned=p.pinned;
  }
  for (auto &spring:physics.springs)
    spring.rest_length=(spring.pm_a->start_position-spring.pm_b->start_position).norm();
  physics.buildClothMesh();
  physics.surface_contact.set_ground(ground);
  if (source.fabric_reference_initialized) {
    physics.fabric_mechanics.initialize(physics.point_masses,physics.clothMesh->triangles,
                                        physics.width,physics.height);
    physics.fabric_reference_initialized=true;
    physics.fabric_mechanics.velocities=source.fabric_mechanics.velocities;
  }
}
SimulationWorker::~SimulationWorker() {
  stop_after_step();
  if (pending.valid()) pending.wait();
}
bool SimulationWorker::start_update(ClothParameters parameters, double dt,
    Vector3D gravity, std::vector<CollisionObject *> collisions, int steps,
    int contact_substeps) {
  if (busy()) return false;
  if (steps<1) throw std::invalid_argument("Simulation update must contain at least one step");
  stop_batch.store(false);
  const uint64_t update_generation=generation;
  const bool reset=reset_requested;
  const auto reset_state=reset_points;
  reset_requested=false;
  pending=std::async(std::launch::async,
      [this,parameters,dt,gravity,collisions,steps,contact_substeps,update_generation,reset,reset_state]() mutable {
        if (reset) {
          core.reset(physics);
          for (size_t i=0;i<reset_state.size();++i) {
            physics.point_masses[i].position=reset_state[i].position;
            physics.point_masses[i].last_position=reset_state[i].last_position;
          }
        }
        for (int i=0;i<steps;++i) {
          core.step(physics,parameters,dt,gravity,&collisions,contact_substeps);
          if (stop_batch.load()) break;
        }
        SimulationSnapshot snapshot;
        snapshot.generation=update_generation;
        for (const auto &p:physics.point_masses)
          snapshot.points.push_back({p.position,p.last_position});
        snapshot.velocities=physics.fabric_mechanics.velocities;
        snapshot.metrics=core.metrics(physics,parameters,gravity);
        return snapshot;
      });
  return true;
}
bool SimulationWorker::poll(SimulationSnapshot &snapshot) {
  if (!busy() || pending.wait_for(std::chrono::seconds(0))!=std::future_status::ready)
    return false;
  auto result=pending.get();
  if (result.generation!=generation) return false;
  snapshot=std::move(result);
  return true;
}
void SimulationWorker::request_reset(const Cloth &source) {
  if (source.point_masses.size()!=physics.point_masses.size())
    throw std::invalid_argument("Simulation reset topology mismatch");
  ++generation;
  stop_after_step();
  reset_points.clear();
  for (const auto &p:source.point_masses) reset_points.push_back({p.position,p.last_position});
  reset_requested=true;
}
