#ifndef SIMULATION_WORKER_H
#define SIMULATION_WORKER_H
#include "SimulationCore.h"
#include <atomic>
#include <future>

struct SimulationSnapshot {
  struct PointState { Vector3D position, last_position; };
  std::vector<PointState> points;
  std::vector<Vector3D> velocities;
  SimulationMetrics metrics;
  uint64_t generation = 0;
  void apply(Cloth &cloth) const;
};

// Physics owns a separate mesh; only complete snapshots cross to the renderer.
class SimulationWorker {
public:
  SimulationWorker(const Cloth &source, const GroundSettings &ground);
  ~SimulationWorker();
  bool busy() const { return pending.valid(); }
  bool start_update(ClothParameters parameters, double dt, Vector3D gravity,
                    std::vector<CollisionObject *> collisions, int steps,
                    int contact_substeps);
  bool poll(SimulationSnapshot &snapshot);
  void stop_after_step() { stop_batch.store(true); }
  void request_reset(const Cloth &source);
private:
  Cloth physics;
  SimulationCore core;
  std::future<SimulationSnapshot> pending;
  std::atomic<bool> stop_batch{false};
  uint64_t generation = 0;
  bool reset_requested = false;
  std::vector<SimulationSnapshot::PointState> reset_points;
};
#endif
