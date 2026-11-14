#include "SimulationWorker.h"
#include <algorithm>
#include <cmath>
#include <chrono>
#include <iostream>
#include <stdexcept>
#include <thread>

namespace {
void require(bool condition,const char *message) {
  if (!condition) throw std::runtime_error(message);
}
void make_sheet(Cloth &cloth,ClothParameters &parameters) {
  cloth.width=0.2; cloth.height=1;
  cloth.num_width_points=5; cloth.num_height_points=12;
  cloth.orientation=HORIZONTAL; cloth.thickness=0.0005;
  for (int x=0;x<cloth.num_width_points;++x) cloth.pinned.push_back({x,0});
  cloth.buildGrid(); cloth.buildClothMesh();
  parameters.use_fabric_mechanics=true;
  parameters.material.surface_density_kg_m2=0.083;
  parameters.material.circumferential_stiffness_n_m=3000;
  parameters.material.axial_stiffness_n_m=3000;
  parameters.material.bending_rigidity_n_m=1e-5;
  parameters.material.solver_iterations=80;
  parameters.material.solver_tolerance=1e-8;
  parameters.material.strain_limit=0.04;
  parameters.material.contact.distance_m=0.0005;
  cloth.fabric_mechanics.initialize(cloth.point_masses,cloth.clothMesh->triangles,
                                    cloth.width,cloth.height);
  cloth.fabric_reference_initialized=true;
}
void drape() {
  Cloth cloth; ClothParameters parameters; make_sheet(cloth,parameters);
  SimulationCore core; const Vector3D gravity(0,-9.81,0);
  auto initial=core.metrics(cloth,parameters,gravity);
  double max_strain=0;
  for (int i=0;i<100;++i) {
    core.step(cloth,parameters,0.005,gravity);
    const auto state=core.metrics(cloth,parameters,gravity);
    require(state.max_pin_displacement_m==0,"Draping sheet attachment moved");
    require(state.geometry.nonfinite_point_count==0 &&
            state.geometry.degenerate_triangle_count==0,"Invalid draping geometry");
    require(state.strain.max_directional_strain<=0.03,"Draping sheet changed length by more than 3%");
    require(std::abs(state.strain.area_ratio-1)<=0.03,"Draping sheet changed area by more than 3%");
    require(state.strain.min_triangle_area_ratio>=0.94,"Draping element lost area");
    max_strain=std::max(max_strain,state.strain.max_directional_strain);
  }
  const auto final=core.metrics(cloth,parameters,gravity);
  const double drop=(initial.gravitational_energy_j-final.gravitational_energy_j)/(initial.mass_kg*9.81);
  require(drop>0.1,"Sheet did not drape under gravity");
  std::cout << "[drape] height_drop_m=" << drop << " max_strain=" << max_strain
            << " area_ratio=" << final.strain.area_ratio << '\n';
}
double ground_slide(double friction) {
  Cloth cloth; ClothParameters parameters;
  cloth.width=0.1; cloth.height=0.1; cloth.num_width_points=2; cloth.num_height_points=2;
  cloth.orientation=HORIZONTAL; cloth.thickness=0.0005;
  cloth.buildGrid();
  for (auto &p:cloth.point_masses) {
    p.position.y=0.00049; p.start_position=p.position; p.last_position=p.position;
  }
  cloth.buildClothMesh();
  parameters.use_fabric_mechanics=true;
  parameters.material.surface_density_kg_m2=0.083;
  parameters.material.circumferential_stiffness_n_m=3000;
  parameters.material.axial_stiffness_n_m=3000;
  parameters.material.contact.distance_m=0.0005;
  parameters.material.damping_rate_per_s=0;
  parameters.material.solver_tolerance=1e-7;
  parameters.material.strain_limit=0.04;
  GroundSettings ground; ground.enabled=true; ground.friction=friction;
  cloth.surface_contact.set_ground(ground);
  SimulationCore core; const Vector3D gravity(0,-9.81,0);
  for (int i=0;i<40;++i) core.step(cloth,parameters,0.005,gravity);
  const double start=cloth.point_masses[0].position.x;
  for (auto &v:cloth.fabric_mechanics.velocities) v=Vector3D(1,0,0);
  for (int i=0;i<100;++i) {
    core.step(cloth,parameters,0.005,gravity);
    auto metrics=core.metrics(cloth,parameters,gravity);
    require(metrics.strain.max_directional_strain<0.005,"Coupled friction distorted the sliding sheet");
    for (const auto &p:cloth.point_masses)
      require(p.position.y>=0.00025-parameters.material.contact.tolerance_m,"Sliding sheet crossed the floor");
  }
  return cloth.point_masses[0].position.x-start;
}
SimulationSnapshot wait_snapshot(SimulationWorker &worker) {
  const auto deadline=std::chrono::steady_clock::now()+std::chrono::seconds(15);
  SimulationSnapshot snapshot;
  while (!worker.poll(snapshot)) {
    require(worker.busy(),"Expected snapshot was discarded");
    require(std::chrono::steady_clock::now()<deadline,"Worker did not complete");
    std::this_thread::sleep_for(std::chrono::milliseconds(1));
  }
  return snapshot;
}
void asynchronous_reset_and_errors() {
  Cloth display; ClothParameters parameters; make_sheet(display,parameters);
  SimulationWorker worker(display,GroundSettings{});
  const Vector3D gravity(0,-9.81,0);
  const auto before=display.point_masses.front().position;
  const auto start=std::chrono::steady_clock::now();
  require(worker.start_update(parameters,0.005,gravity,{},2000,1),"Worker did not start");
  const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  require(elapsed<0.25,"Submitting physics blocked the caller");
  require((display.point_masses.front().position-before).norm()==0,"Worker modified display mesh");
  display.reset();
  worker.request_reset(display);
  const auto deadline=std::chrono::steady_clock::now()+std::chrono::seconds(15);
  while (worker.busy()) {
    SimulationSnapshot stale;
    require(!worker.poll(stale),"Pre-reset snapshot was published after reset");
    require(std::chrono::steady_clock::now()<deadline,"Reset did not cancel the outstanding batch");
    std::this_thread::sleep_for(std::chrono::milliseconds(1));
  }
  for (const auto &p:display.point_masses)
    require((p.position-p.start_position).norm()==0,"Cancelled worker modified reset display geometry");
  require(worker.start_update(parameters,0.005,gravity,{},1,1),"Reset worker did not restart");
  auto snapshot=wait_snapshot(worker);
  require(snapshot.metrics.steps==1,"Reset did not restart physics time");
  Cloth expected; ClothParameters expected_parameters; make_sheet(expected,expected_parameters);
  SimulationCore direct; direct.step(expected,expected_parameters,0.005,gravity);
  snapshot.apply(display);
  for (size_t i=0;i<display.point_masses.size();++i)
    require((display.point_masses[i].position-expected.point_masses[i].position).norm()<1e-12,
            "Asynchronous reset/replay differs from the direct solver");
  parameters.material.surface_density_kg_m2=-1;
  require(worker.start_update(parameters,0.005,gravity,{},1,1),"Failure probe did not start");
  bool rejected=false;
  try { wait_snapshot(worker); } catch (const std::invalid_argument &) { rejected=true; }
  require(rejected && !worker.busy(),"Worker swallowed the simulation error");
  std::cout << "[worker] submit_s=" << elapsed << " reset/replay and error propagation PASS\n";
}
}
int main() {
  try {
    drape();
    const double free_slide=ground_slide(0),rough_slide=ground_slide(0.4);
    require(free_slide>0.4 && rough_slide>=0 && rough_slide<0.75*free_slide,
            "Ground friction did not stop sliding relative to the frictionless baseline");
    std::cout << "[sliding] frictionless_m=" << free_slide << " friction_m=" << rough_slide << '\n';
    asynchronous_reset_and_errors();
    return 0;
  } catch (const std::exception &error) {
    std::cerr << "[fabric_verification_failed] " << error.what() << '\n';
    return 1;
  }
}
