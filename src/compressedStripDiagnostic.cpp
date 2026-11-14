#include "SimulationCore.h"
#include <cmath>
#include <iostream>
#include <iomanip>
#include <stdexcept>

int main() {
  try {
	Cloth cloth;
	cloth.width=0.1; cloth.height=0.5;
	cloth.num_width_points=5; cloth.num_height_points=25;
	cloth.thickness=0.0005; cloth.orientation=HORIZONTAL; cloth.wrap_width=false;
	for(int x=0;x<5;++x) { cloth.pinned.push_back({x,0}); cloth.pinned.push_back({x,24}); }
	cloth.buildGrid(); cloth.buildClothMesh();
	ClothParameters parameters; parameters.use_fabric_mechanics=true;
	auto &m=parameters.material;
	m.surface_density_kg_m2=0.083;
	m.circumferential_stiffness_n_m=3000; m.axial_stiffness_n_m=3000;
	m.shear_stiffness_n_m=100; m.bending_rigidity_n_m=1e-5;
	m.strain_limit=0.04; m.solver_iterations=20;
	m.contact.enabled=false;
	cloth.fabric_mechanics.initialize(cloth.point_masses,cloth.clothMesh->triangles,cloth.width,cloth.height);
	cloth.fabric_reference_initialized=true;
	const double pi=3.14159265358979323846;
	for(auto &p:cloth.point_masses) if(!p.pinned) {
	  p.position.y+=0.0001*std::sin(pi*p.position.z/cloth.height);
	  p.last_position=p.position;
	}
	SimulationCore core;
	double maximum_deflection=0;
	int exhausted=0;
	for(int step=0;step<200;++step) {
	  double shortening=0.005*std::min(1.0,double(step+1)/100);
	  for(int x=0;x<5;++x) {
		auto &p=cloth.point_masses[24*5+x];
		p.position.z=cloth.height-shortening; p.last_position=p.position;
	  }
	  core.step(cloth,parameters,0.01,Vector3D(0,0,0));
	  auto state=core.metrics(cloth,parameters,Vector3D(0,0,0));
	  if(state.geometry.nonfinite_point_count || state.geometry.degenerate_triangle_count)
		throw std::runtime_error("Invalid strip geometry");
	  if(std::abs(state.mass_kg-0.00415)>1e-12) throw std::runtime_error("Strip mass mismatch");
	  if(state.max_solver_update_m>=m.solver_tolerance) ++exhausted;
	  maximum_deflection=0;
	  for(const auto &p:cloth.point_masses) maximum_deflection=std::max(maximum_deflection,std::abs(p.position.y-1));
	  if((step+1)%50==0) std::cout<<std::setprecision(12)<<"[strip] time_s="<<state.time_seconds
		<<" shortening_m="<<shortening<<" transverse_deflection_m="<<maximum_deflection
		<<" elastic_j="<<state.elastic_energy_j<<" kinetic_j="<<state.kinetic_energy_j
		<<" solver_update_m="<<state.max_solver_update_m<<" iterations="<<state.solver_iterations<<'\n';
	  for(int x=0;x<5;++x) {
		if(cloth.point_masses[x].position.z!=0 || cloth.point_masses[120+x].position.z!=cloth.height-shortening)
		  throw std::runtime_error("Prescribed strip endpoint moved");
	  }
	}
	std::cout<<"[numerical_checks] PASS steps_above_update_tolerance="<<exhausted
	  <<"/200; observed deflection is not a calibrated buckling acceptance criterion. Contact disabled to isolate mechanics.\n";
	return 0;
  } catch(const std::exception &e) { std::cerr<<"[strip_failed] "<<e.what()<<'\n'; return 1; }
}
