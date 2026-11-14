#include "SurfaceContact.h"
#include "TubeScene.h"
#include "SimulationCore.h"
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool x,const char *message) { if(!x) throw std::runtime_error(message); }
std::vector<Vector3D> positions(const std::vector<PointMass> &p) {
  std::vector<Vector3D> x; for(const auto &v:p) x.push_back(v.position); return x;
}
struct Patch {
  std::vector<PointMass> p;
  std::vector<Triangle> triangles;
  std::vector<Triangle *> faces;
  SurfaceContact contact;
  Patch(const std::vector<Vector3D> &x,const std::vector<std::array<size_t,3>> &f,int pinned) {
	p.reserve(x.size()); for(size_t i=0;i<x.size();++i) p.emplace_back(x[i],int(i)<pinned);
	triangles.reserve(f.size());
	for(auto ids:f) triangles.emplace_back(&p[ids[0]],&p[ids[1]],&p[ids[2]],Vector3D(),Vector3D(),Vector3D());
	for(auto &t:triangles) faces.push_back(&t);
	contact.initialize(p,faces);
  }
};
void vertex_face() {
  Patch patch({Vector3D(-1,-1,0),Vector3D(1,-1,0),Vector3D(0,1,0),
			   Vector3D(0,0,0.1),Vector3D(0.05,0,0.1),Vector3D(0,0.05,0.1)},
			  {{{0,1,2}},{{3,4,5}}},3);
  auto start=positions(patch.p);
  for(size_t i=3;i<6;++i) patch.p[i].position.z=-0.1;
  ContactSettings settings; std::vector<double> w={0,0,0,1,1,1};
  patch.contact.resolve(patch.p,start,w,settings);
  require(patch.contact.diagnostics().ccd_hits>0,"Vertex-face CCD missed tunneling");
  for(size_t i=3;i<6;++i) require(patch.p[i].position.z>=0.0005-1e-7,"Vertex passed through face");
  for(size_t i=0;i<3;++i) require((patch.p[i].position-start[i]).norm()==0,"Contact moved pin");
}
void coherent_motion() {
  Patch patch({Vector3D(-1,-1,0),Vector3D(1,-1,0),Vector3D(0,1,0),
               Vector3D(-1,-1,0.001001),Vector3D(1,-1,0.001001),Vector3D(0,1,0.001001)},
              {{{0,1,2}},{{3,4,5}}},0);
  const auto start=positions(patch.p);
  const Vector3D motion(0.1,0.1,0.1);
  for (auto &p:patch.p) p.position+=motion;
  ContactSettings settings;
  patch.contact.resolve(patch.p,start,{1,1,1,1,1,1},settings);
  require(patch.contact.diagnostics().ccd_hits==0,"Certified coherent motion still invoked conservative CCD hits");
  for (size_t i=0;i<patch.p.size();++i)
    require((patch.p[i].position-start[i]-motion).norm()<1e-12,"Collision-free coherent motion was limited");
  auto sliding_start=positions(patch.p);
  for (size_t i=3;i<6;++i) patch.p[i].position.x+=0.1;
  patch.contact.begin_step();
  patch.contact.resolve(patch.p,sliding_start,{1,1,1,1,1,1},settings);
  require(patch.contact.diagnostics().ccd_hits==0,"Certified separated sliding still invoked CCD hits");
  for (size_t i=3;i<6;++i)
    require(std::abs(patch.p[i].position.x-sliding_start[i].x-0.1)<1e-12,"Safe tangential sliding was limited");
}
void ground_barrier_gradient() {
  Patch patch({Vector3D(0,0,0),Vector3D(1,0.001,0),Vector3D(0,0.001,1)},
              {{{0,1,2}}},1);
  const auto start=positions(patch.p);
  GroundSettings ground; ground.enabled=true;
  patch.contact.set_ground(ground);
  for (size_t i=1;i<3;++i) patch.p[i].position+=Vector3D(0.02,-0.0006,0);
  ContactSettings settings; settings.enabled=false; settings.distance_m=0.0005;
  const auto terms=patch.contact.barriers(patch.p,settings);
  require(terms.size()==2,"Resting free vertices have no ground barriers");
  auto energy=[&]() {
    double sum=0;
    for (const auto &term:patch.contact.barriers(patch.p,settings)) sum+=term.energy;
    return sum;
  };
  const double y=patch.p[1].position.y,epsilon=1e-8;
  patch.p[1].position.y=y+epsilon; const double plus=energy();
  patch.p[1].position.y=y-epsilon; const double minus=energy();
  patch.p[1].position.y=y;
  require(std::abs((plus-minus)/(2*epsilon)-terms[0].first)<1e-10,
          "Ground barrier force does not match its energy gradient");
}
void edge_edge() {
  Patch patch({Vector3D(-1,0,0),Vector3D(1,0,0),Vector3D(0,-1,0),
			   Vector3D(0,-0.5,0.1),Vector3D(0,0.5,0.1),Vector3D(1,0,0.1)},
			  {{{0,1,2}},{{3,4,5}}},3);
  auto start=positions(patch.p);
  for(size_t i=3;i<6;++i) patch.p[i].position.z=-0.1;
  ContactSettings settings; patch.contact.resolve(patch.p,start,{0,0,0,1,1,1},settings);
  require(patch.contact.diagnostics().edge_edge_contacts>0,"Edge-edge contact missing");
  require(patch.contact.minimum_distance(patch.p,settings.distance_m)>=0.0005-1e-7,"Edge crossing remains");
}
double slide(double friction) {
  Patch patch({Vector3D(-1,-1,0),Vector3D(1,-1,0),Vector3D(0,1,0),
			   Vector3D(0,0,0.01),Vector3D(0.05,0,0.01),Vector3D(0,0.05,0.01)},
			  {{{0,1,2}},{{3,4,5}}},3);
  auto start=positions(patch.p);
  for(size_t i=3;i<6;++i) patch.p[i].position+=Vector3D(0.01,0,-0.02);
  ContactSettings settings; settings.friction=friction;
  patch.contact.resolve(patch.p,start,{0,0,0,1,1,1},settings);
  return patch.p[3].position.x;
}
void folded_tube() {
  Cloth cloth; cloth.width=1; cloth.height=2; cloth.num_width_points=8; cloth.num_height_points=12;
  cloth.thickness=0.001; cloth.orientation=VERTICAL; cloth.wrap_width=true;
  for(int x=0;x<8;++x) cloth.pinned.push_back({x,0});
  cloth.buildGrid(); cloth.buildClothMesh();
  ClothParameters parameters; parameters.use_fabric_mechanics=true;
  parameters.material.contact.distance_m=0.001;
  cloth.fabric_mechanics.initialize(cloth.point_masses,cloth.clothMesh->triangles,1,2);
  cloth.fabric_reference_initialized=true;
  FabricMaterial membrane=parameters.material; membrane.bending_rigidity_n_m=0;
  require(cloth.fabric_mechanics.elastic_energy(cloth.point_masses,membrane)<1e-10,
          "Polygonal tube has membrane reference prestress");
  // Bend the upper half around a radius larger than the tube radius.
  for(auto &p:cloth.point_masses) {
	if(p.position.y<=1) continue;
	double theta=(p.position.y-1)/0.5;
	double radial=0.5-p.position.x;
	p.position=Vector3D(0.5-radial*std::cos(theta),1+radial*std::sin(theta),p.position.z);
	p.last_position=p.position;
  }
  SimulationCore core;
  for(int i=0;i<10;++i) core.step(cloth,parameters,0.001,Vector3D(0,-9.81,0));
  require(cloth.surface_contact.minimum_distance(cloth.point_masses,0.001)>=0.0005-1e-7,"Folded tube clearance failure");
  require(core.metrics(cloth,parameters,Vector3D(0,-9.81,0)).max_pin_displacement_m==0,"Folded tube pin moved");
}
double grounded_slide(double friction, bool self_contact) {
  Patch patch({Vector3D(0,0,0),Vector3D(1,0.01,0),Vector3D(0,0.01,1)},
              {{{0,1,2}}},1);
  GroundSettings ground; ground.enabled=true; ground.friction=friction;
  patch.contact.set_ground(ground);
  auto start=positions(patch.p);
  for (size_t i=1;i<3;++i) patch.p[i].position+=Vector3D(0.02,-0.02,0);
  ContactSettings settings; settings.enabled=self_contact;
  patch.contact.resolve(patch.p,start,{0,1,1},settings);
  require((patch.p[0].position-start[0]).norm()==0,"Ground moved base pin");
  for (size_t i=1;i<3;++i)
    require(patch.p[i].position.y>=0.5*settings.distance_m-settings.tolerance_m,
            "Ground failed to stop crossing");
  start=positions(patch.p);
  for (size_t i=1;i<3;++i) patch.p[i].position.y-=0.0001;
  patch.contact.resolve(patch.p,start,{0,1,1},settings);
  for (size_t i=1;i<3;++i)
    require(patch.p[i].position.y>=0.5*settings.distance_m-settings.tolerance_m,
            "Resting ground contact failed");
  return patch.p[1].position.x;
}
void bilateral_stretch() {
  Patch patch({Vector3D(0,0,0),Vector3D(1,0,0),Vector3D(0,1,0)},
              {{{0,1,2}}},1);
  Triangle &triangle=patch.triangles[0];
  triangle.uv1=Vector3D(0,0,0); triangle.uv2=Vector3D(1,0,0); triangle.uv3=Vector3D(0,1,0);
  FabricMechanics mechanics; mechanics.initialize(patch.p,patch.faces,1,1);
  FabricMaterial material; material.bending_rigidity_n_m=0;
  require(mechanics.elastic_energy(patch.p,material)<1e-20,"Flat reference has prestress");
  patch.p[1].position.x=0.9; patch.p[2].position.y=0.9;
  require(mechanics.elastic_energy(patch.p,material)>0,"Bilateral stretch behavior changed");
  auto compressed=positions(patch.p);
  const double compression_energy=mechanics.elastic_energy(patch.p,material);
  mechanics.solve(patch.p,material,0.005,true,true,false);
  require(patch.p[1].position.x>compressed[1].x,"Compressed fabric did not restore its length");
  require(mechanics.elastic_energy(patch.p,material)<compression_energy,"Compression solve did not relax strain");
  patch.p[1].position.x=1.1;
  const double energy=mechanics.elastic_energy(patch.p,material);
  require(energy>0,"Tension energy missing");
  mechanics.solve(patch.p,material,0.005,true,true,false);
  require(mechanics.elastic_energy(patch.p,material)<energy,"Stretch solve failed to relax strain");
  material.tension_only_stretch=true;
  bool rejected=false;
  try { material.validate(); } catch (const std::invalid_argument &) { rejected=true; }
  require(rejected,"Mesh-shortening material mode was not rejected");
}
void mass_weighting_and_rejection() {
  Patch patch({Vector3D(-1,-1,0),Vector3D(1,-1,0),Vector3D(0,1,0),
			   Vector3D(0,0,0.01),Vector3D(0.05,0,0.01),Vector3D(0,0.05,0.01)},
			  {{{0,1,2}},{{3,4,5}}},0);
  auto start=positions(patch.p);
  for(size_t i=3;i<6;++i) patch.p[i].position.z=-0.01;
  std::vector<double> inverse_mass={0.5,0.5,0.5,1,1,1};
  Vector3D before(0,0,0);
  for(size_t i=0;i<6;++i) before+=patch.p[i].position/inverse_mass[i];
  ContactSettings settings;
  patch.contact.resolve(patch.p,start,inverse_mass,settings);
  Vector3D after(0,0,0);
  for(size_t i=0;i<6;++i) after+=patch.p[i].position/inverse_mass[i];
  require((after-before).norm()<1e-8,"Contact violates mass-weighted center of mass");
  for(size_t i=3;i<6;++i) patch.p[i].position.z=0;
  start=positions(patch.p);
  for(size_t i=0;i<3;++i) { patch.p[i].position.z=0; start[i].z=0; }
  bool rejected=false;
  try { patch.contact.resolve(patch.p,start,inverse_mass,settings); }
  catch(const std::runtime_error &) { rejected=true; }
  require(rejected,"Initially intersecting surfaces were not rejected");
}
}
int main() {
  try {
	std::cout<<"vertex-face"<<std::endl; vertex_face();
    coherent_motion();
    ground_barrier_gradient();
	std::cout<<"edge-edge"<<std::endl; edge_edge();
	require(slide(0.5)<slide(0),"Friction did not reduce slip");
	mass_weighting_and_rejection();
	require(grounded_slide(0.4,true)<grounded_slide(0,true),"Ground friction did not reduce slip");
	grounded_slide(0.4,false);
	bilateral_stretch();
	std::cout<<"folded tube"<<std::endl; folded_tube();
	std::cout<<"PASS: vertex-face tunneling, edge-edge crossing, pins, friction, folded tube\n";
	return 0;
  } catch(const std::exception &e) { std::cerr<<"FAIL: "<<e.what()<<'\n'; return 1; }
}
