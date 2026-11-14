#include "FabricMechanics.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <limits>
#include <stdexcept>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#include <Eigen/Eigenvalues>

namespace {
struct Dual {
  double value;
  std::array<double, 12> grad;
  Dual(double v = 0.0) : value(v), grad{} {}
};
Dual operator+(const Dual &a, const Dual &b) {
  Dual r(a.value + b.value);
  for (int i = 0; i < 12; ++i) r.grad[i] = a.grad[i] + b.grad[i];
  return r;
}
Dual operator-(const Dual &a, const Dual &b) {
  Dual r(a.value - b.value);
  for (int i = 0; i < 12; ++i) r.grad[i] = a.grad[i] - b.grad[i];
  return r;
}
Dual operator*(const Dual &a, const Dual &b) {
  Dual r(a.value * b.value);
  for (int i = 0; i < 12; ++i)
	r.grad[i] = a.grad[i] * b.value + a.value * b.grad[i];
  return r;
}
Dual operator/(const Dual &a, const Dual &b) {
  Dual r(a.value / b.value);
  for (int i = 0; i < 12; ++i)
	r.grad[i] = (a.grad[i] - r.value * b.grad[i]) / b.value;
  return r;
}
Dual root(const Dual &a) {
  Dual r(std::sqrt(a.value));
  for (int i = 0; i < 12; ++i) r.grad[i] = a.grad[i] / (2.0 * r.value);
  return r;
}
using DVec = std::array<Dual, 3>;
DVec subtract(const DVec &a, const DVec &b) {
  return {{a[0]-b[0], a[1]-b[1], a[2]-b[2]}};
}
DVec cross_product(const DVec &a, const DVec &b) {
  return {{a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]}};
}
Dual inner(const DVec &a, const DVec &b) {
  return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
DVec normalize(const DVec &v) {
  Dual length = root(inner(v,v));
  return {{v[0]/length, v[1]/length, v[2]/length}};
}
Dual hinge_angle(const std::array<Vector3D, 4> &p) {
  std::array<DVec, 4> x;
  for (int i = 0; i < 4; ++i) {
	const double coords[] = {p[i].x, p[i].y, p[i].z};
	for (int j = 0; j < 3; ++j) {
	  x[i][j] = Dual(coords[j]);
	  x[i][j].grad[3*i+j] = 1.0;
	}
  }
  DVec edge = subtract(x[1],x[0]);
  DVec n0 = cross_product(edge, subtract(x[2],x[0]));
  DVec n1 = cross_product(subtract(x[3],x[0]), edge);
  if (inner(edge,edge).value < 1e-20 || inner(n0,n0).value < 1e-24 ||
	  inner(n1,n1).value < 1e-24)
	throw std::runtime_error("Degenerate fabric bending hinge");
  n0 = normalize(n0); n1 = normalize(n1);
  Dual y = inner(normalize(edge), cross_product(n0,n1));
  Dual z = inner(n0,n1);
  Dual angle(std::atan2(y.value,z.value));
  double denom = y.value*y.value+z.value*z.value;
  for (int i = 0; i < 12; ++i)
	angle.grad[i] = (z.value*y.grad[i]-y.value*z.grad[i])/denom;
  return angle;
}
double wrapped_angle(double a) { return std::atan2(std::sin(a),std::cos(a)); }
Eigen::Matrix2d metric(const Vector3D &u,const Vector3D &v) {
  Eigen::Matrix2d result;
  result << u.norm2(),dot(u,v),dot(u,v),v.norm2();
  return result;
}

}

void FabricMaterial::validate() const {
  if (tension_only_stretch)
    throw std::invalid_argument("tension_only_stretch permits mesh shortening and is no longer supported; use false");
  if (!std::isfinite(strain_limit) || strain_limit<0 || strain_limit>=1)
    throw std::invalid_argument("Fabric strain_limit must be in [0,1); zero disables strain limiting");
	contact.validate();
  const double positive[] = {surface_density_kg_m2, circumferential_stiffness_n_m,
							axial_stiffness_n_m, solver_tolerance};
  for (double v : positive)
	if (!std::isfinite(v) || v <= 0.0) throw std::invalid_argument("Fabric density, stretch stiffness and tolerance must be positive and finite");
  const double nonnegative[] = {shear_stiffness_n_m,bending_rigidity_n_m,damping_rate_per_s};
  for (double v : nonnegative)
	if (!std::isfinite(v) || v < 0.0) throw std::invalid_argument("Fabric shear, bending and damping must be nonnegative and finite");
  if (solver_iterations < 1 || solver_iterations > 1000)
	throw std::invalid_argument("Fabric solver_iterations must be in [1,1000]");
}

void FabricMechanics::initialize(const std::vector<PointMass> &points,
								const std::vector<Triangle *> &triangles,
								double circumference, double height) {
  if (points.empty() || triangles.empty() || !std::isfinite(circumference) ||
	  !std::isfinite(height) || circumference <= 0 || height <= 0)
	throw std::invalid_argument("Fabric requires a positive reference surface");
  elements.clear(); hinges.clear(); vertex_areas.assign(points.size(),0.0);
  reference_area_m2 = 0.0;
  struct EdgeInfo { size_t a,b,opposite; double area; };
  std::map<std::pair<size_t,size_t>,EdgeInfo> edges;
  for (const Triangle *t : triangles) {
	Element e;
	e.ids = {{size_t(t->pm1-points.data()),size_t(t->pm2-points.data()),size_t(t->pm3-points.data())}};
	Vector3D uv[] = {t->uv1,t->uv2,t->uv3};
	double u1 = (uv[1].x-uv[0].x)*circumference;
	double v1 = (uv[1].y-uv[0].y)*height;
	double u2 = (uv[2].x-uv[0].x)*circumference;
	double v2 = (uv[2].y-uv[0].y)*height;
	double det = u1*v2-u2*v1;
	if (std::abs(det) < 1e-16) throw std::invalid_argument("Degenerate fabric material coordinates");
	e.area = 0.5*std::abs(det);
	e.du = {{(v1-v2)/det,v2/det,-v1/det}};
	e.dv = {{(u2-u1)/det,-u2/det,u1/det}};
	elements.push_back(e); reference_area_m2 += e.area;
	for (size_t id : e.ids) vertex_areas[id] += e.area/3.0;
	for (int k = 0; k < 3; ++k) {
	  size_t a=e.ids[k], b=e.ids[(k+1)%3], c=e.ids[(k+2)%3];
	  auto key = std::make_pair(std::min(a,b),std::max(a,b));
	  auto found = edges.find(key);
	  if (found == edges.end()) edges[key] = {a,b,c,e.area};
	  else {
		const EdgeInfo &other = found->second;
		if (other.a != b || other.b != a) throw std::invalid_argument("Inconsistent fabric winding");
		Hinge h; h.ids = {{other.a,other.b,other.opposite,c}};
		std::array<Vector3D,4> p;
		for (int j=0;j<4;++j) p[j]=points[h.ids[j]].start_position;
		h.initial_angle=hinge_angle(p).value;
		h.weight=3.0*(p[1]-p[0]).norm2()/(other.area+e.area);
		hinges.push_back(h);
	  }
	}
  }
  for (double area : vertex_areas)
	if (!(area > 0)) throw std::invalid_argument("Fabric vertex has no reference area");
  reset();
}

void FabricMechanics::reset() {
  velocities.assign(vertex_areas.size(),Vector3D(0,0,0));
  max_update=0; iterations_used=0;
}

double FabricMechanics::mass(size_t index, const FabricMaterial &material) const {
  return vertex_areas.at(index)*material.surface_density_kg_m2;
}

void FabricMechanics::solve(std::vector<PointMass> &points, const FabricMaterial &m,
							double dt, bool stretch, bool shear, bool bending,
							SurfaceContact *contact,const std::vector<Vector3D> *step_start) {
  m.validate();
  if (!std::isfinite(dt) || dt <= 0) throw std::invalid_argument("Invalid fabric timestep");
  std::vector<Vector3D> predicted;
  std::vector<double> inverse_mass(points.size(),0);
  std::vector<int> dof(points.size(),-1);
  int size=0;
  for (size_t i=0;i<points.size();++i) {
    predicted.push_back(points[i].position);
    if (!points[i].pinned) {
      dof[i]=size; size+=3;
      inverse_mass[i]=1.0/mass(i,m);
    }
  }
  iterations_used=0;
  max_update=0;
  if (size==0) return;
  if (step_start) {
    if (step_start->size()!=points.size()) throw std::invalid_argument("Fabric step start topology mismatch");
    for (size_t i=0;i<points.size();++i) points[i].position=(*step_start)[i];
  }
  const double barrier_stiffness=10*std::max(m.circumferential_stiffness_n_m,m.axial_stiffness_n_m);
  const double friction_epsilon=std::max(m.solver_tolerance,m.contact.tolerance_m);
  const auto lagged_contacts=contact ? contact->barriers(points,m.contact) : std::vector<ContactBarrier>{};
  std::vector<Vector3D> friction_start;
  for (const auto &p:points) friction_start.push_back(p.position);
  auto tangent_displacement=[&](const ContactBarrier &term) {
    Vector3D relative(0,0,0);
    for (int j=0;j<term.count;++j)
      relative+=(points[term.ids[j]].position-friction_start[term.ids[j]])*term.weights[j];
    return relative-term.normal*dot(relative,term.normal);
  };
  auto objective=[&]() {
    double energy=elastic_energy(points,m,stretch,shear,bending);
    if (contact) for (const auto &barrier:contact->barriers(points,m.contact))
      energy+=barrier_stiffness*barrier.energy;
    for (const auto &term:lagged_contacts) {
      const double force=contact->friction_coefficient(term,m.contact)*(-barrier_stiffness*term.first);
      const Vector3D tangent=tangent_displacement(term);
      energy+=force*(std::sqrt(tangent.norm2()+friction_epsilon*friction_epsilon)-friction_epsilon);
    }
    for (size_t i=0;i<points.size();++i) if (dof[i]>=0)
      energy+=0.5*mass(i,m)*(points[i].position-predicted[i]).norm2()/(dt*dt);
    return energy;
  };
  for (int iteration=0; iteration<m.solver_iterations; ++iteration) {
	std::vector<Vector3D> before;
    for (const auto &p:points) before.push_back(p.position);
    Eigen::VectorXd gradient=Eigen::VectorXd::Zero(size);
    std::vector<Eigen::Triplet<double>> entries;
    for (size_t i=0;i<points.size();++i) if (dof[i]>=0) {
      const double inertia=mass(i,m)/(dt*dt);
      const Vector3D displacement=points[i].position-predicted[i];
      for (int a=0;a<3;++a) {
        entries.emplace_back(dof[i]+a,dof[i]+a,inertia);
        gradient[dof[i]+a]=inertia*displacement[a];
      }
    }
    auto accumulate=[&](const size_t *ids,const Vector3D *g,int count,double first,double second) {
      for (int i=0;i<count;++i) if (dof[ids[i]]>=0) {
        for (int a=0;a<3;++a) {
          gradient[dof[ids[i]]+a]+=first*g[i][a];
          for (int j=0;j<count;++j) if (dof[ids[j]]>=0)
            for (int b=0;b<3;++b)
              entries.emplace_back(dof[ids[i]]+a,dof[ids[j]]+b,second*g[i][a]*g[j][b]);
        }
      }
    };
	for (auto &e : elements) {
      if (stretch && m.strain_limit>0) {
        Vector3D u(0,0,0),v(0,0,0);
        for (int j=0;j<3;++j) { u+=points[e.ids[j]].position*e.du[j]; v+=points[e.ids[j]].position*e.dv[j]; }
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eigen(metric(u,v));
        if (eigen.info()!=Eigen::Success) throw std::runtime_error("Fabric strain eigensolve failed");
        for (int mode=0;mode<2;++mode) {
          const double sigma=std::sqrt(std::max(0.0,eigen.eigenvalues()[mode]));
          const double change=sigma-1, distance=m.strain_limit-std::abs(change);
          if (!(distance>0)) throw std::runtime_error("Fabric starts outside its strain limit");
          if (distance>=0.5*m.strain_limit) continue;
          const auto potential=logarithmic_barrier(distance,0.5*m.strain_limit);
          const double sign=change>0 ? 1.0 : -1.0;
          const Eigen::Vector2d direction=eigen.eigenvectors().col(mode);
          const Vector3D normal=(u*direction[0]+v*direction[1])/sigma;
          std::array<Vector3D,3> g;
          for (int j=0;j<3;++j) g[j]=normal*(-sign*(direction[0]*e.du[j]+direction[1]*e.dv[j]));
          const double k=barrier_stiffness*e.area;
          accumulate(e.ids.data(),g.data(),3,k*potential.first,k*potential.second);
        }
      }
	  for (int mode=0; mode<3; ++mode) {
		if ((mode<2 && !stretch) || (mode==2 && !shear)) continue;
		Vector3D u(0,0,0),v(0,0,0);
		for (int j=0;j<3;++j) { u+=points[e.ids[j]].position*e.du[j]; v+=points[e.ids[j]].position*e.dv[j]; }
		double c=mode==0 ? 0.5*(u.norm2()-1.0) : mode==1 ? 0.5*(v.norm2()-1.0) : dot(u,v);
		std::array<Vector3D,3> g;
		for (int j=0;j<3;++j)
		  g[j]=mode==0 ? u*e.du[j] : mode==1 ? v*e.dv[j] : v*e.du[j]+u*e.dv[j];
		double k=e.area*(mode==0 ? m.circumferential_stiffness_n_m : mode==1 ? m.axial_stiffness_n_m : m.shear_stiffness_n_m);
        accumulate(e.ids.data(),g.data(),3,k*c,k);
	  }
	}
	if (bending && m.bending_rigidity_n_m>0) {
	  for (auto &h : hinges) {
		std::array<Vector3D,4> p,g;
		for (int j=0;j<4;++j) p[j]=points[h.ids[j]].position;
		Dual angle=hinge_angle(p);
		for (int j=0;j<4;++j) g[j]=Vector3D(angle.grad[3*j],angle.grad[3*j+1],angle.grad[3*j+2]);
		double c=wrapped_angle(angle.value-(m.flat_bending_reference ? 0.0 : h.initial_angle));
        const double k=m.bending_rigidity_n_m*h.weight;
        accumulate(h.ids.data(),g.data(),4,k*c,k);
	  }
	}
    if (contact) for (const auto &barrier:contact->barriers(points,m.contact))
      accumulate(barrier.ids.data(),barrier.gradient.data(),barrier.count,
                 barrier_stiffness*barrier.first,barrier_stiffness*barrier.second);
    for (const auto &term:lagged_contacts) {
      const double force=contact->friction_coefficient(term,m.contact)*(-barrier_stiffness*term.first);
      if (force==0) continue;
      const Vector3D tangent=tangent_displacement(term);
      const double length=std::sqrt(tangent.norm2()+friction_epsilon*friction_epsilon);
      for (int i=0;i<term.count;++i) if (dof[term.ids[i]]>=0)
        for (int a=0;a<3;++a) {
          gradient[dof[term.ids[i]]+a]+=force*term.weights[i]*tangent[a]/length;
          for (int j=0;j<term.count;++j) if (dof[term.ids[j]]>=0)
            for (int b=0;b<3;++b) {
              const double projection=(a==b ? 1.0 : 0.0)-term.normal[a]*term.normal[b];
              const double curvature=force*(projection/length-tangent[a]*tangent[b]/(length*length*length));
              entries.emplace_back(dof[term.ids[i]]+a,dof[term.ids[j]]+b,
                                   term.weights[i]*term.weights[j]*curvature);
            }
        }
    }
    // Gauss-Newton solves the coupled backward-Euler energy, including inertia.
    Eigen::SparseMatrix<double> matrix(size,size);
    matrix.setFromTriplets(entries.begin(),entries.end());
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver;
    solver.compute(matrix);
    if (solver.info()!=Eigen::Success)
      throw std::runtime_error("Fabric implicit factorization failed");
    Eigen::VectorXd delta=solver.solve(-gradient);
    if (solver.info()!=Eigen::Success || !delta.allFinite())
      throw std::runtime_error("Fabric implicit solve failed");
    double proposed_update=0;
    for (size_t i=0;i<points.size();++i) if (dof[i]>=0)
      proposed_update=std::max(proposed_update,
          Vector3D(delta[dof[i]],delta[dof[i]+1],delta[dof[i]+2]).norm());
    const double initial_energy=objective();
    bool accepted=false;
    double fraction=1;
    std::vector<Vector3D> trial=before;
    for (int attempt=0;attempt<20;++attempt) {
      for (size_t i=0;i<points.size();++i) if (dof[i]>=0)
        points[i].position=before[i]+Vector3D(delta[dof[i]],delta[dof[i]+1],delta[dof[i]+2])*fraction;
      if (std::isfinite(elastic_energy(points,m,stretch,shear,bending))) break;
      fraction*=0.5;
    }
    if (contact) {
      for (size_t i=0;i<points.size();++i) trial[i]=points[i].position;
      fraction*=contact->step_fraction(before,trial,inverse_mass,m.contact);
    }
    for (int attempt=0;attempt<20;++attempt) {
      for (size_t i=0;i<points.size();++i) if (dof[i]>=0)
        points[i].position=before[i]+Vector3D(delta[dof[i]],delta[dof[i]+1],delta[dof[i]+2])*fraction;
      if (objective()<=initial_energy+1e-12*std::max(1.0,initial_energy)) {
        accepted=true; break;
      }
      fraction*=0.5;
    }
    if (!accepted) throw std::runtime_error("Fabric implicit energy line search failed");
    max_update=0;
    for (size_t i=0;i<points.size();++i)
      max_update=std::max(max_update,(points[i].position-before[i]).norm());
	iterations_used=iteration+1;
	if (max_update<m.solver_tolerance && proposed_update<m.solver_tolerance) break;
  }
  for (const auto &p : points)
	if (!std::isfinite(p.position.x) || !std::isfinite(p.position.y) || !std::isfinite(p.position.z))
	  throw std::runtime_error("Nonfinite fabric solver state");
}

double FabricMechanics::elastic_energy(const std::vector<PointMass> &points, const FabricMaterial &m,
                                      bool stretch,bool shear,bool bending) const {
  double energy=0;
  for (const auto &e : elements) {
	Vector3D u(0,0,0),v(0,0,0);
	for (int j=0;j<3;++j) { u+=points[e.ids[j]].position*e.du[j]; v+=points[e.ids[j]].position*e.dv[j]; }
	double eu=0.5*(u.norm2()-1),ev=0.5*(v.norm2()-1),s=dot(u,v);
    if (stretch && m.strain_limit>0) {
      Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eigen(metric(u,v));
      if (eigen.info()!=Eigen::Success) throw std::runtime_error("Fabric strain eigensolve failed");
      for (int mode=0;mode<2;++mode) {
        const double distance=m.strain_limit-std::abs(std::sqrt(std::max(0.0,eigen.eigenvalues()[mode]))-1);
        if (!(distance>0)) return std::numeric_limits<double>::infinity();
        energy+=10*std::max(m.circumferential_stiffness_n_m,m.axial_stiffness_n_m)*e.area*
            logarithmic_barrier(distance,0.5*m.strain_limit).energy;
      }
    }
    if (stretch) energy+=0.5*e.area*(m.circumferential_stiffness_n_m*eu*eu+m.axial_stiffness_n_m*ev*ev);
    if (shear) energy+=0.5*e.area*m.shear_stiffness_n_m*s*s;
  }
  if (bending && m.bending_rigidity_n_m>0) for (const auto &h : hinges) {
	std::array<Vector3D,4> p;
	for (int j=0;j<4;++j) p[j]=points[h.ids[j]].position;
	double angle=wrapped_angle(hinge_angle(p).value-(m.flat_bending_reference ? 0.0 : h.initial_angle));
	energy+=0.5*m.bending_rigidity_n_m*h.weight*angle*angle;
  }
  return energy;
}
FabricStrainDiagnostics FabricMechanics::strain_diagnostics(const std::vector<PointMass> &points) const {
  FabricStrainDiagnostics result;
  if (!elements.empty()) result.min_triangle_area_ratio=std::numeric_limits<double>::infinity();
  double area=0;
  for (const auto &e : elements) {
    Vector3D u(0,0,0),v(0,0,0);
    for (int j=0;j<3;++j) {
      u+=points[e.ids[j]].position*e.du[j];
      v+=points[e.ids[j]].position*e.dv[j];
    }
    result.max_directional_strain=std::max(result.max_directional_strain,
        std::max(std::abs(u.norm()-1),std::abs(v.norm()-1)));
    const double ratio=cross(u,v).norm();
    result.min_triangle_area_ratio=std::min(result.min_triangle_area_ratio,ratio);
    area+=e.area*ratio;
  }
  if (reference_area_m2>0) result.area_ratio=area/reference_area_m2;
  return result;
}
