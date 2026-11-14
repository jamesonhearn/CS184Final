#ifndef FABRIC_MECHANICS_H
#define FABRIC_MECHANICS_H

#include <array>
#include <vector>
#include "clothMesh.h"
#include "SurfaceContact.h"

// Assumed textile parameters, not a calibrated material dataset.
struct FabricMaterial {
  double surface_density_kg_m2 = 0.09;
  double circumferential_stiffness_n_m = 1000.0;
  double axial_stiffness_n_m = 1000.0;
  double shear_stiffness_n_m = 100.0;
  double bending_rigidity_n_m = 1e-4;
  double damping_rate_per_s = 0.5;
  int solver_iterations = 20;
  double solver_tolerance = 1e-6;
  bool flat_bending_reference = true;
  bool tension_only_stretch = false;
  double strain_limit = 0;
	ContactSettings contact;
  void validate() const;
};
struct FabricStrainDiagnostics {
  double max_directional_strain = 0;
  double area_ratio = 1;
  double min_triangle_area_ratio = 1;
};

class FabricMechanics {
public:
  void initialize(const std::vector<PointMass> &points,
				  const std::vector<Triangle *> &triangles,
				  double circumference, double height);
  void reset();
  void solve(std::vector<PointMass> &points, const FabricMaterial &material,
			 double dt, bool stretch, bool shear, bool bending,
			 SurfaceContact *contact = nullptr,
             const std::vector<Vector3D> *step_start = nullptr);
  double elastic_energy(const std::vector<PointMass> &points,
						const FabricMaterial &material, bool stretch = true,
                        bool shear = true, bool bending = true) const;
  FabricStrainDiagnostics strain_diagnostics(const std::vector<PointMass> &points) const;
  double mass(size_t index, const FabricMaterial &material) const;
  double reference_area() const { return reference_area_m2; }
  size_t triangle_count() const { return elements.size(); }
  size_t hinge_count() const { return hinges.size(); }
  double last_max_update() const { return max_update; }
  int last_iterations() const { return iterations_used; }
  std::vector<Vector3D> velocities;

private:
  struct Element {
	std::array<size_t, 3> ids;
	std::array<double, 3> du, dv;
	double area;
  };
  struct Hinge {
	std::array<size_t, 4> ids;
	double weight;
	double initial_angle;
  };
  std::vector<Element> elements;
  std::vector<Hinge> hinges;
  std::vector<double> vertex_areas;
  double reference_area_m2 = 0.0;
  double max_update = 0.0;
  int iterations_used = 0;
};

#endif
