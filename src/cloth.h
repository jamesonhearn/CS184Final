#ifndef CLOTH_H
#define CLOTH_H

#include <unordered_set>
#include <unordered_map>
#include <vector>

#include "CGL/CGL.h"
#include "CGL/misc.h"
#include "clothMesh.h"
#include "collision/collisionObject.h"
#include "spring.h"
#include "FabricMechanics.h"

using namespace CGL;
using namespace std;

enum e_orientation { HORIZONTAL = 0, VERTICAL = 1 };

struct ClothParameters {
  ClothParameters() : enable_structural_constraints(true),
    enable_shearing_constraints(true), enable_bending_constraints(true),
    damping(0.2), density(0.09), ks(1800.0) {}
  ClothParameters(bool enable_structural_constraints,
                  bool enable_shearing_constraints,
                  bool enable_bending_constraints, double damping,
                  double density, double ks)
      : enable_structural_constraints(enable_structural_constraints),
        enable_shearing_constraints(enable_shearing_constraints),
        enable_bending_constraints(enable_bending_constraints),
        damping(damping), density(density), ks(ks) {}
  ~ClothParameters() {}

  // Global simulation parameters

  bool enable_structural_constraints;
  bool enable_shearing_constraints;
  bool enable_bending_constraints;

  double damping;

  // Mass-spring parameters
  double density;
  double ks;
  bool use_fabric_mechanics = false;
  FabricMaterial material;
};

struct Cloth {
  struct GeometryDiagnostics {
    double min_spring_length = 0.0;
    double min_triangle_area = 0.0;
    int degenerate_triangle_count = 0;
    int nonfinite_point_count = 0;
  };

  Cloth() {}
  Cloth(double width, double height, int num_width_points,
        int num_height_points, float thickness);
  ~Cloth();

  void buildGrid();

  void simulate(double frames_per_sec, double simulation_steps, ClothParameters *cp,
                vector<Vector3D> external_accelerations,
                vector<CollisionObject *> *collision_objects);

  void clear_forces();
  void add_force_to_point_mass(size_t point_mass_index, const Vector3D &force);
  void add_force_to_all_point_masses(const Vector3D &force);

  void reset();
  void buildClothMesh();

  void build_spatial_map();
  void self_collide(PointMass &pm, double simulation_steps);
  float hash_position(Vector3D pos);
  GeometryDiagnostics compute_geometry_diagnostics() const;

  // Cloth properties
  double width;
  double height;
  int num_width_points;
  int num_height_points;
  double thickness;
  e_orientation orientation;
  bool wrap_width = false;

  // Cloth components
  vector<PointMass> point_masses;
  vector<vector<int>> pinned;
  vector<Spring> springs;
  ClothMesh *clothMesh = nullptr;
  FabricMechanics fabric_mechanics;
  SurfaceContact surface_contact;
  bool surface_contact_initialized = false;
  bool fabric_reference_initialized = false;

  // Spatial hashing
  unordered_map<float, vector<PointMass *> *> map;
};

#endif /* CLOTH_H */
