#ifndef SURFACE_CONTACT_H
#define SURFACE_CONTACT_H
#include "clothMesh.h"
#include <array>
#include <vector>

struct ContactSettings {
  bool enabled = true;
  double distance_m = 0.001;
  double friction = 0.3;
  double tolerance_m = 1e-7;
  int iterations = 10;
  void validate() const;
};
struct ContactDiagnostics {
  size_t candidates = 0;
  size_t vertex_face_contacts = 0;
  size_t edge_edge_contacts = 0;
  size_t ccd_hits = 0;
  size_t limited_moves = 0;
  double max_penetration_m = 0;
  double minimum_step_fraction = 1;
};
struct GroundSettings {
  bool enabled = false;
  double height_m = 0.0;
  double friction = 0.4;
  void validate() const;
};
struct BarrierPotential { double energy = 0, first = 0, second = 0; };
BarrierPotential logarithmic_barrier(double distance, double activation);
struct ContactBarrier {
  std::array<size_t,4> ids;
  std::array<Vector3D,4> gradient;
  std::array<double,4> weights;
  Vector3D normal;
  int count = 0;
  double energy = 0, first = 0, second = 0;
};
class SurfaceContact {
public:
  void initialize(const std::vector<PointMass> &points, const std::vector<Triangle *> &triangles);
  void begin_step();
  void finish_step(const std::vector<PointMass> &points, const ContactSettings &settings);
  void set_ground(const GroundSettings &settings);
  std::vector<ContactBarrier> barriers(const std::vector<PointMass> &points,
                                      const ContactSettings &settings) const;
  double step_fraction(const std::vector<Vector3D> &start,
                       const std::vector<Vector3D> &trial,
                       const std::vector<double> &inverse_mass,
                       const ContactSettings &settings);
  double friction_coefficient(const ContactBarrier &term, const ContactSettings &settings) const {
    return term.count==1 ? ground.friction : settings.friction;
  }
  void resolve(std::vector<PointMass> &points, const std::vector<Vector3D> &start,
			   const std::vector<double> &inverse_mass, const ContactSettings &settings);
  double minimum_distance(const std::vector<PointMass> &points, double search_distance) const;
  const ContactDiagnostics &diagnostics() const { return stats; }
private:
  struct Pair { bool vertex_face; std::array<size_t,4> ids; };
  struct Feature { std::array<double,4> weights; Vector3D separation; };
  std::vector<std::array<size_t,3>> faces;
  std::vector<std::array<size_t,2>> edges;
  std::vector<std::vector<size_t>> neighbors;
  ContactDiagnostics stats;
  GroundSettings ground;
  void project_ground(std::vector<Vector3D> &trial, const std::vector<Vector3D> &start,
                      const std::vector<double> &inverse_mass, double clearance) const;
  std::vector<Pair> candidates(const std::vector<Vector3D> &a,
							   const std::vector<Vector3D> &b, double padding) const;
  Feature closest(const Pair &pair, const std::vector<Vector3D> &x) const;
  bool ccd(const Pair &pair, const std::vector<Vector3D> &a,
		   const std::vector<Vector3D> &b, double distance, double tolerance, double &toi) const;
};
#endif
