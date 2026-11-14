#include <iostream>
#include <math.h>
#include <random>
#include <cstdint>
#include <limits>
#include <cmath>
#include <vector>

#include "cloth.h"

using namespace std;

Cloth::Cloth(double width, double height, int num_width_points,
             int num_height_points, float thickness) {
  this->width = width;
  this->height = height;
  this->num_width_points = num_width_points;
  this->num_height_points = num_height_points;
  this->thickness = thickness;

  buildGrid();
  buildClothMesh();
}

Cloth::~Cloth() {
  point_masses.clear();
  springs.clear();

  if (clothMesh) {
    delete clothMesh;
  }
}

void Cloth::clear_forces() {
  for (auto &pm : point_masses) {
    pm.forces = Vector3D(0, 0, 0);
  }
}

void Cloth::add_force_to_point_mass(size_t point_mass_index, const Vector3D &force) {
  if (point_mass_index >= point_masses.size()) {
    return;
  }
  point_masses[point_mass_index].forces += force;
}

void Cloth::add_force_to_all_point_masses(const Vector3D &force) {
  for (auto &pm : point_masses) {
    pm.forces += force;
  }
}

void Cloth::buildGrid() {
  // TODO (Part 1): Build a grid of masses and springs.
  delete clothMesh;
  clothMesh = nullptr;
  fabric_reference_initialized = false;
  surface_contact_initialized = false;
  point_masses.clear();
  springs.clear();

  double width_step = num_width_points > 1 ? width / (num_width_points - 1.0) : 0.0;
  double height_step = num_height_points > 1 ? height / (num_height_points - 1.0) : 0.0;
  const double pi = 3.14159265358979323846;
  // Match the polygon's perimeter to the reference fabric width.
  double tube_radius = (wrap_width && width > 0.0 && num_width_points > 2) ?
      width / (2.0 * num_width_points * sin(pi / num_width_points)) : 0.0;

  for (int y = 0; y < num_height_points; y++) {
    for (int x = 0; x < num_width_points; x++) {
      bool is_pinned = false;
      for (const auto &pin : pinned) {
        if (pin.size() >= 2 && pin[0] == x && pin[1] == y) {
          is_pinned = true;
          break;
        }
      }

      Vector3D position;
      if (wrap_width) {
        double theta = 2.0 * pi * static_cast<double>(x) / static_cast<double>(num_width_points);
        if (orientation == HORIZONTAL) {
          position = Vector3D(tube_radius * cos(theta),
                              1.0 + tube_radius * sin(theta),
                              y * height_step);
        } else {
          position = Vector3D(tube_radius * cos(theta),
                              y * height_step,
                              tube_radius * sin(theta));
        }
      } else if (orientation == HORIZONTAL) {
        position = Vector3D(x * width_step, 1.0, y * height_step);
      } else {
        double z_offset = (rand() / (double) RAND_MAX) / 500.0 - 1.0 / 1000.0;
        position = Vector3D(x * width_step, y * height_step, z_offset);
      }

      point_masses.emplace_back(position, is_pinned);
    }
  }

  for (int y = 0; y < num_height_points; y++) {
    for (int x = 0; x < num_width_points; x++) {
      int index = y * num_width_points + x;

      if (x > 0) {
        springs.emplace_back(&point_masses[index], &point_masses[index - 1], STRUCTURAL);
      } else if (wrap_width && num_width_points > 2) {
        springs.emplace_back(&point_masses[index], &point_masses[y * num_width_points + (num_width_points - 1)], STRUCTURAL);
      }
      if (y > 0) {
        springs.emplace_back(&point_masses[index], &point_masses[index - num_width_points], STRUCTURAL);
      }

      if (x > 0 && y > 0) {
        springs.emplace_back(&point_masses[index], &point_masses[index - num_width_points - 1], SHEARING);
      } else if (wrap_width && x == 0 && y > 0 && num_width_points > 2) {
        springs.emplace_back(&point_masses[index], &point_masses[index - 1], SHEARING);
      }
      if (x < num_width_points - 1 && y > 0) {
        springs.emplace_back(&point_masses[index], &point_masses[index - num_width_points + 1], SHEARING);
      } else if (wrap_width && x == num_width_points - 1 && y > 0 && num_width_points > 2) {
        springs.emplace_back(&point_masses[index], &point_masses[index - 2 * num_width_points + 1], SHEARING);
      }

      if (x > 1) {
        springs.emplace_back(&point_masses[index], &point_masses[index - 2], BENDING);
      } else if (wrap_width && y >= 0 && num_width_points > 3) {
        if (x == 0) {
          springs.emplace_back(&point_masses[index], &point_masses[y * num_width_points + (num_width_points - 2)], BENDING);
        } else if (x == 1) {
          springs.emplace_back(&point_masses[index], &point_masses[y * num_width_points + (num_width_points - 1)], BENDING);
        }
      }
      if (y > 1) {
        springs.emplace_back(&point_masses[index], &point_masses[index - 2 * num_width_points], BENDING);
      }
    }
  }

  if (wrap_width && num_width_points > 2) {
    int seam_crossing_springs = 0;
    double max_rel_error = 0.0;
    double mean_rel_error = 0.0;

    for (const Spring &s : springs) {
      int ia = static_cast<int>(s.pm_a - &point_masses[0]);
      int ib = static_cast<int>(s.pm_b - &point_masses[0]);
      int xa = ia % num_width_points;
      int xb = ib % num_width_points;

      int dx = abs(xa - xb);
      int wrapped_dx = min(dx, num_width_points - dx);
      bool crosses_seam = dx != wrapped_dx;
      if (!crosses_seam) {
        continue;
      }

      double current_length = (s.pm_b->position - s.pm_a->position).norm();
      double rel_error = 0.0;
      if (s.rest_length > numeric_limits<double>::epsilon()) {
        rel_error = fabs(current_length - s.rest_length) / s.rest_length;
      }

      seam_crossing_springs++;
      mean_rel_error += rel_error;
      if (rel_error > max_rel_error) {
        max_rel_error = rel_error;
      }
    }

    if (seam_crossing_springs > 0) {
      mean_rel_error /= seam_crossing_springs;
    }

    cout << "[Cloth] Seam prestress check: crossing_springs=" << seam_crossing_springs
         << ", max_rel_error=" << max_rel_error
         << ", mean_rel_error=" << mean_rel_error << endl;
  }
}

Cloth::GeometryDiagnostics Cloth::compute_geometry_diagnostics() const {
  GeometryDiagnostics diagnostics;

  diagnostics.min_spring_length = numeric_limits<double>::infinity();
  for (const Spring &s : springs) {
    double length = (s.pm_b->position - s.pm_a->position).norm();
    if (length < diagnostics.min_spring_length) {
      diagnostics.min_spring_length = length;
    }
  }
  if (springs.empty()) {
    diagnostics.min_spring_length = 0.0;
  }

  diagnostics.min_triangle_area = numeric_limits<double>::infinity();
  if (clothMesh) {
    for (const Triangle *tri : clothMesh->triangles) {
      Vector3D e1 = tri->pm2->position - tri->pm1->position;
      Vector3D e2 = tri->pm3->position - tri->pm1->position;
      double area = 0.5 * cross(e1, e2).norm();
      if (area < diagnostics.min_triangle_area) {
        diagnostics.min_triangle_area = area;
      }
      if (area < 1e-12) {
        diagnostics.degenerate_triangle_count++;
      }
    }
  }
  if (!clothMesh || clothMesh->triangles.empty()) {
    diagnostics.min_triangle_area = 0.0;
  }

  for (const PointMass &pm : point_masses) {
    if (!std::isfinite(pm.position.x) || !std::isfinite(pm.position.y) ||
        !std::isfinite(pm.position.z)) {
      diagnostics.nonfinite_point_count++;
    }
  }

  return diagnostics;
}

void Cloth::simulate(double frames_per_sec, double simulation_steps, ClothParameters *cp,
                     vector<Vector3D> external_accelerations,
                     vector<CollisionObject *> *collision_objects) {
  if (!std::isfinite(frames_per_sec) || !std::isfinite(simulation_steps) ||
      frames_per_sec <= 0 || simulation_steps <= 0) {
    throw std::invalid_argument("Simulation rate and substep count must be positive");
  }
  if (cp->use_fabric_mechanics) {
    cp->material.validate();
    if (!fabric_reference_initialized) {
      if (!clothMesh) throw std::runtime_error("Fabric requires a triangle mesh");
      fabric_mechanics.initialize(point_masses, clothMesh->triangles, width, height);
      fabric_reference_initialized = true;
    }
    const double dt = 1.0 / frames_per_sec / simulation_steps;
    if (!surface_contact_initialized) {
      surface_contact.initialize(point_masses,clothMesh->triangles);
      surface_contact_initialized = true;
    }
    surface_contact.begin_step();
    const double retention = std::exp(-cp->material.damping_rate_per_s * dt);
    vector<Vector3D> previous;
    previous.reserve(point_masses.size());
    clear_forces();
    for (size_t i = 0; i < point_masses.size(); ++i) {
      PointMass &pm = point_masses[i];
      previous.push_back(pm.position);
      const double vertex_mass = fabric_mechanics.mass(i, cp->material);
      for (const Vector3D &a : external_accelerations) pm.forces += a * vertex_mass;
      if (pm.pinned) {
        fabric_mechanics.velocities[i] = Vector3D(0, 0, 0);
        continue;
      }
      fabric_mechanics.velocities[i] = fabric_mechanics.velocities[i] * retention +
                                      (pm.forces / vertex_mass) * dt;
      pm.last_position = pm.position;
      pm.position += fabric_mechanics.velocities[i] * dt;
    }
    vector<double> inverse_mass;
    for (size_t i=0;i<point_masses.size();++i)
      inverse_mass.push_back(point_masses[i].pinned ? 0.0 : 1.0/fabric_mechanics.mass(i,cp->material));
    fabric_mechanics.solve(point_masses, cp->material, dt,
                          cp->enable_structural_constraints,
                          cp->enable_shearing_constraints,
                          cp->enable_bending_constraints, &surface_contact, &previous);
    if (collision_objects && !collision_objects->empty()) {
      vector<Vector3D> before_external;
      for (const auto &pm:point_masses) before_external.push_back(pm.position);
      for (PointMass &pm:point_masses) if (!pm.pinned)
        for (CollisionObject *object:*collision_objects) object->collide(pm);
      ContactSettings final_contact=cp->material.contact;
      final_contact.friction=0;
      surface_contact.resolve(point_masses,before_external,inverse_mass,final_contact);
    }
    surface_contact.finish_step(point_masses,cp->material.contact);
    for (size_t i = 0; i < point_masses.size(); ++i) {
      PointMass &pm = point_masses[i];
      if (pm.pinned) pm.position = previous[i];
      fabric_mechanics.velocities[i] = (pm.position - previous[i]) / dt;
      pm.last_position = previous[i];
    }
    return;
  }
  double mass = width * height * cp->density / num_width_points / num_height_points;
  double delta_t = 1.0f / frames_per_sec / simulation_steps;

  // TODO (Part 2): Compute total force acting on each point mass.
  Vector3D external_force(0, 0, 0);
  for (const auto &acceleration : external_accelerations) {
    external_force += acceleration * mass;
  }

  clear_forces();
  add_force_to_all_point_masses(external_force);

  for (auto &spring : springs) {
    bool enabled = false;
    if (spring.spring_type == STRUCTURAL) {
      enabled = cp->enable_structural_constraints;
    } else if (spring.spring_type == SHEARING) {
      enabled = cp->enable_shearing_constraints;
    } else {
      enabled = cp->enable_bending_constraints;
    }

    if (!enabled) {
      continue;
    }

    double ks = cp->ks;
    if (spring.spring_type == BENDING) {
      ks *= 0.2;
    }

    Vector3D dir = spring.pm_b->position - spring.pm_a->position;
    double length = dir.norm();
    if (length == 0) {
      continue;
    }

    Vector3D spring_force = dir * (ks * (length - spring.rest_length) / length);
    spring.pm_a->forces += spring_force;
    spring.pm_b->forces -= spring_force;
  }


  // TODO (Part 2): Use Verlet integration to compute new point mass positions
  double damping_factor = 1.0 - cp->damping / 100.0;
  for (auto &pm : point_masses) {
    if (pm.pinned) {
      continue;
    }

    Vector3D current_position = pm.position;
    Vector3D acceleration = pm.forces / mass;
    pm.position = pm.position + damping_factor * (pm.position - pm.last_position) +
                  acceleration * delta_t * delta_t;
    pm.last_position = current_position;
  }


  // TODO (Part 4): Handle self-collisions.
  build_spatial_map();
  for (auto &pm : point_masses) {
    self_collide(pm, simulation_steps);
  }


  // TODO (Part 3): Handle collisions with other primitives.
  for (auto &pm : point_masses) {
    for (auto *collision_object : *collision_objects) {
      collision_object->collide(pm);
    }
  }


  // TODO (Part 2): Constrain the changes to be such that the spring does not change
  // in length more than 10% per timestep [Provot 1995].
  for (auto &spring : springs) {
    Vector3D delta = spring.pm_b->position - spring.pm_a->position;
    double length = delta.norm();
    double max_length = spring.rest_length * 1.1;

    if (length <= max_length || length == 0) {
      continue;
    }

    Vector3D correction = delta * ((length - max_length) / length);

    if (spring.pm_a->pinned && spring.pm_b->pinned) {
      continue;
    } else if (spring.pm_a->pinned) {
      spring.pm_b->position -= correction;
    } else if (spring.pm_b->pinned) {
      spring.pm_a->position += correction;
    } else {
      spring.pm_a->position += correction * 0.5;
      spring.pm_b->position -= correction * 0.5;
    }
  }

}

void Cloth::build_spatial_map() {
  for (const auto &entry : map) {
    delete(entry.second);
  }
  map.clear();

  // TODO (Part 4): Build a spatial map out of all of the point masses.
  for (auto &pm : point_masses) {
    float hash = hash_position(pm.position);
    if (map.find(hash) == map.end()) {
      map[hash] = new vector<PointMass *>();
    }
    map[hash]->push_back(&pm);
  }

}

void Cloth::self_collide(PointMass &pm, double simulation_steps) {
  // TODO (Part 4): Handle self-collision for a given point mass.
  if (pm.pinned) {
    return;
  }

  float hash = hash_position(pm.position);
  auto it = map.find(hash);
  if (it == map.end()) {
    return;
  }

  Vector3D correction(0, 0, 0);
  int count = 0;
  double min_dist = 2.0 * thickness;

  for (PointMass *candidate : *(it->second)) {
    if (candidate == &pm) {
      continue;
    }

    Vector3D delta = pm.position - candidate->position;
    double dist = delta.norm();
    if (dist > 0 && dist < min_dist) {
      correction += delta * ((min_dist - dist) / dist);
      count++;
    }
  }

  if (count > 0) {
    pm.position += correction / count / simulation_steps;
  }

}

float Cloth::hash_position(Vector3D pos) {
  // TODO (Part 4): Hash a 3D position into a unique float identifier that represents membership in some 3D box volume.
  double w = 3.0 * width / num_width_points;
  double h = 3.0 * height / num_height_points;
  double t = max(w, h);

  double x = floor(pos.x / w);
  double y = floor(pos.y / h);
  double z = floor(pos.z / t);

  return (float)(x * 1000003.0 + y * 9176.0 + z * 101.0);
}

///////////////////////////////////////////////////////
/// YOU DO NOT NEED TO REFER TO ANY CODE BELOW THIS ///
///////////////////////////////////////////////////////

void Cloth::reset() {
  surface_contact.begin_step();
  fabric_mechanics.reset();
  PointMass *pm = &point_masses[0];
  for (int i = 0; i < point_masses.size(); i++) {
    pm->position = pm->start_position;
    pm->last_position = pm->start_position;
    pm++;
  }
}

void Cloth::buildClothMesh() {
  surface_contact_initialized = false;
  delete this->clothMesh;
  this->clothMesh = nullptr;
  fabric_reference_initialized = false;
  if (point_masses.size() == 0) return;

  ClothMesh *clothMesh = new ClothMesh();
  vector<Triangle *> triangles;
  vector<double> reference_u(num_width_points+1,0);
  if (wrap_width) {
    for (int x=0;x<num_width_points;++x)
      reference_u[x+1]=reference_u[x]+
          (point_masses[(x+1)%num_width_points].start_position-point_masses[x].start_position).norm();
    const double perimeter=reference_u.back();
    if (!(perimeter>0)) throw std::invalid_argument("Tube reference perimeter must be positive");
    for (double &u:reference_u) u/=perimeter;
  }

  // Create vector of triangles
  int quads_per_row = wrap_width ? num_width_points : num_width_points - 1;
  for (int y = 0; y < num_height_points - 1; y++) {
    for (int x = 0; x < quads_per_row; x++) {
      int next_x = (x + 1) % num_width_points;

      int idx_A = y * num_width_points + x;
      int idx_B = y * num_width_points + next_x;
      int idx_C = (y + 1) * num_width_points + x;
      int idx_D = (y + 1) * num_width_points + next_x;

      PointMass *pm_A = &point_masses[idx_A];
      PointMass *pm_B = &point_masses[idx_B];
      PointMass *pm_C = &point_masses[idx_C];
      PointMass *pm_D = &point_masses[idx_D];

      // Get neighboring point masses:
      /*                      *
       * pm_A -------- pm_B   *
       *             /        *
       *  |         /   |     *
       *  |        /    |     *
       *  |       /     |     *
       *  |      /      |     *
       *  |     /       |     *
       *  |    /        |     *
       *      /               *
       * pm_C -------- pm_D   *
       *                      *
       */

      double u_min;
      double u_max;
      if (wrap_width) {
        u_min = reference_u[x];
        u_max = reference_u[x+1];
      } else {
        u_min = static_cast<double>(x) / (num_width_points - 1);
        u_max = static_cast<double>(x + 1) / (num_width_points - 1);
      }
      double v_min = y;
      v_min /= num_height_points - 1;
      double v_max = y + 1;
      v_max /= num_height_points - 1;

      Vector3D uv_A = Vector3D(u_min, v_min, 0);
      Vector3D uv_B = Vector3D(u_max, v_min, 0);
      Vector3D uv_C = Vector3D(u_min, v_max, 0);
      Vector3D uv_D = Vector3D(u_max, v_max, 0);


      // Both triangles defined by vertices in counter-clockwise orientation
      triangles.push_back(new Triangle(pm_A, pm_C, pm_B, 
                                       uv_A, uv_C, uv_B));
      triangles.push_back(new Triangle(pm_B, pm_C, pm_D, 
                                       uv_B, uv_C, uv_D));
    }
  }

  // For each triangle in row-order, create 3 edges and 3 internal halfedges
  for (int i = 0; i < triangles.size(); i++) {
    Triangle *t = triangles[i];

    // Allocate new halfedges on heap
    Halfedge *h1 = new Halfedge();
    Halfedge *h2 = new Halfedge();
    Halfedge *h3 = new Halfedge();

    // Allocate new edges on heap
    Edge *e1 = new Edge();
    Edge *e2 = new Edge();
    Edge *e3 = new Edge();

    // Assign a halfedge pointer to the triangle
    t->halfedge = h1;

    // Assign halfedge pointers to point masses
    t->pm1->halfedge = h1;
    t->pm2->halfedge = h2;
    t->pm3->halfedge = h3;

    // Update all halfedge pointers
    h1->edge = e1;
    h1->next = h2;
    h1->pm = t->pm1;
    h1->triangle = t;

    h2->edge = e2;
    h2->next = h3;
    h2->pm = t->pm2;
    h2->triangle = t;

    h3->edge = e3;
    h3->next = h1;
    h3->pm = t->pm3;
    h3->triangle = t;
  }

  // Link twins from edge connectivity so wrapped seams are supported.
  unordered_map<uint64_t, Halfedge *> halfedges_by_directed_edge;
  auto point_mass_index = [&](PointMass *pm) -> uint64_t {
    return static_cast<uint64_t>(pm - &point_masses[0]);
  };
  auto edge_key = [&](uint64_t start, uint64_t end) -> uint64_t {
    return (start << 32) ^ end;
  };

  for (Triangle *t : triangles) {
    Halfedge *h = t->halfedge;
    for (int k = 0; k < 3; k++) {
      h->twin = nullptr;

      uint64_t start = point_mass_index(h->pm);
      uint64_t end = point_mass_index(h->next->pm);

      uint64_t reversed_key = edge_key(end, start);
      auto reversed_it = halfedges_by_directed_edge.find(reversed_key);
      if (reversed_it != halfedges_by_directed_edge.end()) {
        h->twin = reversed_it->second;
        reversed_it->second->twin = h;
      } else {
        halfedges_by_directed_edge[edge_key(start, end)] = h;
      }

      h = h->next;
    }
  }

  clothMesh->triangles = triangles;
  this->clothMesh = clothMesh;
}
