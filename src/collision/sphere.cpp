#include <nanogui/nanogui.h>

#include "../clothMesh.h"
#include "../misc/sphere_drawing.h"
#include "sphere.h"

using namespace nanogui;
using namespace CGL;

void Sphere::collide(PointMass &pm) {
  // TODO (Part 3): Handle collisions with spheres.
  Vector3D offset = pm.position - origin;
  double dist = offset.norm();

  if (dist > radius) {
	return;
  }

  Vector3D direction;
  if (dist == 0) {
	direction = Vector3D(1, 0, 0);
  } else {
	direction = offset / dist;
  }

  Vector3D tangent_point = origin + direction * radius;
  Vector3D correction = tangent_point - pm.last_position;
  pm.position = pm.last_position + correction * (1.0 - friction);

}

void Sphere::render(GLShader &shader) {
  // We decrease the radius here so flat triangles don't behave strangely
  // and intersect with the sphere when rendered
  m_sphere_mesh.draw_sphere(shader, origin, radius * 0.92);
}
