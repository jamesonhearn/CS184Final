#include "tube_geometry.h"

using namespace CGL;

// Sum of signed tetrahedra (origin, triangle) over the fabric + 2 virtual caps.
double tubeVolume(const std::vector<Vector3D>& x, const std::vector<Tri>& fabricTris,
                  const std::vector<int>& bottomRing, const std::vector<int>& topRing) {
  double V = 0.0;
  for (const Tri& t : fabricTris) {
    V += dot(x[t[0]], cross(x[t[1]], x[t[2]])) / 6.0;
  }

  // bottom cap, reversed so the normal points down
  const int nBottom = static_cast<int>(bottomRing.size());
  Vector3D bottomCenter;
  for (int k = 0; k < nBottom; k++) {
    bottomCenter += x[bottomRing[k]];
  }
  bottomCenter /= nBottom;
  for (int k = 0; k < nBottom; k++) {
    const Vector3D& r_k = x[bottomRing[k]];
    const Vector3D& r_k1 = x[bottomRing[(k + 1) % nBottom]];
    V += dot(bottomCenter, cross(r_k1, r_k)) / 6.0;
  }

  // top cap
  const int nTop = static_cast<int>(topRing.size());
  Vector3D topCenter;
  for (int k = 0; k < nTop; k++) {
    topCenter += x[topRing[k]];
  }
  topCenter /= nTop;
  for (int k = 0; k < nTop; k++) {
    const Vector3D& r_k = x[topRing[k]];
    const Vector3D& r_k1 = x[topRing[(k + 1) % nTop]];
    V += dot(topCenter, cross(r_k, r_k1)) / 6.0;
  }
  return V;
}

// F = p_gauge * area * n = p_gauge/2 * (x1-x0) x (x2-x0), a third on each vertex.
void addPressureForces(const std::vector<Vector3D>& x, const std::vector<Tri>& tris,
                       double p_gauge, std::vector<Vector3D>& forces) {
  for (const Tri& t : tris) {
    const Vector3D& x0 = x[t[0]];
    Vector3D f = p_gauge * cross(x[t[1]] - x0, x[t[2]] - x0) / 6.0;
    forces[t[0]] += f;
    forces[t[1]] += f;
    forces[t[2]] += f;
  }
}
