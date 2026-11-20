#pragma once

#include <array>
#include <vector>

#include "CGL/vector3D.h"

// Triangle = 3 vertex indices, ordered so that the normal points out of the tube.
using Tri = std::array<int, 3>;

// Volume of the tube (m^3): fabric triangles closed by two virtual caps.
// Rings are listed in the same rotational order as the fabric
// (counterclockwise seen from the top for an upright tube).
double tubeVolume(const std::vector<CGL::Vector3D>& x, const std::vector<Tri>& fabricTris,
                  const std::vector<int>& bottomRing, const std::vector<int>& topRing);

// Adds the pressure force of each triangle to its 3 vertices (N).
void addPressureForces(const std::vector<CGL::Vector3D>& x, const std::vector<Tri>& tris,
                       double p_gauge, std::vector<CGL::Vector3D>& forces);
