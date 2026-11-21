#pragma once

#include <array>
#include <vector>

#include "CGL/vector3D.h"

// Triangle = 3 vertex indices, ordered so that the normal points out of the tube.
using Tri = std::array<int, 3>;

// Volume of the tube (m^3): fabric triangles closed by two virtual caps.
// Either ring direction is accepted; cap winding is derived from fabric edges.
// Nonplanar rings use an explicit centroid-fan closure. Their projection must
// be strictly star shaped, single-winding; fabric must be consistently outward.
// Throws for invalid input; signed volume does not certify no self-intersection.
double tubeVolume(const std::vector<CGL::Vector3D>& x, const std::vector<Tri>& fabricTris,
                  const std::vector<int>& bottomRing, const std::vector<int>& topRing);

// Projected opening area (m^2) on the ring's area-vector plane, not fan area.
// Rejects ambiguous boundary projections; not a folded-flow aperture certificate.
double openingArea(const std::vector<CGL::Vector3D>& x, const std::vector<int>& ring);

// Adds the pressure force of each triangle to its 3 vertices (N).
// Force buffer must match x.size(). On failure it remains unchanged.
void addPressureForces(const std::vector<CGL::Vector3D>& x, const std::vector<Tri>& tris,
                       double p_gauge, std::vector<CGL::Vector3D>& forces);
