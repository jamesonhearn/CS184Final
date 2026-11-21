// Tests of tubeVolume and addPressureForces on a meshed cylinder.
#include "tube_geometry.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>
#include <limits>
#include <stdexcept>

using namespace CGL;

namespace {

struct TubeMesh {
  std::vector<Vector3D> x;
  std::vector<Tri> tris;
  std::vector<int> bottomRing, topRing;
};

// N rings of M vertices. Vertex k of ring j has index j * M + k; angles increase
// counterclockwise seen from the top, so the triangles below point outward.
TubeMesh makeCylinder(int N, int M, double r, double h) {
  TubeMesh mesh;
  for (int j = 0; j < N; ++j) {
    for (int k = 0; k < M; ++k) {
      const double th = 2.0 * PI * k / M;
      mesh.x.push_back(Vector3D(r * std::cos(th), r * std::sin(th), h * j / (N - 1)));
    }
  }
  for (int j = 0; j + 1 < N; ++j) {
    for (int k = 0; k < M; ++k) {
      const int a = j * M + k;
      const int b = j * M + (k + 1) % M;
      const int c = b + M;
      const int d = a + M;
      mesh.tris.push_back({a, b, c});
      mesh.tris.push_back({a, c, d});
    }
  }
  for (int k = 0; k < M; ++k) {
    mesh.bottomRing.push_back(k);
    mesh.topRing.push_back((N - 1) * M + k);
  }
  return mesh;
}

int failures = 0;

void check(const char* name, double value, double expected, double tol) {
  const bool ok = std::abs(value - expected) <= tol;
  if (!ok) ++failures;
  std::printf("%-44s %s  got %.12g, expected %.12g\n", name, ok ? "PASS" : "FAIL", value, expected);
}

}  // namespace

int main() {
  const int N = 20, M = 32;
  const double r = 0.15, h = 5.0, dp = 387.0;
  const TubeMesh mesh = makeCylinder(N, M, r, h);
  auto volume = [&](const std::vector<Vector3D>& x) {
    return tubeVolume(x, mesh.tris, mesh.bottomRing, mesh.topRing);
  };

  // Volume of a prism with a regular M-gon base
  const double V_exact = 0.5 * M * r * r * std::sin(2.0 * PI / M) * h;
  check("1. volume = prism volume", volume(mesh.x), V_exact, 1e-12);

  // Rotation about the x axis + translation
  std::vector<Vector3D> moved = mesh.x;
  const double a = 0.7;
  for (Vector3D& p : moved) {
    p = Vector3D(p.x + 1.0, std::cos(a) * p.y - std::sin(a) * p.z - 2.0,
                 std::sin(a) * p.y + std::cos(a) * p.z + 3.0);
  }
  check("2. volume after a rigid motion", volume(moved), V_exact, 1e-12);

  // Flattened into an ellipse: x scaled by 0.5, the volume halves
  std::vector<Vector3D> flat = mesh.x;
  for (Vector3D& p : flat) p.x *= 0.5;
  check("3. volume of the ellipse (x * 0.5)", volume(flat), 0.5 * V_exact, 1e-12);

  // Fabric forces on the cylinder
  std::vector<Vector3D> f(mesh.x.size());
  addPressureForces(mesh.x, mesh.tris, dp, f);
  Vector3D total;
  double sumNorm = 0.0, maxRadialError = 0.0, maxNonRadial = 0.0;
  const double quadArea = 2.0 * r * std::sin(PI / M) * h / (N - 1);
  const double f_interior = dp * quadArea * std::cos(PI / M);  // exact, by symmetry
  for (int i = 0; i < N * M; ++i) {
    total += f[i];
    sumNorm += f[i].norm();
    const int j = i / M;
    if (j == 0 || j == N - 1) continue;  // boundary rings are not symmetric
    const Vector3D rhat(mesh.x[i].x / r, mesh.x[i].y / r, 0.0);
    const double radial = dot(f[i], rhat);
    maxRadialError = std::max(maxRadialError, std::abs(radial - f_interior));
    maxNonRadial = std::max(maxNonRadial, (f[i] - radial * rhat).norm());
  }
  const double lateralArea = M * 2.0 * r * std::sin(PI / M) * h;
  check("4. axial resultant of fabric forces (N)", total.z, 0.0, 1e-9);
  check("5. interior: outward radial force error (N)", maxRadialError, 0.0, 1e-9);
  check("6. interior: non-radial part (N)", maxNonRadial, 0.0, 1e-9);
  check("7. sum |f| / (dp * lateral area)", sumNorm / (dp * lateralArea), 1.0, 0.02);

  // Closed surface (caps added, centroids as extra vertices): forces sum to zero
  std::vector<Vector3D> xc = mesh.x;
  std::vector<Tri> closed = mesh.tris;
  Vector3D cb, ct;
  for (int k = 0; k < M; ++k) {
    cb += mesh.x[mesh.bottomRing[k]] / M;
    ct += mesh.x[mesh.topRing[k]] / M;
  }
  const int ib = static_cast<int>(xc.size());
  xc.push_back(cb);
  xc.push_back(ct);
  for (int k = 0; k < M; ++k) {
    const int k1 = (k + 1) % M;
    closed.push_back({ib, mesh.bottomRing[k1], mesh.bottomRing[k]});
    closed.push_back({ib + 1, mesh.topRing[k], mesh.topRing[k1]});
  }
  std::vector<Vector3D> fc(xc.size());
  addPressureForces(xc, closed, dp, fc);
  Vector3D totalClosed;
  for (const Vector3D& fi : fc) totalClosed += fi;
  check("8. closed surface: |sum of forces| (N)", totalClosed.norm(), 0.0, 1e-9);

  // Volume gradient = force / dp, at an interior vertex of a perturbed mesh
  std::vector<Vector3D> xp = mesh.x;
  for (int i = 0; i < N * M; ++i) {
    if (i >= M && i < (N-1)*M)
      xp[i] += 0.01 * Vector3D(std::sin(12.9898 * i), std::sin(78.233 * i), std::sin(37.719 * i));
  }
  std::vector<Vector3D> fp(xp.size());
  addPressureForces(xp, mesh.tris, dp, fp);
  const int i = (N / 2) * M + 3;
  const double eps = 1e-4;
  double maxGradError = 0.0;
  for (int d = 0; d < 3; ++d) {
    std::vector<Vector3D> plus = xp, minus = xp;
    plus[i][d] += eps;
    minus[i][d] -= eps;
    const double grad = (volume(plus) - volume(minus)) / (2.0 * eps);
    maxGradError = std::max(maxGradError, std::abs(grad - fp[i][d] / dp));
  }
  check("9. dV/dx_i - f_i / dp (m^2)", maxGradError, 0.0, 1e-9);

  // Actual C-IPC convention: Y-up, x=cos(theta), z=sin(theta).
  TubeMesh ymesh = mesh;
  for (auto& p : ymesh.x) p=Vector3D(p.x,p.z,p.y);
  for (auto& t : ymesh.tris) std::swap(t[1],t[2]);
  check("10. Y-up volume",tubeVolume(ymesh.x,ymesh.tris,ymesh.bottomRing,ymesh.topRing),V_exact,1e-12);
  std::reverse(ymesh.topRing.begin(),ymesh.topRing.end());
  std::reverse(ymesh.bottomRing.begin(),ymesh.bottomRing.end());
  check("11. reversed ring traversal",tubeVolume(ymesh.x,ymesh.tris,ymesh.bottomRing,ymesh.topRing),V_exact,1e-12);
  for(auto& p:ymesh.x) p+=Vector3D(12,-7,3);
  check("12. translated Y-up volume",tubeVolume(ymesh.x,ymesh.tris,ymesh.bottomRing,ymesh.topRing),V_exact,1e-11);
  check("13. opening polygon area",openingArea(mesh.x,mesh.topRing),V_exact/h,1e-12);
  auto rejects=[&](const char* label,auto action) {
    bool rejected=false; try { action(); } catch(const std::exception&) { rejected=true; }
    check(label,rejected ? 1.0 : 0.0,1.0,0.0);
  };
  rejects("14. empty ring",[&]{tubeVolume(mesh.x,mesh.tris,{},mesh.topRing);});
  auto invalid=mesh.tris; invalid[0][0]=-1;
  rejects("15. invalid face index",[&]{tubeVolume(mesh.x,invalid,mesh.bottomRing,mesh.topRing);});
  auto nonplanar=mesh.x; nonplanar[mesh.topRing[0]].z+=0.01;
  check("16. nonplanar ring positive volume",volume(nonplanar)>0 ? 1.0 : 0.0,1.0,0.0);
  auto crossed=mesh.topRing; std::swap(crossed[1],crossed[M/2]);
  rejects("16b. crossing boundary projection",[&]{openingArea(mesh.x,crossed);});
  auto nonfinite=mesh.x; nonfinite[0].x=std::numeric_limits<double>::quiet_NaN();
  rejects("17. nonfinite coordinates",[&]{volume(nonfinite);});
  auto saved=f;
  rejects("18. invalid pressure",[&]{addPressureForces(mesh.x,mesh.tris,std::numeric_limits<double>::infinity(),f);});
  double mutation=0; for(size_t k=0;k<f.size();++k) mutation+=(f[k]-saved[k]).norm();
  check("19. failure leaves forces unchanged",mutation,0,0);
  // Add a real flat annulus: sidewall radius r to outlet radius r/2.
  TubeMesh capped=mesh;
  for(int k=0;k<M;++k) {
    auto p=mesh.x[mesh.topRing[k]]; p.x*=0.5; p.y*=0.5; capped.x.push_back(p);
  }
  capped.topRing.clear();
  for(int k=0;k<M;++k) {
    int next=(k+1)%M,a=mesh.topRing[k],b=mesh.topRing[next],c=N*M+k,d=N*M+next;
    capped.tris.push_back({a,b,d}); capped.tris.push_back({a,d,c}); capped.topRing.push_back(c);
  }
  check("20. flat-annulus volume",tubeVolume(capped.x,capped.tris,capped.bottomRing,capped.topRing),V_exact,1e-12);
  std::vector<Vector3D> capforce(capped.x.size());
  addPressureForces(capped.x,capped.tris,dp,capforce);
  double lift=0; for(const auto& v:capforce) lift+=v.z;
  check("21. flat-annulus axial pressure",lift,dp*(V_exact/h)*0.75,1e-9);

  std::printf("\n%d test(s) failed\n", failures);
  return failures == 0 ? 0 : 1;
}
