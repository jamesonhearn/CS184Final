#include "tube_geometry.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>

using namespace CGL;
namespace {
using Edge = std::pair<int,int>;
void finite(const Vector3D& p) {
  if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
    throw std::invalid_argument("Nonfinite mesh coordinate");
}
void index(int i, size_t n) {
  if (i < 0 || size_t(i) >= n) throw std::invalid_argument("Mesh index out of range");
}
void validateFaces(const std::vector<Vector3D>& x, const std::vector<Tri>& faces) {
  if (x.empty() || faces.empty()) throw std::invalid_argument("Empty fabric mesh");
  for (const auto& p : x) finite(p);
  for (const auto& t : faces) {
    for (int i : t) index(i,x.size());
    if (t[0]==t[1] || t[1]==t[2] || t[2]==t[0] ||
        cross(x[t[1]]-x[t[0]],x[t[2]]-x[t[0]]).norm2() <= 1e-28)
      throw std::invalid_argument("Degenerate fabric face");
  }
}
struct Ring { Vector3D center, area; };
Ring ringGeometry(const std::vector<Vector3D>& x, const std::vector<int>& ids) {
  if (ids.size()<3) throw std::invalid_argument("Boundary ring needs at least three vertices");
  std::set<int> unique;
  Ring r;
  for (int i : ids) { index(i,x.size()); finite(x[i]); if (!unique.insert(i).second) throw std::invalid_argument("Repeated ring vertex"); r.center += x[i]; }
  r.center /= double(ids.size());
  for (size_t k=0;k<ids.size();++k) {
    auto a=x[ids[k]]-r.center,b=x[ids[(k+1)%ids.size()]]-r.center;
    r.area += cross(a,b)*0.5;
  }
  if (r.area.norm()<=1e-14) throw std::domain_error("Collapsed boundary ring");
  auto n=r.area/r.area.norm();
  for(size_t k=0;k<ids.size();++k) {
    auto a=x[ids[k]]-r.center,b=x[ids[(k+1)%ids.size()]]-r.center;
    if (dot(cross(a,b),n)<=1e-16)
      throw std::domain_error("Boundary projection is not strictly star shaped");
  }
  // A consistently turning fan can still wind around its center more than once.
  double turning=0;
  for(size_t k=0;k<ids.size();++k) {
    auto a=x[ids[k]]-r.center,b=x[ids[(k+1)%ids.size()]]-r.center;
    a-=n*dot(a,n); b-=n*dot(b,n);
    turning+=std::atan2(dot(cross(a,b),n),dot(a,b));
  }
  if(std::abs(turning-2*std::acos(-1.0))>1e-6)
    throw std::domain_error("Boundary projection overlaps or winds more than once");
  return r;
}
}

double openingArea(const std::vector<Vector3D>& x,const std::vector<int>& ring) {
  return ringGeometry(x,ring).area.norm();
}

double tubeVolume(const std::vector<Vector3D>& x,const std::vector<Tri>& fabricTris,
                  const std::vector<int>& bottomRing,const std::vector<int>& topRing) {
  validateFaces(x,fabricTris);
  std::map<Edge,std::vector<Edge>> edges;
  for(const auto& t:fabricTris) for(int j=0;j<3;++j) {
    int a=t[j],b=t[(j+1)%3]; edges[{std::min(a,b),std::max(a,b)}].push_back({a,b});
  }
  std::map<Edge,Edge> boundary;
  for(const auto& entry:edges) {
    const auto& e=entry.second;
    if(e.size()==1) boundary[entry.first]=e[0];
    else if(e.size()!=2 || e[0].first!=e[1].second || e[0].second!=e[1].first)
      throw std::invalid_argument("Nonmanifold or inconsistent fabric winding");
  }
  auto bottom=ringGeometry(x,bottomRing),top=ringGeometry(x,topRing);
  Vector3D origin=bottom.center;
  double volume=0;
  for(const auto& t:fabricTris) volume+=dot(x[t[0]]-origin,cross(x[t[1]]-origin,x[t[2]]-origin))/6;
  std::set<Edge> consumed;
  auto close=[&](const std::vector<int>& ring,const Ring& geometry) {
    int direction=0;
    for(size_t k=0;k<ring.size();++k) {
      int a=ring[k],b=ring[(k+1)%ring.size()]; Edge key={std::min(a,b),std::max(a,b)};
      auto it=boundary.find(key);
      if(it==boundary.end() || !consumed.insert(key).second) throw std::invalid_argument("Ring does not match fabric boundary");
      int sign=it->second.first==a ? 1 : -1;
      if(direction && direction!=sign) throw std::invalid_argument("Inconsistent ring traversal");
      direction=sign;
      // Reverse the fabric boundary direction, independent of coordinate axis.
      int u=it->second.second,v=it->second.first;
      volume+=dot(geometry.center-origin,cross(x[u]-origin,x[v]-origin))/6;
    }
  };
  close(bottomRing,bottom); close(topRing,top);
  if(consumed.size()!=boundary.size()) throw std::invalid_argument("Unaccounted fabric boundary");
  if(!std::isfinite(volume) || volume<=0) throw std::domain_error("Nonpositive oriented tube volume");
  return volume;
}

void addPressureForces(const std::vector<Vector3D>& x,const std::vector<Tri>& tris,
                       double p_gauge,std::vector<Vector3D>& forces) {
  validateFaces(x,tris);
  if(!std::isfinite(p_gauge) || forces.size()!=x.size()) throw std::invalid_argument("Invalid pressure or force buffer size");
  std::vector<Vector3D> result=forces;
  for(const auto& f:result) finite(f);
  for(const auto& t:tris) {
    Vector3D f=p_gauge*cross(x[t[1]]-x[t[0]],x[t[2]]-x[t[0]])/6;
    for(int i:t) { result[i]+=f; finite(result[i]); }
  }
  forces.swap(result);
}
