#include "SurfaceContact.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <limits>
#include <set>
#include <stdexcept>
#include <tight_inclusion/ccd.hpp>

namespace {
double clamp(double x) { return std::max(0.0,std::min(1.0,x)); }
struct Box { double lo[3],hi[3]; size_t index; };
Box bounds(const std::vector<Vector3D> &a,const std::vector<Vector3D> &b,
		   const size_t *ids,size_t n,double padding,size_t index) {
  Box box; box.index=index;
  for (int j=0;j<3;++j) { box.lo[j]=std::numeric_limits<double>::infinity(); box.hi[j]=-box.lo[j]; }
  for(size_t i=0;i<n;++i) for(const Vector3D *p : {&a[ids[i]],&b[ids[i]]}) {
	const double v[]={p->x,p->y,p->z};
	for(int j=0;j<3;++j) { box.lo[j]=std::min(box.lo[j],v[j]-padding); box.hi[j]=std::max(box.hi[j],v[j]+padding); }
  }
  return box;
}
bool overlap(const Box &a,const Box &b) {
  for(int j=0;j<3;++j) if(a.lo[j]>b.hi[j] || b.lo[j]>a.hi[j]) return false;
  return true;
}
std::vector<Vector3D> positions(const std::vector<PointMass> &points) {
  std::vector<Vector3D> x; x.reserve(points.size());
  for(const auto &p:points) x.push_back(p.position);
  return x;
}
std::array<double,3> triangle_weights(const Vector3D &p,const Vector3D &a,const Vector3D &b,const Vector3D &c) {
  Vector3D ab=b-a,ac=c-a,ap=p-a;
  double d1=dot(ab,ap),d2=dot(ac,ap);
  if(d1<=0 && d2<=0) return {{1,0,0}};
  Vector3D bp=p-b; double d3=dot(ab,bp),d4=dot(ac,bp);
  if(d3>=0 && d4<=d3) return {{0,1,0}};
  double vc=d1*d4-d3*d2;
  if(vc<=0 && d1>=0 && d3<=0) { double v=d1/(d1-d3); return {{1-v,v,0}}; }
  Vector3D cp=p-c; double d5=dot(ab,cp),d6=dot(ac,cp);
  if(d6>=0 && d5<=d6) return {{0,0,1}};
  double vb=d5*d2-d1*d6;
  if(vb<=0 && d2>=0 && d6<=0) { double w=d2/(d2-d6); return {{1-w,0,w}}; }
  double va=d3*d6-d5*d4;
  if(va<=0 && d4-d3>=0 && d5-d6>=0) { double w=(d4-d3)/((d4-d3)+(d5-d6)); return {{0,1-w,w}}; }
  double sum=va+vb+vc;
  if(std::abs(sum)<1e-30) throw std::runtime_error("Degenerate contact triangle");
  double v=vb/sum,w=vc/sum; return {{1-v-w,v,w}};
}
}
void ContactSettings::validate() const {
  if(!std::isfinite(distance_m)||distance_m<=0 || !std::isfinite(friction)||friction<0 ||
	 !std::isfinite(tolerance_m)||tolerance_m<=0 || tolerance_m>=distance_m*0.1 || iterations<1 || iterations>1000)
	throw std::invalid_argument("Invalid surface contact distance, friction, tolerance or iterations");
}
void GroundSettings::validate() const {
  if (!std::isfinite(height_m) || !std::isfinite(friction) || friction < 0)
    throw std::invalid_argument("Invalid ground height or friction");
}
BarrierPotential logarithmic_barrier(double distance,double activation) {
  if (!std::isfinite(distance) || !std::isfinite(activation) || !(distance>0) || !(activation>0))
    throw std::invalid_argument("Barrier distance and activation must be positive");
  BarrierPotential result;
  if (distance>=activation) return result;
  const double difference=distance-activation, logarithm=std::log(distance/activation);
  result.energy=-difference*difference*logarithm;
  result.first=-2*difference*logarithm-difference*difference/distance;
  result.second=-2*logarithm-4*difference/distance+difference*difference/(distance*distance);
  return result;
}
void SurfaceContact::set_ground(const GroundSettings &settings) {
  settings.validate();
  ground = settings;
}
void SurfaceContact::project_ground(std::vector<Vector3D> &trial,
    const std::vector<Vector3D> &start, const std::vector<double> &inverse_mass,
    double clearance) const {
  if (!ground.enabled) return;
  const double floor = ground.height_m + clearance;
  for (size_t i = 0; i < trial.size(); ++i) {
    if (inverse_mass[i] == 0 || trial[i].y >= floor) continue;
    const double penetration = floor - trial[i].y;
    Vector3D tangent(trial[i].x - start[i].x, 0, trial[i].z - start[i].z);
    const double length = tangent.norm();
    if (length > 0)
      trial[i] -= tangent * (std::min(length, ground.friction * penetration) / length);
    trial[i].y = floor;
  }
}
void SurfaceContact::initialize(const std::vector<PointMass> &points,const std::vector<Triangle *> &triangles) {
  faces.clear(); edges.clear(); neighbors.assign(points.size(),{});
  std::set<std::array<size_t,2>> unique_edges;
  for(const Triangle *t:triangles) {
	std::array<size_t,3> ids={{size_t(t->pm1-points.data()),size_t(t->pm2-points.data()),size_t(t->pm3-points.data())}};
	faces.push_back(ids);
	for(int j=0;j<3;++j) {
	  size_t a=ids[j],b=ids[(j+1)%3];
	  unique_edges.insert({{std::min(a,b),std::max(a,b)}});
	  neighbors[a].push_back(b); neighbors[b].push_back(a);
	}
  }
  edges.assign(unique_edges.begin(),unique_edges.end());
  for(auto &n:neighbors) { std::sort(n.begin(),n.end()); n.erase(std::unique(n.begin(),n.end()),n.end()); }
  begin_step();
}
void SurfaceContact::begin_step() { stats=ContactDiagnostics(); }
void SurfaceContact::finish_step(const std::vector<PointMass> &points,const ContactSettings &settings) {
  if (settings.enabled) {
    const auto x=positions(points);
    const auto pairs=candidates(x,x,settings.distance_m);
    stats.candidates+=pairs.size();
    for (const auto &pair:pairs) {
      const double distance=closest(pair,x).separation.norm();
      stats.max_penetration_m=std::max(stats.max_penetration_m,settings.distance_m-distance);
      if (distance<0.5*settings.distance_m-settings.tolerance_m)
        throw std::runtime_error("Surface contact clearance could not be maintained");
      if (distance<settings.distance_m) {
        if (pair.vertex_face) ++stats.vertex_face_contacts; else ++stats.edge_edge_contacts;
      }
    }
  }
  if (ground.enabled) {
    const double floor=ground.height_m+0.5*settings.distance_m;
    for (const auto &p:points) if (!p.pinned && p.position.y<floor-settings.tolerance_m)
      throw std::runtime_error("Ground contact clearance could not be maintained");
  }
}
std::vector<ContactBarrier> SurfaceContact::barriers(const std::vector<PointMass> &points,
                                                    const ContactSettings &settings) const {
  std::vector<ContactBarrier> result;
  auto append=[&](ContactBarrier term,double separation) {
    const double h=0.5*settings.distance_m;
    const double d=separation-h;
    if (d>=h) return;
    if (!(d>0)) throw std::runtime_error("Contact barrier starts outside feasible clearance");
    const auto potential=logarithmic_barrier(d,h);
    term.energy=potential.energy; term.first=potential.first; term.second=potential.second;
    result.push_back(term);
  };
  if (settings.enabled) {
    const auto x=positions(points);
    for (const auto &pair:candidates(x,x,settings.distance_m)) {
      bool movable=false;
      for (size_t id:pair.ids) movable=movable || !points[id].pinned;
      if (!movable) continue;
      const auto feature=closest(pair,x);
      const double distance=feature.separation.norm();
      if (distance>=settings.distance_m) continue;
      if (!(distance>0)) throw std::runtime_error("Intersecting contact barrier features");
      ContactBarrier term; term.ids=pair.ids; term.count=4;
      term.weights=feature.weights; term.normal=feature.separation/distance;
      for (int j=0;j<4;++j) term.gradient[j]=feature.separation*(feature.weights[j]/distance);
      append(term,distance);
    }
  }
  if (ground.enabled) {
    for (size_t i=0;i<points.size();++i) if (!points[i].pinned) {
      ContactBarrier term; term.ids[0]=i; term.count=1;
      term.weights[0]=1; term.normal=Vector3D(0,1,0);
      term.gradient[0]=Vector3D(0,1,0);
      append(term,points[i].position.y-ground.height_m);
    }
  }
  return result;
}
double SurfaceContact::step_fraction(const std::vector<Vector3D> &start,
    const std::vector<Vector3D> &trial,const std::vector<double> &inverse_mass,
    const ContactSettings &settings) {
  if (start.size()!=trial.size() || start.size()!=inverse_mass.size())
    throw std::invalid_argument("Contact step topology mismatch");
  double fraction=1;
  if (ground.enabled) {
    const double floor=ground.height_m+0.5*settings.distance_m;
    for (size_t i=0;i<start.size();++i) if (inverse_mass[i]>0 && trial[i].y<floor) {
      const double available=std::max(0.0,start[i].y-floor);
      fraction=std::min(fraction,0.9*available/(start[i].y-trial[i].y));
    }
  }
  if (settings.enabled) {
    for (const auto &pair:candidates(start,trial,settings.distance_m)) {
      bool movable=false;
      for (size_t id:pair.ids) movable=movable || inverse_mass[id]>0;
      if (!movable) continue;
      double toi=1;
      if (ccd(pair,start,trial,0.5*settings.distance_m,settings.tolerance_m,toi)) {
        fraction=std::min(fraction,0.9*toi); ++stats.ccd_hits;
      }
    }
  }
  if (fraction<1) {
    ++stats.limited_moves;
    stats.minimum_step_fraction=std::min(stats.minimum_step_fraction,fraction);
  }
  return fraction;
}
std::vector<SurfaceContact::Pair> SurfaceContact::candidates(const std::vector<Vector3D> &a,
	const std::vector<Vector3D> &b,double padding) const {
  std::vector<Pair> result;
  std::vector<Box> face_boxes,edge_boxes;
  for(size_t i=0;i<faces.size();++i) face_boxes.push_back(bounds(a,b,faces[i].data(),3,padding,i));
  for(size_t i=0;i<edges.size();++i) edge_boxes.push_back(bounds(a,b,edges[i].data(),2,padding,i));
  auto order=[](const Box &x,const Box &y) { return x.lo[0]<y.lo[0] || (x.lo[0]==y.lo[0] && x.index<y.index); };
  std::sort(face_boxes.begin(),face_boxes.end(),order); std::sort(edge_boxes.begin(),edge_boxes.end(),order);
  auto adjacent=[&](size_t i,size_t j) { return i==j || std::binary_search(neighbors[i].begin(),neighbors[i].end(),j); };
  for(size_t v=0;v<a.size();++v) {
	Box vb=bounds(a,b,&v,1,0,v);
	for(const Box &fb:face_boxes) {
	  if(fb.lo[0]>vb.hi[0]) break;
	  if(!overlap(vb,fb)) continue;
	  const auto &f=faces[fb.index];
	  if(adjacent(v,f[0])||adjacent(v,f[1])||adjacent(v,f[2])) continue;
	  result.push_back({true,{{v,f[0],f[1],f[2]}}});
	}
  }
  for(size_t i=0;i<edge_boxes.size();++i) for(size_t j=i+1;j<edge_boxes.size();++j) {
	if(edge_boxes[j].lo[0]>edge_boxes[i].hi[0]) break;
	if(!overlap(edge_boxes[i],edge_boxes[j])) continue;
	const auto &e=edges[edge_boxes[i].index]; const auto &f=edges[edge_boxes[j].index];
	if(adjacent(e[0],f[0])||adjacent(e[0],f[1])||adjacent(e[1],f[0])||adjacent(e[1],f[1])) continue;
	result.push_back({false,{{e[0],e[1],f[0],f[1]}}});
  }
  return result;
}
SurfaceContact::Feature SurfaceContact::closest(const Pair &pair,const std::vector<Vector3D> &x) const {
  const auto &i=pair.ids;
  Feature f;
  if(pair.vertex_face) {
	auto w=triangle_weights(x[i[0]],x[i[1]],x[i[2]],x[i[3]]);
	f.weights={{1,-w[0],-w[1],-w[2]}};
  } else {
	Vector3D d1=x[i[1]]-x[i[0]],d2=x[i[3]]-x[i[2]],r=x[i[0]]-x[i[2]];
	double a=dot(d1,d1),e=dot(d2,d2),s=0,t=0;
	if(a<=1e-24 && e<=1e-24) { s=t=0; }
	else if(a<=1e-24) t=clamp(dot(d2,r)/e);
	else {
	  double c=dot(d1,r);
	  if(e<=1e-24) s=clamp(-c/a);
	  else {
		double b=dot(d1,d2),f2=dot(d2,r),denom=a*e-b*b;
		if(denom>1e-24) s=clamp((b*f2-c*e)/denom);
		t=(b*s+f2)/e;
		if(t<0) { t=0; s=clamp(-c/a); }
		else if(t>1) { t=1; s=clamp((b-c)/a); }
	  }
	}
	f.weights={{1-s,s,-(1-t),-t}};
  }
  f.separation=Vector3D(0,0,0);
  for(int j=0;j<4;++j) f.separation+=x[i[j]]*f.weights[j];
  return f;
}
double SurfaceContact::minimum_distance(const std::vector<PointMass> &points,double search_distance) const {
  auto x=positions(points); double minimum=search_distance;
  for(const auto &pair:candidates(x,x,search_distance)) minimum=std::min(minimum,closest(pair,x).separation.norm());
  return minimum;
}

bool SurfaceContact::ccd(const Pair &pair,const std::vector<Vector3D> &a,
						  const std::vector<Vector3D> &b,double distance,double tolerance,double &toi) const {
  const double initial_distance=closest(pair,a).separation.norm();
  double relative_motion=0;
  double projected_clearance=std::numeric_limits<double>::infinity();
  const Vector3D normal=initial_distance>0 ? closest(pair,a).separation/initial_distance : Vector3D(0,0,0);
  const int first_count=pair.vertex_face ? 1 : 2;
  for (int i=0;i<first_count;++i) for (int j=first_count;j<4;++j) {
    const size_t p=pair.ids[i],q=pair.ids[j];
    relative_motion=std::max(relative_motion,((b[p]-a[p])-(b[q]-a[q])).norm());
    projected_clearance=std::min(projected_clearance,
        std::min(dot(normal,a[p]-a[q]),dot(normal,b[p]-b[q])));
  }
  // A fixed separating plane certifies tangential sliding as well as translation.
  if (projected_clearance>distance+tolerance) return false;
  // Distance can decrease by at most this convex-feature relative-motion bound.
  if (initial_distance>distance+relative_motion+tolerance) return false;
  const double certified_fraction=relative_motion>0 ?
      std::max(0.0,(initial_distance-distance-tolerance)/relative_motion) : 0.0;
  std::array<ticcd::Vector3,4> x,y;
  for(int j=0;j<4;++j) {
	const auto &p=a[pair.ids[j]], &q=b[pair.ids[j]];
	x[j]=ticcd::Vector3(p.x,p.y,p.z); y[j]=ticcd::Vector3(q.x,q.y,q.z);
  }
  double output_tolerance=tolerance;
  const ticcd::Array3 error(-1,-1,-1);
  bool hit=pair.vertex_face ?
	ticcd::vertexFaceCCD(x[0],x[1],x[2],x[3],y[0],y[1],y[2],y[3],error,
						distance,toi,tolerance,1.0,10000,output_tolerance,false) :
	ticcd::edgeEdgeCCD(x[0],x[1],x[2],x[3],y[0],y[1],y[2],y[3],error,
						distance,toi,tolerance,1.0,10000,output_tolerance,false);
  if(hit && (!std::isfinite(toi) || toi<0 || toi>1))
	throw std::runtime_error("Invalid CCD time of impact");
  if(hit && output_tolerance>tolerance)
    toi=std::min(1.0,certified_fraction);
  return hit;
}

void SurfaceContact::resolve(std::vector<PointMass> &points,const std::vector<Vector3D> &start,
							  const std::vector<double> &inverse_mass,const ContactSettings &settings) {
  if(!settings.enabled && !ground.enabled) return;
  settings.validate();
  if(start.size()!=points.size() || inverse_mass.size()!=points.size())
	throw std::invalid_argument("Contact state size mismatch");
  struct Constraint { Pair pair; Feature feature; Vector3D normal; };
  auto trial=positions(points);
  project_ground(trial,start,inverse_mass,0.5*settings.distance_m);
  if (!settings.enabled) {
    for (size_t i=0;i<points.size();++i) points[i].position=trial[i];
    return;
  }
  std::vector<Constraint> constraints;
  auto pairs=candidates(start,trial,settings.distance_m+settings.tolerance_m);
  stats.candidates+=pairs.size();
  for(const auto &pair:pairs) {
	bool movable=false;
	for(size_t id:pair.ids) movable=movable || inverse_mass[id]>0;
	if(!movable) continue;
	Feature initial=closest(pair,start), final=closest(pair,trial);
	double initial_distance=initial.separation.norm();
	if(initial_distance<0.5*settings.distance_m-settings.tolerance_m)
	  throw std::runtime_error("Surface contact begins inside safety clearance; reset or repair input geometry");
	double toi=1;
	bool hit=ccd(pair,start,trial,settings.distance_m,settings.tolerance_m,toi);
	if(hit) ++stats.ccd_hits;
	if(!hit && final.separation.norm()>=settings.distance_m) continue;
	std::vector<Vector3D> impact=start;
	double fraction=hit ? toi : 0;
	for(size_t id:pair.ids) impact[id]=start[id]+(trial[id]-start[id])*fraction;
	Feature feature=closest(pair,impact);
	Vector3D normal=feature.separation;
	if(normal.norm()<settings.tolerance_m) normal=initial.separation;
	if(normal.norm()<settings.tolerance_m)
	  throw std::runtime_error("Undefined contact normal at intersecting features");
	normal/=normal.norm();
	constraints.push_back({pair,feature,normal});
	if(pair.vertex_face) ++stats.vertex_face_contacts; else ++stats.edge_edge_contacts;
  }
  for(int iteration=0;iteration<settings.iterations;++iteration) {
	double largest=0;
	for(const auto &c:constraints) {
	  Vector3D separation(0,0,0),relative_motion(0,0,0);
	  double denominator=0;
	  for(int j=0;j<4;++j) {
		size_t id=c.pair.ids[j]; double w=c.feature.weights[j];
		separation+=trial[id]*w; relative_motion+=(trial[id]-start[id])*w;
		denominator+=inverse_mass[id]*w*w;
	  }
	  double penetration=settings.distance_m-dot(separation,c.normal);
	  if(penetration<=settings.tolerance_m || denominator<=0) continue;
	  largest=std::max(largest,penetration);
	  Vector3D tangent=relative_motion-c.normal*dot(relative_motion,c.normal);
	  double tangent_norm=tangent.norm();
	  double slip=std::min(tangent_norm,settings.friction*penetration);
	  Vector3D correction=c.normal*penetration;
	  if(tangent_norm>settings.tolerance_m) correction-=tangent*(slip/tangent_norm);
	  for(int j=0;j<4;++j) {
		size_t id=c.pair.ids[j];
		trial[id]+=correction*(inverse_mass[id]*c.feature.weights[j]/denominator);
	  }
	}
	project_ground(trial,start,inverse_mass,0.5*settings.distance_m);
	if(largest<=settings.tolerance_m) break;
  }
  // CCD protects all corrections, including newly created contact candidates.
  double fraction=1;
  for(const auto &pair:candidates(start,trial,settings.distance_m)) {
	bool movable=false;
	for(size_t id:pair.ids) movable=movable || inverse_mass[id]>0;
	if(!movable) continue;
	double toi=1;
	if(ccd(pair,start,trial,0.5*settings.distance_m,settings.tolerance_m,toi)) {
	  fraction=std::min(fraction,0.9*toi); ++stats.ccd_hits;
	}
  }
  if(fraction<1) { ++stats.limited_moves; stats.minimum_step_fraction=std::min(stats.minimum_step_fraction,fraction); }
  for(size_t i=0;i<points.size();++i)
	points[i].position=inverse_mass[i]==0 ? start[i] : start[i]+(trial[i]-start[i])*fraction;
  double minimum=minimum_distance(points,settings.distance_m);
  stats.max_penetration_m=std::max(stats.max_penetration_m,settings.distance_m-minimum);
  if(minimum<0.5*settings.distance_m-settings.tolerance_m)
	throw std::runtime_error("Surface contact clearance could not be maintained");
}
