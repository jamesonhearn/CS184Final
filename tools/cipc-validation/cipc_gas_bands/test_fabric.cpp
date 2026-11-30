// Standalone checks of FABRIC.h (tension-field membrane, hysteresis, viscous damping):
// finite-difference gradients and Hessians, rigid-motion invariance, region continuity,
// and the hysteresis loop's tensile resilience. Build and run (needs Eigen 3):
//   g++ -O2 -std=c++17 -I/usr/include/eigen3 test_fabric.cpp -o test_fabric && ./test_fabric
#define FABRIC_STANDALONE
#include "FABRIC.h"
#include <cstdio>
#include <random>
using namespace JGSL;
typedef Eigen::Matrix<double,3,1> V3;
// rest triangle in plane, deformed by given stretches (a along x, b along y) + rotation + noise
struct Case { V3 x[3]; Eigen::Matrix2d Bsqr; };
Case make(double a, double b, double shear, unsigned seed, double noise){
  Case c; std::mt19937 rng(seed); std::normal_distribution<double> N(0,1);
  V3 r[3] = {V3(0,0,0), V3(0.05,0,0), V3(0.01,0.048,0)};
  Eigen::Matrix<double,3,2> E; E.col(0)=r[1]-r[0]; E.col(1)=r[2]-r[0]; c.Bsqr = E.transpose()*E;
  Eigen::Matrix3d R = Eigen::AngleAxisd(0.7, V3(0.3,0.5,0.8).normalized()).toRotationMatrix();
  Eigen::Matrix3d D; D << a, shear, 0, 0, b, 0, 0, 0, 1;
  for(int i=0;i<3;i++) c.x[i] = R*D*r[i] + V3(N(rng),N(rng),N(rng))*noise;
  return c;
}
double gSmooth=0;
// which: 0 tension-field membrane; 1 viscous, 2 lagged, 3 implicit (exact curvature) damping
FabricStepState stepState(int which){
  FabricStepState st; Case c0=make(1.004,0.99,0.003,11,0);
  Eigen::Matrix2d IB; Eigen::Matrix<double,3,2> F; Fabric_Frame(c0.x[0],c0.x[1],c0.x[2],c0.Bsqr,IB,F);
  Eigen::JacobiSVD<Eigen::Matrix<double,3,2>> svd(F,Eigen::ComputeFullU|Eigen::ComputeFullV);
  Eigen::Matrix2d C=F.transpose()*F, N=svd.matrixV();
  st.C[0]=C(0,0);st.C[1]=C(1,1);st.C[2]=C(0,1); st.N[0]=N(0,0);st.N[1]=N(1,0);st.N[2]=N(0,1);st.N[3]=N(1,1);
  if(which==1){st.K[0]=300;st.K[1]=120;st.K[2]=40;} else {st.K[0]=50;st.K[1]=20;st.K[2]=0;}
  return st;
}
double energy(const Case& c, int which, double mu, double lam){
  if(which==0) return Fabric_TF_Element<double>(c.x[0],c.x[1],c.x[2],c.Bsqr,mu,lam,0,nullptr,nullptr,gSmooth);
  return Fabric_Strain_Damping_Element<double>(c.x[0],c.x[1],c.x[2],c.Bsqr,stepState(which),which-1,1e-5,0,nullptr,nullptr,false);
}
void grads(const Case& c, int which, double mu, double lam, Eigen::Matrix<double,9,1>& g, Eigen::Matrix<double,9,9>& H){
  if(which==0) Fabric_TF_Element<double>(c.x[0],c.x[1],c.x[2],c.Bsqr,mu,lam,2,&g,&H,gSmooth);
  else Fabric_Strain_Damping_Element<double>(c.x[0],c.x[1],c.x[2],c.Bsqr,stepState(which),which-1,1e-5,2,&g,&H,false);
}
int fails=0;
void check(const char* name, Case c, int which, double mu, double lam){
  Eigen::Matrix<double,9,1> g; Eigen::Matrix<double,9,9> H; grads(c,which,mu,lam,g,H);
  const double eps=1e-7; Eigen::Matrix<double,9,1> gfd; Eigen::Matrix<double,9,9> Hfd;
  for(int k=0;k<9;k++){ Case p=c,m=c; p.x[k/3][k%3]+=eps; m.x[k/3][k%3]-=eps;
    gfd[k]=(energy(p,which,mu,lam)-energy(m,which,mu,lam))/(2*eps);
    Eigen::Matrix<double,9,1> gp,gm; Eigen::Matrix<double,9,9> Hd; grads(p,which,mu,lam,gp,Hd); grads(m,which,mu,lam,gm,Hd);
    Hfd.col(k)=(gp-gm)/(2*eps);}
  double eg=(g-gfd).norm()/std::max(1e-12,gfd.norm()), eh=(H-Hfd).norm()/std::max(1e-12,Hfd.norm());
  double e0=energy(c,which,mu,lam);
  // rigid-motion invariance: translate + rotate
  Case r=c; Eigen::Matrix3d R=Eigen::AngleAxisd(1.1,V3(1,2,3).normalized()).toRotationMatrix(); for(int i=0;i<3;i++) r.x[i]=R*c.x[i]+V3(0.3,-2,1);
  double er=std::abs(energy(r,which,mu,lam)-e0)/std::max(1e-12,std::abs(e0));
  bool ok=(eg<1e-5||gfd.norm()<1e-9)&&(eh<1e-4||Hfd.norm()<1e-6)&&er<1e-9;
  if(!ok) fails++;
  printf("%-28s E=%+.4e |g|=%.3e gradErr=%.1e hessErr=%.1e rigidErr=%.1e %s\n",name,e0,gfd.norm(),eg,eh,er,ok?"ok":"FAIL");
}
int main(){
  double mu=10.5/0.000318, lam=6.7/0.000318; // per volume like C-IPC (E t=26 N/m, nu .243 -> 2D lam)
  // natural width & continuity
  double w=Fabric_Natural_Width(1.01,mu,lam); printf("natural width at 1.01: %.6f (nu_eff %.3f)\n",w,(1-w)/0.01);
  double g[2],H[3]; int reg;
  double Ut=Fabric_TF_Relaxed(1.01,w+1e-9,mu,lam,g,H,&reg); double gt=g[0]; int r1=reg;
  double Uw=Fabric_TF_Relaxed(1.01,w-1e-9,mu,lam,g,H,&reg); printf("continuity at boundary: E %.3e vs %.3e (reg %d/%d), dE/da %.4e vs %.4e\n",Ut,Uw,r1,reg,gt,g[0]);
  double Uc=Fabric_TF_Relaxed(1.01,0.8,mu,lam,g,H,&reg); printf("compressed b=0.8: energy %.4e (same as b=w: %.4e) dE/db %.1e region %d\n",Uc,Uw,g[1],reg);
  double Nc=Fabric_NH_Psi(1.0,0.8,mu,lam); printf("NH energy at (1,0.8): %.3e J/m3 -> %.3f J/m2 ; TF: %.1e\n",Nc,Nc*0.000318,Fabric_TF_Relaxed(1.0,0.8,mu,lam,g,H));
  check("TF taut",make(1.012,1.006,0.002,1,1e-5),0,mu,lam);
  check("TF wrinkled",make(1.012,0.95,0.01,2,1e-5),0,mu,lam);
  check("TF slack",make(0.97,0.9,0.0,3,1e-5),0,mu,lam);
  check("TF near-equal stretches",make(1.010,1.0100001,0,4,0),0,mu,lam);
  gSmooth=1e-3;
  check("smoothed TF taut",make(1.012,1.006,0.002,1,1e-5),0,mu,lam);
  check("smoothed TF wrinkled",make(1.012,0.95,0.01,2,1e-5),0,mu,lam);
  check("smoothed TF near boundary",make(1.0108,0.9976,0.0,12,1e-6),0,mu,lam);
  check("smoothed TF slack",make(0.97,0.9,0.0,3,1e-5),0,mu,lam);
  check("smoothed TF near slack",make(1.0004,0.95,0.0,13,1e-6),0,mu,lam);
  { double g1[2],H1[3],g2[2],H2[3];
    double e1=Fabric_TF_Relaxed(1.012,1.006,mu,lam,g1,H1), e2=Fabric_TF_Smooth(1.012,1.006,mu,lam,1e-3,g2,H2);
    printf("smoothed vs sharp, taut 1.2%%/0.6%%: energy rel diff %.1e, tension rel diff %.1e\n",std::abs(e2-e1)/e1,std::abs(g2[0]-g1[0])/g1[0]);
    Fabric_TF_Smooth(1.012,0.95,mu,lam,1e-3,g2,H2); printf("smoothed wrinkled (b 5%% compressed): compressive-direction stress %.2e N/m\n",g2[1]*0.000318);
    double wb=Fabric_Natural_Width(1.012,mu,lam); Fabric_TF_Smooth(1.012,wb,mu,lam,1e-3,g2,H2); printf("smoothed at the boundary: minor stress %.3f N/m (major %.2f N/m)\n",g2[1]*0.000318,g2[0]*0.000318);
    Fabric_TF_Smooth(1.0,0.99,mu,lam,1e-3,g2,H2); printf("smoothed at slack boundary: stress %.3f N/m\n",g2[0]*0.000318); }
  gSmooth=0;
  check("viscous damping",make(1.012,0.97,0.01,5,1e-5),1,mu,lam);
  check("viscous damping taut",make(1.008,1.004,0.003,6,1e-5),1,mu,lam);
  check("lagged hysteresis",make(1.012,0.97,0.01,9,1e-5),2,mu,lam);
  check("lagged, equal stretches",make(1.010,1.0100001,0,10,0),2,mu,lam);
  check("implicit hysteresis",make(1.012,0.97,0.01,7,1e-5),3,mu,lam);
  check("implicit hysteresis 2",make(1.0,0.995,0.002,8,1e-5),3,mu,lam);
  // hysteresis loop check: RT = (1-m)/(1+m) for a uniaxial strip loaded quasi-statically
  { double m=0.18, ein=0, eout=0, s0=1.0, N=2000; double prevS=1.0;
    for(int k=1;k<=N;k++){ double sa=1+0.012*k/N; double g[2],H[3]; Fabric_TF_Relaxed(sa,0.9,mu,lam,g,H); double dS=sa-prevS; ein+= (g[0]*(1+m))*dS; prevS=sa; }
    for(int k=N-1;k>=0;k--){ double sa=1+0.012*k/N; double g[2],H[3]; Fabric_TF_Relaxed(sa+0.012/N,0.9,mu,lam,g,H); double dS=0.012/N; eout+= (g[0]*(1-m))*dS; }
    printf("model RT for mu_h=0.18: %.3f (expected %.3f)\n", eout/ein, (1-m)/(1+m)); }
  printf("%s\n",fails?"FAILURES":"ALL OK");
  return fails;
}
