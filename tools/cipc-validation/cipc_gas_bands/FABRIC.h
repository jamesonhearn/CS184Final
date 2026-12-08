#pragma once
// Project fabric mechanics: tension-field membrane and principal-stretch damping.
//
// 1. Tension-field (wrinkling) membrane. C-IPC's plane-stress Neo-Hookean membrane
//    resists in-plane compression as stiffly as tension. A woven fabric does not: it
//    buckles into wrinkles far finer than any practical mesh, at almost no stress
//    (bending rigidity ~1e-6 N m). Tension-field theory (Wagner; Pipkin 1986,
//    "relaxed energy"; Steigmann 1990) replaces the energy by its relaxation: with
//    principal stretches s_a >= s_b of the apparent (mesh) deformation and w(s) the
//    natural width of a strip stretched to s in uniaxial tension
//    (d psi / d s_b (s, w) = 0),
//        taut      (s_a > 1, s_b >= w(s_a)):  psi(s_a, s_b)          (C-IPC Neo-Hookean)
//        wrinkled  (s_a > 1, s_b <  w(s_a)):  U(s_a) = psi(s_a, w(s_a))
//        slack     (s_a <= 1):                0
//    The relaxed energy is C1 across the region boundaries, invariant under rigid
//    motion, and never stores energy in compression. The upper strain-limiting barrier
//    (INEXT.h) is unchanged and still carries large tension.
//
// 2. Fabric hysteresis (default damping). Woven fabric loses a load-independent fraction
//    of its tensile work per load-unload cycle through yarn and coating friction: Kawabata
//    tensile resilience RT = 63-74 % for polyester filament wovens (Singha & Behera 2018),
//    almost rate independent. Model: internal friction proportional to the lagged principal
//    tension, dissipation rate  mu_h * sum_i tau_i^n |ds_i/dt|. Loading then needs
//    (1 + mu_h) and unloading returns (1 - mu_h) of the elastic work, so
//    RT = (1 - mu_h) / (1 + mu_h). Backward Euler gives the incremental potential term
//    h^2 vol mu_h sum_i tau_i^n f_eps(|s_i - s_i^n|) with IPC's C1 mollifier f_eps (static
//    friction smoothed below a stretch increment eps), exactly like IPC's lagged friction.
//    Nothing is dissipated in rigid motion or in the wrinkled direction (tau = 0).
//    Default 'lagged' form: the friction's effective viscosity is lagged on the previous
//    step's stretch rate, c_i = mu_h tau_i^n / max(|ds_i/dt|^(n-1), r_eps), and the step
//    takes the quadratic term (h c_i / 2) vol (s_i - s_i^n)^2. At a steady rate this
//    dissipates exactly mu_h tau |ds/dt|; it is a positive quadratic, so it never adds
//    energy, and Newton keeps its usual convergence (one IRLS iteration per step instead
//    of an inner IRLS loop). 'implicit' keeps the mollified |.| inside the step (IPC
//    style, exact rate independence within the step, linear Newton convergence).
//
// 3. Optional viscous damping (stiffness-proportional, in principal-stretch space). Woven fabric
//    dissipates in loading-unloading through yarn and coating friction (tensile
//    resilience well below 100 %). The model: a Rayleigh dissipation
//        D = 1/2 beta  ds^T K_n ds,   K_n = d^2(psi_relaxed + barrier)/ds^2 at the step
//    start, ds = principal stretch rates. Backward Euler turns it into the incremental
//    potential term (h beta / 2) vol (s - s_n)^T K_n (s - s_n). It damps only what
//    stores energy: nothing in rigid motion, nothing in the wrinkled (compression)
//    direction, the taut tangent stiffness elsewhere. Loss factor tan(delta) = beta*omega.
//
// All functions are inactive until enabled from Python (Set_Fabric_Tension_Field,
// Set_Fabric_Damping), so an unpatched run is bit-for-bit unchanged.

#include <Eigen/Dense>
#include <Eigen/SVD>
#include <algorithm>
#include <cmath>
#include <vector>

namespace JGSL {

inline void Fabric_Mollifier(double x, double eps, double& f, double& f1, double& f2);
struct FabricStepState { double C[3]; double N[4]; double K[3]; };   // C00 C11 C01; N col-major

struct FabricSettings {
    bool tensionField = false;
    double tfSmoothing = 1e-3;  // tension-field smoothing width in stretch (0 = sharp)
    double beta = 0.0;          // s; stiffness-proportional (viscous) damping coefficient
    double muH = 0.0;           // internal (hysteretic) friction coefficient
    double epsH = 1e-5;         // implicit form: stretch increment below which friction is smoothed
    bool hystLagged = true;     // lagged-viscosity form (default) or implicit mollified form
    double rateEps = 1e-4;      // lagged form: stretch-rate floor, 1/s (dissipation within ~1 % of exact for 0.5-3 s cycles)
    std::vector<double> xPrevPrev; // positions at the previous distinct step start
    double hLag = 0.0;          // time between the two starts
    double lastH = 0.0;         // step size passed with the latest start
    std::vector<double> xPrev;  // positions at the step start
    bool prevDirty = true;
    std::vector<FabricStepState> visc;  // per element: step-start strain frame + viscous tangent
    std::vector<FabricStepState> hyst;  // per element: same frame + friction coefficients
};
inline FabricSettings& Fabric_Settings() { static FabricSettings s; return s; }

// ---------------------------------------------------------------- element mathematics
// Neo-Hookean (C-IPC membrane, plane stress) in principal stretches:
//   psi = mu/2 (a^2 + b^2 - 2 - 2 ln J) + lam/2 ln^2 J,   J = a b
inline double Fabric_NH_Psi(double a, double b, double mu, double lam)
{
    const double lJ = std::log(a * b);
    return mu / 2 * (a * a + b * b - 2 - 2 * lJ) + lam / 2 * lJ * lJ;
}
inline void Fabric_NH_Derivatives(double a, double b, double mu, double lam,
    double& pa, double& pb, double& paa, double& pbb, double& pab)
{
    const double lJ = std::log(a * b);
    pa = mu * (a - 1 / a) + lam * lJ / a;
    pb = mu * (b - 1 / b) + lam * lJ / b;
    paa = mu * (1 + 1 / (a * a)) + lam * (1 - lJ) / (a * a);
    pbb = mu * (1 + 1 / (b * b)) + lam * (1 - lJ) / (b * b);
    pab = lam / (a * b);
}
// Natural width w(s): mu (w^2 - 1) + lam ln(s w) = 0 (uniaxial tension, free sides).
inline double Fabric_Natural_Width(double s, double mu, double lam)
{
    if (lam <= 0) return 1.0;
    double w = std::exp(-lam * std::log(s) / (2 * mu + lam));   // linearized root: few Newton steps
    for (int it = 0; it < 50; ++it) {
        const double g = mu * (w * w - 1) + lam * std::log(s * w);
        const double dg = 2 * mu * w + lam / w;
        double next = w - g / dg;
        if (next <= 0.5 * w) next = 0.5 * w;
        const bool done = std::abs(next - w) < 1e-15 * std::max(1.0, w);
        w = next;
        if (done) break;
    }
    return w;
}
// Relaxed (tension-field) energy per volume and its stretch derivatives; a >= b.
// Region: 0 slack, 1 wrinkled, 2 taut.
inline double Fabric_TF_Relaxed(double a, double b, double mu, double lam,
    double g[2], double H[3], int* region = nullptr)
{
    g[0] = g[1] = H[0] = H[1] = H[2] = 0.0;
    if (a <= 1.0) { if (region) *region = 0; return 0.0; }
    const double w = Fabric_Natural_Width(a, mu, lam);
    double pa, pb, paa, pbb, pab;
    if (b >= w) {
        Fabric_NH_Derivatives(a, b, mu, lam, pa, pb, paa, pbb, pab);
        g[0] = pa; g[1] = pb; H[0] = paa; H[1] = pbb; H[2] = pab;
        if (region) *region = 2;
        return Fabric_NH_Psi(a, b, mu, lam);
    }
    Fabric_NH_Derivatives(a, w, mu, lam, pa, pb, paa, pbb, pab);
    g[0] = pa;                        // dU/da = psi_a (psi_b = 0 at the natural width)
    H[0] = paa - pab * pab / pbb;     // d2U/da2 = psi_aa + psi_ab w', w' = -psi_ab / psi_bb
    if (region) *region = 1;
    return Fabric_NH_Psi(a, w, mu, lam);
}

// Smoothed tension field. The sharp relaxation is only C1 (its Hessian jumps where an element
// switches taut <-> wrinkled <-> slack), which costs Newton its quadratic convergence when many
// elements switch, as in a folding tube. Smoothed form, with sp_d(u) = d ln(1 + e^(u/d)):
//     A = 1 + sp_d(a - 1),   B = b + sp_d(w(A) - b),   f(a, b) = psi(A, B).
// Far inside a region it equals the sharp relaxed energy (taut: A = a, B = b, Neo-Hookean;
// wrinkled: B = w(A); slack: A ~ 1, energy ~ 0); within ~d of a boundary it blends smoothly.
// The stress it leaves is at most psi_bb d ln2 ~ E t * 7e-4 (0.02 N/m for E t = 26 N/m) where
// the sharp model has none. C-infinity. d = 0 gives the sharp form.
inline void Fabric_NH_Third(double a, double b, double mu, double lam,
    double& paaa, double& paab, double& pabb, double& pbbb)
{
    const double lJ = std::log(a * b);
    paaa = -2 * mu / (a * a * a) - lam * (3 - 2 * lJ) / (a * a * a);
    pbbb = -2 * mu / (b * b * b) - lam * (3 - 2 * lJ) / (b * b * b);
    paab = -lam / (a * a * b);
    pabb = -lam / (a * b * b);
}
inline void Fabric_Softplus(double u, double d, double& sp, double& sg, double& sg1)
{
    const double z = u / d;
    sp = z > 0 ? u + d * std::log1p(std::exp(-z)) : d * std::log1p(std::exp(z));
    sg = z > 0 ? 1 / (1 + std::exp(-z)) : std::exp(z) / (1 + std::exp(z));
    sg1 = sg * (1 - sg) / d;
}
inline double Fabric_TF_Smooth(double a, double b, double mu, double lam, double d, double g[2], double H[3])
{
    if (d <= 0) return Fabric_TF_Relaxed(a, b, mu, lam, g, H);
    double spA, sA, sA1;
    Fabric_Softplus(a - 1, d, spA, sA, sA1);
    const double A = 1 + spA, A1 = sA, A2 = sA1;
    const double w = Fabric_Natural_Width(A, mu, lam);
    double pa, pb, paa, pbb, pab, paaa, paab, pabb, pbbb;
    Fabric_NH_Derivatives(A, w, mu, lam, pa, pb, paa, pbb, pab);
    Fabric_NH_Third(A, w, mu, lam, paaa, paab, pabb, pbbb);
    const double w1 = -pab / pbb;
    const double w2 = -(paab + 2 * pabb * w1 + pbbb * w1 * w1) / pbb;
    double spB, sB, sB1;
    Fabric_Softplus(w - b, d, spB, sB, sB1);
    const double B = b + spB;
    const double Ba = sB * w1 * A1, Bb = 1 - sB;
    const double Baa = sB1 * (w1 * A1) * (w1 * A1) + sB * (w2 * A1 * A1 + w1 * A2);
    const double Bab = -sB1 * w1 * A1, Bbb = sB1;
    Fabric_NH_Derivatives(A, B, mu, lam, pa, pb, paa, pbb, pab);
    g[0] = pa * A1 + pb * Ba;
    g[1] = pb * Bb;
    H[0] = paa * A1 * A1 + 2 * pab * A1 * Ba + pbb * Ba * Ba + pa * A2 + pb * Baa;
    H[1] = pbb * Bb * Bb + pb * Bbb;
    H[2] = pab * A1 * Bb + pbb * Ba * Bb + pb * Bab;
    return Fabric_NH_Psi(A, B, mu, lam);
}

// Deformation gradient F (3x2) of a triangle with rest Gram matrix Bsqr (C-IPC IB).
template <class T>
inline void Fabric_Frame(const Eigen::Matrix<T, 3, 1>& x1, const Eigen::Matrix<T, 3, 1>& x2,
    const Eigen::Matrix<T, 3, 1>& x3, const Eigen::Matrix<T, 2, 2>& Bsqr,
    Eigen::Matrix<T, 2, 2>& IB, Eigen::Matrix<T, 3, 2>& F)
{
    Eigen::Matrix<T, 2, 2> B;
    B(0, 0) = std::sqrt(Bsqr(0, 0));
    B(1, 0) = 0;
    B(0, 1) = Bsqr(0, 1) / B(0, 0);
    B(1, 1) = std::sqrt(Bsqr(1, 1) - Bsqr(0, 1) * Bsqr(0, 1) / Bsqr(0, 0));
    IB = B.inverse();
    Eigen::Matrix<T, 3, 2> A;
    A.col(0) = x2 - x1;
    A.col(1) = x3 - x1;
    F = A * IB;
}
template <class T>
inline void Fabric_Map_Gradient(const Eigen::Matrix<T, 2, 2>& IB, const Eigen::Matrix<T, 3, 2>& dF,
    Eigen::Matrix<T, 9, 1>& g)
{
    g.template segment<3>(0) = -(IB(0, 0) + IB(1, 0)) * dF.col(0) - (IB(0, 1) + IB(1, 1)) * dF.col(1);
    g.template segment<3>(3) = IB(0, 0) * dF.col(0) + IB(0, 1) * dF.col(1);
    g.template segment<3>(6) = IB(1, 0) * dF.col(0) + IB(1, 1) * dF.col(1);
}
template <class T>
inline void Fabric_Map_Hessian(const Eigen::Matrix<T, 2, 2>& IB, const Eigen::Matrix<T, 6, 6>& HF,
    Eigen::Matrix<T, 9, 9>& H)
{
    Eigen::Matrix<T, 9, 6> mid;
    for (int c = 0; c < 6; ++c) {
        mid.col(c).template segment<3>(0) = -(IB(0, 0) + IB(1, 0)) * HF.col(c).template segment<3>(0) -
            (IB(0, 1) + IB(1, 1)) * HF.col(c).template segment<3>(3);
        mid.col(c).template segment<3>(3) = IB(0, 0) * HF.col(c).template segment<3>(0) + IB(0, 1) * HF.col(c).template segment<3>(3);
        mid.col(c).template segment<3>(6) = IB(1, 0) * HF.col(c).template segment<3>(0) + IB(1, 1) * HF.col(c).template segment<3>(3);
    }
    for (int r = 0; r < 9; ++r) {
        H.row(r).template segment<3>(0) = -(IB(0, 0) + IB(1, 0)) * mid.row(r).template segment<3>(0) -
            (IB(0, 1) + IB(1, 1)) * mid.row(r).template segment<3>(3);
        H.row(r).template segment<3>(3) = IB(0, 0) * mid.row(r).template segment<3>(0) + IB(0, 1) * mid.row(r).template segment<3>(3);
        H.row(r).template segment<3>(6) = IB(1, 0) * mid.row(r).template segment<3>(0) + IB(1, 1) * mid.row(r).template segment<3>(3);
    }
}
// Derivatives of f(sigma_0, sigma_1) with respect to F (3x2), given f_i (fg) and f_ij
// (fH: 00, 11, 01). Hessian by the analytic eigensystem of isotropic energies (Smith,
// De Goes & Kim 2019, extended to a 3x2 F): stretch block f_ij on u_i v_i^T; twist
// (u1 v0^T - u0 v1^T)/sqrt2 with (f0 + f1)/(s0 + s1); flip (u1 v0^T + u0 v1^T)/sqrt2 with
// (f0 - f1)/(s0 - s1) (limit f00 - f01 at equal stretches); out of plane u2 v_i^T with
// f_i / s_i. Exact, and well defined at repeated singular values.
template <class T>
inline void Fabric_Singular_Value_Derivatives(const Eigen::JacobiSVD<Eigen::Matrix<T, 3, 2>>& svd,
    const T fg[2], const T fH[3], bool hessian, Eigen::Matrix<T, 3, 2>& dF, Eigen::Matrix<T, 6, 6>& HF)
{
    const auto& U = svd.matrixU();
    const auto& V = svd.matrixV();
    const T s0 = svd.singularValues()[0], s1 = svd.singularValues()[1];
    auto vec = [](const Eigen::Matrix<T, 3, 2>& M) {
        Eigen::Matrix<T, 6, 1> r; r.template segment<3>(0) = M.col(0); r.template segment<3>(3) = M.col(1); return r;
    };
    const Eigen::Matrix<T, 3, 2> D0 = U.col(0) * V.col(0).transpose(), D1 = U.col(1) * V.col(1).transpose();
    dF = fg[0] * D0 + fg[1] * D1;
    if (!hessian) return;
    const Eigen::Matrix<T, 6, 1> d0 = vec(D0), d1 = vec(D1);
    const T r2 = std::sqrt(T(0.5));
    const Eigen::Matrix<T, 6, 1> tw = r2 * vec(U.col(1) * V.col(0).transpose() - U.col(0) * V.col(1).transpose());
    const Eigen::Matrix<T, 6, 1> fl = r2 * vec(U.col(1) * V.col(0).transpose() + U.col(0) * V.col(1).transpose());
    const Eigen::Matrix<T, 6, 1> n0 = vec(U.col(2) * V.col(0).transpose()), n1 = vec(U.col(2) * V.col(1).transpose());
    const T lamT = (s0 + s1) > 1e-12 ? (fg[0] + fg[1]) / (s0 + s1) : fH[0] - fH[2];
    const T lamL = std::abs(s0 - s1) > 1e-6 * std::max(T(1), s0) ? (fg[0] - fg[1]) / (s0 - s1) : fH[0] - fH[2];
    const T lamN0 = s0 > 1e-12 ? fg[0] / s0 : fH[0];
    const T lamN1 = s1 > 1e-12 ? fg[1] / s1 : fH[1];
    HF = fH[0] * d0 * d0.transpose() + fH[1] * d1 * d1.transpose() + fH[2] * (d0 * d1.transpose() + d1 * d0.transpose()) +
        lamT * tw * tw.transpose() + lamL * fl * fl.transpose() + lamN0 * n0 * n0.transpose() + lamN1 * n1 * n1.transpose();
}

// Upper strain barrier per volume (INEXT.h f_sl_u family, C2 form) in one stretch.
inline void Fabric_Barrier_Derivatives(double s, double slim, double sHat, double kappa,
    double& g, double& h)
{
    g = h = 0.0;
    if (kappa <= 0 || s <= sHat || s >= slim) return;
    const double a = sHat - s, b = slim - s, c = a / b, d2 = (slim - sHat) * (slim - sHat);
    g = kappa * (2 * a * std::log(b / (slim - sHat)) + a * a / b) / d2;
    h = kappa * (-2 * std::log(b / (slim - sHat)) + c * (c - 4)) / d2;
}

// One element, tension-field energy (per volume, unscaled). Returns psi; fills the x
// gradient and (optionally, unprojected) Hessian.
template <class T>
inline T Fabric_TF_Element(const Eigen::Matrix<T, 3, 1>& x1, const Eigen::Matrix<T, 3, 1>& x2,
    const Eigen::Matrix<T, 3, 1>& x3, const Eigen::Matrix<T, 2, 2>& Bsqr, T mu, T lam,
    int want, Eigen::Matrix<T, 9, 1>* g, Eigen::Matrix<T, 9, 9>* H, T smoothing = 0)
{
    Eigen::Matrix<T, 2, 2> IB; Eigen::Matrix<T, 3, 2> F;
    Fabric_Frame(x1, x2, x3, Bsqr, IB, F);
    Eigen::JacobiSVD<Eigen::Matrix<T, 3, 2>> svd(F, want ? (Eigen::ComputeFullU | Eigen::ComputeFullV) : 0);
    T fg[2], fH[3];
    const T psi = Fabric_TF_Smooth(svd.singularValues()[0], svd.singularValues()[1], mu, lam, smoothing, fg, fH);
    if (want) {
        Eigen::Matrix<T, 3, 2> dF; Eigen::Matrix<T, 6, 6> HF;
        Fabric_Singular_Value_Derivatives(svd, fg, fH, want > 1, dF, HF);
        if (g) Fabric_Map_Gradient(IB, dF, *g);
        if (want > 1 && H) Fabric_Map_Hessian(IB, HF, *H);
    }
    return psi;
}

// Damping and hysteresis act on the strain increment along the principal directions of the
// step start: de_i = N_i^T (C - C_n) N_i / 2, C = F^T F (rest-orthonormal frame), N_i the
// right singular vectors at the step start. de_i is quadratic in x, invariant under rigid
// motion, ~ s_i - s_i^n for small strain, and needs no ordering of singular values (the
// sorted-stretch form has a kink wherever two near-equal stretches swap order, which is
// everywhere in a pressurized tube, and stalls Newton). Modes:
//   0 viscous  : g = 1/2 de^T K de          (K: 00, 11, 01)
//   1 lagged   : g = 1/2 sum c_i de_i^2      (c_i in K[0], K[1])
//   2 implicit : g = sum tau_i f_eps(|de_i|) (tau_i in K[0], K[1]); ipcCurvature as above

template <class T>
inline T Fabric_Strain_Damping_Element(const Eigen::Matrix<T, 3, 1>& x1, const Eigen::Matrix<T, 3, 1>& x2,
    const Eigen::Matrix<T, 3, 1>& x3, const Eigen::Matrix<T, 2, 2>& Bsqr, const FabricStepState& st0,
    int mode, T eps, int want, Eigen::Matrix<T, 9, 1>* g, Eigen::Matrix<T, 9, 9>* H, bool ipcCurvature = true)
{
    Eigen::Matrix<T, 2, 2> IB; Eigen::Matrix<T, 3, 2> F;
    Fabric_Frame(x1, x2, x3, Bsqr, IB, F);
    const Eigen::Matrix<T, 2, 2> C = F.transpose() * F;
    Eigen::Matrix<T, 2, 2> Cn; Cn << st0.C[0], st0.C[2], st0.C[2], st0.C[1];
    Eigen::Matrix<T, 2, 2> N; N << st0.N[0], st0.N[2], st0.N[1], st0.N[3];
    const Eigen::Matrix<T, 2, 2> dC = T(0.5) * (C - Cn);
    T de[2] = { N.col(0).dot(dC * N.col(0)), N.col(1).dot(dC * N.col(1)) };
    T val = 0, gd[2] = { 0, 0 }, hd[3] = { 0, 0, 0 };
    if (mode == 0) {
        gd[0] = st0.K[0] * de[0] + st0.K[2] * de[1];
        gd[1] = st0.K[2] * de[0] + st0.K[1] * de[1];
        hd[0] = st0.K[0]; hd[1] = st0.K[1]; hd[2] = st0.K[2];
        val = T(0.5) * (de[0] * gd[0] + de[1] * gd[1]);
    }
    else if (mode == 1) {
        for (int i = 0; i < 2; ++i) { gd[i] = st0.K[i] * de[i]; hd[i] = st0.K[i]; val += T(0.5) * st0.K[i] * de[i] * de[i]; }
    }
    else {
        for (int i = 0; i < 2; ++i) {
            if (st0.K[i] <= 0) continue;
            T f, f1, f2; const T x = std::abs(de[i]);
            Fabric_Mollifier(x, eps, f, f1, f2);
            val += st0.K[i] * f;
            gd[i] = st0.K[i] * f1 * (de[i] >= 0 ? 1 : -1);
            hd[i] = st0.K[i] * (ipcCurvature ? (x > 0 ? f1 / x : 2 / eps) : f2);
        }
    }
    if (want) {
        // d de_i / dF = F N_i N_i^T ;  d2 de_i / dF2 = (N_i N_i^T) (x) I_3
        Eigen::Matrix<T, 3, 2> D[2];
        Eigen::Matrix<T, 6, 1> d[2];
        for (int i = 0; i < 2; ++i) {
            D[i] = F * N.col(i) * N.col(i).transpose();
            d[i].template segment<3>(0) = D[i].col(0);
            d[i].template segment<3>(3) = D[i].col(1);
        }
        if (g) Fabric_Map_Gradient(IB, Eigen::Matrix<T, 3, 2>(gd[0] * D[0] + gd[1] * D[1]), *g);
        if (want > 1 && H) {
            Eigen::Matrix<T, 6, 6> HF = hd[0] * d[0] * d[0].transpose() + hd[1] * d[1] * d[1].transpose() +
                hd[2] * (d[0] * d[1].transpose() + d[1] * d[0].transpose());
            for (int i = 0; i < 2; ++i) {
                if (gd[i] == 0) continue;
                const Eigen::Matrix<T, 2, 2> P = N.col(i) * N.col(i).transpose();
                for (int a = 0; a < 2; ++a)
                    for (int b = 0; b < 2; ++b)
                        HF.template block<3, 3>(3 * a, 3 * b) += gd[i] * P(a, b) * Eigen::Matrix<T, 3, 3>::Identity();
            }
            Fabric_Map_Hessian(IB, HF, *H);
        }
    }
    return val;
}

// IPC friction mollifier: f(x) = x for x >= eps, C1 cubic below (f(0) = eps/3).
inline void Fabric_Mollifier(double x, double eps, double& f, double& f1, double& f2)
{
    if (x >= eps) { f = x; f1 = 1; f2 = 0; return; }
    f = -x * x * x / (3 * eps * eps) + x * x / eps + eps / 3;
    f1 = -x * x / (eps * eps) + 2 * x / eps;
    f2 = -2 * x / (eps * eps) + 2 / eps;
}
// Principal tensions (per volume) of relaxed membrane + upper barrier, clipped at zero.
inline void Fabric_Stretch_Tension(double a, double b, double mu, double lam, bool tensionField,
    double slim, double sHat, double kappa, double t[2], double smoothing = 0)
{
    double g[2], H[3];
    if (tensionField) {
        Fabric_TF_Smooth(a, b, mu, lam, smoothing, g, H);
    }
    else {
        Fabric_NH_Derivatives(a, b, mu, lam, g[0], g[1], H[0], H[1], H[2]);
    }
    double bg, bh;
    Fabric_Barrier_Derivatives(a, slim, sHat, kappa, bg, bh); g[0] += bg;
    Fabric_Barrier_Derivatives(b, slim, sHat, kappa, bg, bh); g[1] += bg;
    t[0] = std::max(0.0, g[0]); t[1] = std::max(0.0, g[1]);
}

// Tangent of relaxed membrane + upper barrier in stretch space (per volume), for damping.
inline void Fabric_Stretch_Tangent(double a, double b, double mu, double lam, bool tensionField,
    double slim, double sHat, double kappa, double K[3], double smoothing = 0)
{
    double g[2], H[3];
    if (tensionField) {
        Fabric_TF_Smooth(a, b, mu, lam, smoothing, g, H);
    }
    else {
        double pa, pb;
        Fabric_NH_Derivatives(a, b, mu, lam, pa, pb, H[0], H[1], H[2]);
    }
    double bg, bh;
    Fabric_Barrier_Derivatives(a, slim, sHat, kappa, bg, bh); H[0] += bh;
    Fabric_Barrier_Derivatives(b, slim, sHat, kappa, bg, bh); H[1] += bh;
    // Damping matrix must be positive semidefinite.
    Eigen::Matrix2d M; M << H[0], H[2], H[2], H[1];
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> es(M);
    Eigen::Vector2d ev = es.eigenvalues().cwiseMax(0.0);
    M = es.eigenvectors() * ev.asDiagonal() * es.eigenvectors().transpose();
    K[0] = M(0, 0); K[1] = M(1, 1); K[2] = M(0, 1);
}

} // namespace JGSL

#ifndef FABRIC_STANDALONE
// ------------------------------------------------------------ C-IPC integration
namespace JGSL {

inline void Set_Fabric_Tension_Field(bool on) { Fabric_Settings().tensionField = on; }
inline void Set_Fabric_Tension_Field_Smoothing(double d) { Fabric_Settings().tfSmoothing = d > 0 ? d : 0.0; }
inline bool Fabric_Tension_Field_Enabled() { return Fabric_Settings().tensionField; }
inline void Set_Fabric_Damping(double beta) { Fabric_Settings().beta = beta > 0 ? beta : 0.0; }
inline double Fabric_Damping() { return Fabric_Settings().beta; }
inline void Set_Fabric_Hysteresis(double muH, double eps)
{
    Fabric_Settings().muH = muH > 0 ? muH : 0.0;
    Fabric_Settings().epsH = eps > 0 ? eps : 1e-5;
}
inline double Fabric_Hysteresis() { return Fabric_Settings().muH; }
inline void Set_Fabric_Hysteresis_Form(bool lagged, double rateEps)
{
    Fabric_Settings().hystLagged = lagged;
    Fabric_Settings().rateEps = rateEps > 0 ? rateEps : 1e-4;
}
// Call before every native step with that step's size. A repeated call from the same
// state (step control restored it to redo smaller steps) keeps the lagged rate.
inline void Set_Fabric_Step_Start(MESH_NODE<double, 3>& X, double h)
{
    auto& s = Fabric_Settings();
    std::vector<double> x(3 * X.size);
    for (int i = 0; i < X.size; ++i) {
        const VECTOR<double, 3>& xi = std::get<0>(X.Get_Unchecked(i));
        for (int d = 0; d < 3; ++d) x[3 * i + d] = xi[d];
    }
    bool same = s.xPrev.size() == x.size();
    for (size_t k = 0; same && k < x.size(); ++k) same = (x[k] == s.xPrev[k]);
    if (!same) {
        s.xPrevPrev.swap(s.xPrev);
        s.hLag = s.lastH;
        s.xPrev.swap(x);
    }
    s.lastH = h;
    s.prevDirty = true;
}

template <class T, int dim>
inline Eigen::Matrix<T, 3, 1> Fabric_X(MESH_NODE<T, dim>& X, int i)
{
    const VECTOR<T, dim>& x = std::get<0>(X.Get_Unchecked(i));
    return Eigen::Matrix<T, 3, 1>(x[0], x[1], x[2]);
}
template <class T, int dim>
inline Eigen::Matrix<T, 2, 2> Fabric_Bsqr(MESH_ELEM_ATTR<T, dim - 1>& elemAttr, int id)
{
    const MATRIX<T, dim - 1>& B = std::get<FIELDS<MESH_ELEM_ATTR<T, dim>>::IB>(elemAttr.Get_Unchecked(id));
    Eigen::Matrix<T, 2, 2> M;
    M << B(0, 0), B(0, 1), B(1, 0), B(1, 1);
    return M;
}
inline bool Fabric_Damping_Active() { auto& s = Fabric_Settings(); return (s.beta > 0 || s.muH > 0) && !s.xPrev.empty(); }

template <class T, int dim>
void Fabric_Prepare_Damping(MESH_ELEM<dim - 1>& Elem, MESH_ELEM_ATTR<T, dim - 1>& elemAttr,
    FIXED_COROTATED<T, dim - 1>& elasticityAttr, const VECTOR<T, 2>& s, const VECTOR<T, 2>& sHat,
    const VECTOR<T, 2>& kappa_s)
{
    auto& st = Fabric_Settings();
    if (!st.prevDirty && st.visc.size() == size_t(Elem.size)) return;
    st.visc.assign(Elem.size, FabricStepState{ { 1, 1, 0 }, { 1, 0, 0, 1 }, { 0, 0, 0 } });
    st.hyst = st.visc;
    const bool haveRate = st.xPrevPrev.size() == st.xPrev.size() && st.hLag > 0;
    Elem.Join(elasticityAttr).Par_Each([&](int id, auto data) {
        auto &[elemVInd, F_, vol, lambda, mu] = data;
        if (3 * std::max({ elemVInd[0], elemVInd[1], elemVInd[2] }) + 2 >= int(st.xPrev.size())) return;
        Eigen::Matrix<T, 3, 1> x[3];
        for (int v = 0; v < 3; ++v) x[v] = Eigen::Matrix<T, 3, 1>(&st.xPrev[3 * elemVInd[v]]);
        Eigen::Matrix<T, 2, 2> IB; Eigen::Matrix<T, 3, 2> F;
        const Eigen::Matrix<T, 2, 2> Bs = Fabric_Bsqr<T, dim>(elemAttr, id);
        Fabric_Frame(x[0], x[1], x[2], Bs, IB, F);
        Eigen::JacobiSVD<Eigen::Matrix<T, 3, 2>> svd(F, Eigen::ComputeFullU | Eigen::ComputeFullV);
        const T a = svd.singularValues()[0], b = svd.singularValues()[1];
        const Eigen::Matrix<T, 2, 2> C = F.transpose() * F, N = svd.matrixV();
        FabricStepState fs;
        fs.C[0] = C(0, 0); fs.C[1] = C(1, 1); fs.C[2] = C(0, 1);
        fs.N[0] = N(0, 0); fs.N[1] = N(1, 0); fs.N[2] = N(0, 1); fs.N[3] = N(1, 1);
        // strain = stretch to first order: the stretch-space tangent and tensions carry over
        Fabric_Stretch_Tangent(a, b, mu, lambda, st.tensionField, s[0], sHat[0], kappa_s[0], fs.K, st.tfSmoothing);
        st.visc[id] = fs;
        T tau[2];
        Fabric_Stretch_Tension(a, b, mu, lambda, st.tensionField, s[0], sHat[0], kappa_s[0], tau, st.tfSmoothing);
        FabricStepState fh = fs;
        fh.K[2] = 0;
        if (st.hystLagged) {
            T rate[2] = { 0, 0 };
            if (haveRate) {
                Eigen::Matrix<T, 3, 1> y[3];
                for (int v = 0; v < 3; ++v) y[v] = Eigen::Matrix<T, 3, 1>(&st.xPrevPrev[3 * elemVInd[v]]);
                Eigen::Matrix<T, 2, 2> IB2; Eigen::Matrix<T, 3, 2> F2;
                Fabric_Frame(y[0], y[1], y[2], Bs, IB2, F2);
                const Eigen::Matrix<T, 2, 2> dC = T(0.5) * (C - F2.transpose() * F2);
                for (int i = 0; i < 2; ++i) rate[i] = N.col(i).dot(dC * N.col(i)) / st.hLag;
            }
            for (int i = 0; i < 2; ++i) fh.K[i] = st.muH * tau[i] / std::max(std::abs(rate[i]), st.rateEps);
        }
        else {
            fh.K[0] = tau[0]; fh.K[1] = tau[1];
        }
        st.hyst[id] = fh;
    });
    st.prevDirty = false;
}

// Per element damping energy (per volume times the step weights), gradient or Hessian.
template <class T>
inline T Fabric_Damping_Terms(const Eigen::Matrix<T, 3, 1>& x1, const Eigen::Matrix<T, 3, 1>& x2,
    const Eigen::Matrix<T, 3, 1>& x3, const Eigen::Matrix<T, 2, 2>& Bs, int id, T h, T vol, int want,
    Eigen::Matrix<T, 9, 1>* g, Eigen::Matrix<T, 9, 9>* H)
{
    auto& st = Fabric_Settings();
    T E = 0;
    Eigen::Matrix<T, 9, 1> gk; Eigen::Matrix<T, 9, 9> Hk;
    if (g) g->setZero();
    if (H) H->setZero();
    auto add = [&](T w, const FabricStepState& fs, int mode) {
        E += w * Fabric_Strain_Damping_Element<T>(x1, x2, x3, Bs, fs, mode, st.epsH, want, &gk, &Hk);
        if (want && g) *g += w * gk;
        if (want > 1 && H) *H += w * Hk;
    };
    if (st.beta > 0) add(h * st.beta * vol, st.visc[id], 0);
    if (st.muH > 0) {
        if (st.hystLagged) add(h * vol, st.hyst[id], 1);
        else add(h * h * st.muH * vol, st.hyst[id], 2);
    }
    return E;
}

// ---- tension-field membrane (replaces Compute_Membrane_* when enabled)
template <class T, int dim>
void Compute_Fabric_Membrane_Energy(MESH_ELEM<dim - 1>& Elem, T h, const std::vector<bool>& DBCb,
    MESH_NODE<T, dim>& X, MESH_ELEM_ATTR<T, dim - 1>& elemAttr, FIXED_COROTATED<T, dim - 1>& elasticityAttr, T& E)
{
    std::vector<T> e(Elem.size, T(0));
    const T d = T(Fabric_Settings().tfSmoothing);
    Elem.Join(elasticityAttr).Par_Each([&](int id, auto data) {
        auto &[elemVInd, F_, vol, lambda, mu] = data;
        if (DBCb[elemVInd[0]] && DBCb[elemVInd[1]] && DBCb[elemVInd[2]]) return;
        e[id] = h * h * vol * Fabric_TF_Element<T>(Fabric_X(X, elemVInd[0]), Fabric_X(X, elemVInd[1]), Fabric_X(X, elemVInd[2]),
            Fabric_Bsqr<T, dim>(elemAttr, id), mu, lambda, 0, nullptr, nullptr, d);
    });
    for (const T v : e) E += v;
}
template <class T, int dim>
void Fabric_Add_Gradient(MESH_NODE_ATTR<T, dim>& nodeAttr, const VECTOR<int, 3>& v, const Eigen::Matrix<T, 9, 1>& g, T scale)
{
    for (int k = 0; k < 3; ++k) {
        VECTOR<T, dim>& gk = std::get<FIELDS<MESH_NODE_ATTR<T, dim>>::g>(nodeAttr.Get_Unchecked(v[k]));
        for (int d = 0; d < dim; ++d) gk[d] += scale * g[3 * k + d];
    }
}
template <class T, int dim>
void Compute_Fabric_Membrane_Gradient(MESH_ELEM<dim - 1>& Elem, T h, const std::vector<bool>& DBCb,
    MESH_NODE<T, dim>& X, MESH_NODE_ATTR<T, dim>& nodeAttr, MESH_ELEM_ATTR<T, dim - 1>& elemAttr,
    FIXED_COROTATED<T, dim - 1>& elasticityAttr)
{
    std::vector<Eigen::Matrix<T, 9, 1>> ge(Elem.size, Eigen::Matrix<T, 9, 1>::Zero());
    const T d = T(Fabric_Settings().tfSmoothing);
    Elem.Join(elasticityAttr).Par_Each([&](int id, auto data) {
        auto &[elemVInd, F_, vol, lambda, mu] = data;
        if (DBCb[elemVInd[0]] && DBCb[elemVInd[1]] && DBCb[elemVInd[2]]) return;
        Fabric_TF_Element<T>(Fabric_X(X, elemVInd[0]), Fabric_X(X, elemVInd[1]), Fabric_X(X, elemVInd[2]),
            Fabric_Bsqr<T, dim>(elemAttr, id), mu, lambda, 1, &ge[id], nullptr, d);
        ge[id] *= h * h * vol;
    });
    Elem.Each([&](int id, auto data) {
        auto &[elemVInd] = data;
        Fabric_Add_Gradient(nodeAttr, elemVInd, ge[id], T(1));
    });
}
template <class T, int dim>
void Fabric_Push_Hessian(std::vector<Eigen::Triplet<T>>& triplets, int start, const VECTOR<int, 3>& v,
    const Eigen::Matrix<T, 9, 9>& H)
{
    for (int i = 0; i < 9; ++i)
        for (int j = 0; j < 9; ++j)
            triplets[start + i * 9 + j] = Eigen::Triplet<T>(v[i / 3] * 3 + i % 3, v[j / 3] * 3 + j % 3, H(i, j));
}
template <class T, int dim>
void Compute_Fabric_Membrane_Hessian(MESH_ELEM<dim - 1>& Elem, T h, bool projectSPD, const std::vector<bool>& DBCb,
    MESH_NODE<T, dim>& X, MESH_ELEM_ATTR<T, dim - 1>& elemAttr, FIXED_COROTATED<T, dim - 1>& elasticityAttr,
    std::vector<Eigen::Triplet<T>>& triplets)
{
    std::vector<int> start(Elem.size, -1);
    int base = triplets.size(), count = 0;
    Elem.Each([&](int id, auto data) {
        auto &[elemVInd] = data;
        if (!(DBCb[elemVInd[0]] && DBCb[elemVInd[1]] && DBCb[elemVInd[2]])) start[id] = base + 81 * count++;
    });
    triplets.resize(base + 81 * count);
    Elem.Join(elasticityAttr).Par_Each([&](int id, auto data) {
        if (start[id] < 0) return;
        auto &[elemVInd, F_, vol, lambda, mu] = data;
        Eigen::Matrix<T, 9, 9> H;
        Fabric_TF_Element<T>(Fabric_X(X, elemVInd[0]), Fabric_X(X, elemVInd[1]), Fabric_X(X, elemVInd[2]),
            Fabric_Bsqr<T, dim>(elemAttr, id), mu, lambda, 2, nullptr, &H, T(Fabric_Settings().tfSmoothing));
        H *= h * h * vol;
        if (projectSPD) makePD(H);
        Fabric_Push_Hessian<T, dim>(triplets, start[id], elemVInd, H);
    });
}

// ---- damping (added beside the membrane when enabled, dynamic steps only)
template <class T, int dim>
void Compute_Fabric_Damping_Energy(MESH_ELEM<dim - 1>& Elem, T h, const std::vector<bool>& DBCb,
    MESH_NODE<T, dim>& X, MESH_ELEM_ATTR<T, dim - 1>& elemAttr, FIXED_COROTATED<T, dim - 1>& elasticityAttr,
    const VECTOR<T, 2>& s, const VECTOR<T, 2>& sHat, const VECTOR<T, 2>& kappa_s, T& E)
{
    if (!Fabric_Damping_Active()) return;
    Fabric_Prepare_Damping<T, dim>(Elem, elemAttr, elasticityAttr, s, sHat, kappa_s);
    std::vector<T> e(Elem.size, T(0));
    Elem.Join(elasticityAttr).Par_Each([&](int id, auto data) {
        auto &[elemVInd, F_, vol, lambda, mu] = data;
        if (DBCb[elemVInd[0]] && DBCb[elemVInd[1]] && DBCb[elemVInd[2]]) return;
        e[id] = Fabric_Damping_Terms<T>(Fabric_X(X, elemVInd[0]), Fabric_X(X, elemVInd[1]), Fabric_X(X, elemVInd[2]),
            Fabric_Bsqr<T, dim>(elemAttr, id), id, h, vol, 0, nullptr, nullptr);
    });
    for (const T v : e) E += v;
}
template <class T, int dim>
void Compute_Fabric_Damping_Gradient(MESH_ELEM<dim - 1>& Elem, T h, const std::vector<bool>& DBCb,
    MESH_NODE<T, dim>& X, MESH_NODE_ATTR<T, dim>& nodeAttr, MESH_ELEM_ATTR<T, dim - 1>& elemAttr,
    FIXED_COROTATED<T, dim - 1>& elasticityAttr, const VECTOR<T, 2>& s, const VECTOR<T, 2>& sHat, const VECTOR<T, 2>& kappa_s)
{
    if (!Fabric_Damping_Active()) return;
    Fabric_Prepare_Damping<T, dim>(Elem, elemAttr, elasticityAttr, s, sHat, kappa_s);
    std::vector<Eigen::Matrix<T, 9, 1>> ge(Elem.size, Eigen::Matrix<T, 9, 1>::Zero());
    Elem.Join(elasticityAttr).Par_Each([&](int id, auto data) {
        auto &[elemVInd, F_, vol, lambda, mu] = data;
        if (DBCb[elemVInd[0]] && DBCb[elemVInd[1]] && DBCb[elemVInd[2]]) return;
        Fabric_Damping_Terms<T>(Fabric_X(X, elemVInd[0]), Fabric_X(X, elemVInd[1]), Fabric_X(X, elemVInd[2]),
            Fabric_Bsqr<T, dim>(elemAttr, id), id, h, vol, 1, &ge[id], nullptr);
    });
    Elem.Each([&](int id, auto data) {
        auto &[elemVInd] = data;
        Fabric_Add_Gradient(nodeAttr, elemVInd, ge[id], T(1));
    });
}
template <class T, int dim>
void Compute_Fabric_Damping_Hessian(MESH_ELEM<dim - 1>& Elem, T h, bool projectSPD, const std::vector<bool>& DBCb,
    MESH_NODE<T, dim>& X, MESH_ELEM_ATTR<T, dim - 1>& elemAttr, FIXED_COROTATED<T, dim - 1>& elasticityAttr,
    const VECTOR<T, 2>& s, const VECTOR<T, 2>& sHat, const VECTOR<T, 2>& kappa_s, std::vector<Eigen::Triplet<T>>& triplets)
{
    if (!Fabric_Damping_Active()) return;
    Fabric_Prepare_Damping<T, dim>(Elem, elemAttr, elasticityAttr, s, sHat, kappa_s);
    std::vector<int> start(Elem.size, -1);
    int base = triplets.size(), count = 0;
    Elem.Each([&](int id, auto data) {
        auto &[elemVInd] = data;
        if (!(DBCb[elemVInd[0]] && DBCb[elemVInd[1]] && DBCb[elemVInd[2]])) start[id] = base + 81 * count++;
    });
    triplets.resize(base + 81 * count);
    Elem.Join(elasticityAttr).Par_Each([&](int id, auto data) {
        if (start[id] < 0) return;
        auto &[elemVInd, F_, vol, lambda, mu] = data;
        Eigen::Matrix<T, 9, 9> H;
        Fabric_Damping_Terms<T>(Fabric_X(X, elemVInd[0]), Fabric_X(X, elemVInd[1]), Fabric_X(X, elemVInd[2]),
            Fabric_Bsqr<T, dim>(elemAttr, id), id, h, vol, 2, nullptr, &H);
        if (projectSPD) makePD(H);
        Fabric_Push_Hessian<T, dim>(triplets, start[id], elemVInd, H);
    });
}

} // namespace JGSL
#endif
