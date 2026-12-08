#pragma once
// Project addition (CS184Final air-chain coupling): implicit isothermal gas bands
// and per-vertex normal air terms (added mass, drag); see the second section.
//
// Each band k contributes an energy to the incremental potential
//     E_k(x) = p_atm * Vt - mRT * ln(Vt),   Vt = V0 + sum_j n_j . (x_j - x0_j)
// where n_j are the band's pressure-load quadrature vectors at the start of the
// step (sum of (b-a)x(c-a)/6 over the band's fabric triangles touching j),
// V0 the band volume at the start of the step and mRT = m_k R T with the band's
// air mass held fixed during the structural step.
//   gradient  dE/dx_j = (p_atm - mRT/Vt) n_j = -p_gauge(Vt) n_j   (the pressure load)
//   Hessian   mRT/Vt^2 n_i n_j^T                                  (rank one, PSD)
//
// Low-rank solve (default): instead of adding each band's dense block to the
// sparse matrix, the Hessian step stores u_k = sqrt(w mRT/Vt^2) n_k (Dirichlet
// rows zero) and Solve_Direct_Gas solves (K + U U^T) x = b with the
// Sherman-Morrison-Woodbury identity: factor only the sparse K, solve K [z Y] =
// [b U], then x = z - Y (I + U^T Y)^-1 U^T z. Same Newton direction up to
// round-off, without ~(band size)^2 matrix entries per band.
// So the stiff gas-volume response is implicit; only the load directions lag.
// With no bands registered every function is a no-op.
//
// Wall suction (Add_Gas_Suction_Ring, optional): air accelerating through a
// narrowing has a lower static pressure at the wall than the band pressure the
// fabric otherwise feels (Bernoulli). Each registered ring r (a mesh ring in a
// throat window, its vertices in loop order) carries
//     A_r(x) = sign * t . (1/2 sum_i p_i x p_i+1)   (open area along the flow t)
//     s_r(A) = K(A) (1/A^2 - 1/A_ref^2) for A < A_ref, else 0   (suction, Pa)
//     K(A)   = K0 L(A_t) / L(min(A, A_t)),  K0 = Q^2 / (2 rho)
// with Q the chain's flow through its throat of open area A_t (the area the
// air step used) and L the chain's throat loss coefficient (Weisbach
// contraction plus friction). A ring wider than the throat sees the throat's
// flow; a ring that closes below A_t becomes the controlling throat and its
// flow follows the throat law at the held pressure drop. The suction is so
// bounded by about max(throat dynamic pressure, Cc^2 x the drop across it).
// (Referencing K to each ring's own area instead let a ring folded nearly shut
// inside a still-open throat see Q^2/(2 rho A^2) with A -> 0: ~10^6 Pa.) The suction acts on the ring's tributary wall (length ell):
//     E_r(A) = -ell * integral_A^A_ref s_r(a) da,   dE/dA = ell s_r(A)
// so the load is -ell s_r dA/dx (an inward pull). Hessian: none (its terms
// are negative or indefinite; IPC keeps only PSD parts); the line search sees
// the energy. A is clamped below at 1e-3 A_ref with a linear extension.
//
// Network coupling (Set_Gas_Network, optional): instead of sealing each band's
// air for the step, the bands share the linear response of the air network over
// the step, p(dV) = g + S dV, from the Python air model (g: gauge pressures after
// the air step with the walls held, S = dp/dV_end). With C = -sym(S) (PSD):
//     E(x) = -g . dV + 1/2 dV^T C dV,   dV_k = Vt_k - V0_k
//   gradient  sum_k (-g_k + (C dV)_k) n_k = -p(dV)_k n_k          (the pressure load)
//   Hessian   sum_kl C_kl n_k n_l^T = sum_j u_j u_j^T, u_j = sum_k L_kj n_k, C = L L^T
// The u_j go through the same Woodbury solve (low-rank solve required).
//
// Exact band volumes (Set_Gas_Band_Surface, optional per band): the band's
// closed surface (its fabric triangles plus planar fans over its end rings,
// fan centres = ring vertex means; the same surface the Python air model
// measures) replaces the linearized volume, Vt = V0 + Vs(x) - Vs(x0), and its
// exact gradient dVs/dx(x) replaces the frozen n in the gradient and in the
// low-rank Hessian columns (Gauss-Newton: the p * d2V/dx2 term is dropped, as
// with frozen directions). With frozen n the fabric's volume change differed
// from the measured one by a few percent where a band folds, and in a band
// whose air is cut off (stiffness ~ p_atm / V) that alone is a kPa error.

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <string>
#include <cmath>
#include <stdexcept>
#include <vector>
#include <Eigen/Sparse>
#include <Eigen/Dense>
#include <Math/VECTOR.h>
#include <Math/DIRECT_SOLVER.h>

namespace JGSL {

struct GAS_BAND {
    std::vector<int> vert;
    std::vector<double> n;   // 3 per vertex
    std::vector<double> x0;  // 3 per vertex
    double V0 = 0, mRT = 0, patm = 0;
    // Exact closed surface (empty = linearized volume). Points: local vertex ids
    // 0..nv-1, then ring centres nv.. (centre r = mean of ring_vert[ring_start[r]..ring_start[r+1])).
    std::vector<int> tri;         // 3 point ids per triangle, outward winding
    std::vector<int> ring_start;  // offsets into ring_vert, rings + 1 entries
    std::vector<int> ring_vert;   // local vertex ids
    double Vs0 = 0;               // surface volume at x0
    double origin[3] = {0, 0, 0}; // fixed origin (x0 mean) for round-off
};

inline std::vector<GAS_BAND>& Gas_Bands() {
    static std::vector<GAS_BAND> bands;
    return bands;
}

struct GAS_NETWORK {
    bool active = false;
    std::vector<double> g;  // gauge pressure per band at dV = 0
    std::vector<double> C;  // row-major band x band, symmetric PSD
    std::vector<double> L;  // row-major band x rank, C = L L^T
    int rank = 0;
    // Trapped-air part (optional): w_k (-ln V_k + V_k / V0_k), w_k = s_k m_k R T.
    // For a band cut off from its neighbours (a pocket between two pinches) the
    // air response is the nonlinear gas law, not its tangent: a linear p(dV)
    // let the fabric crush such pockets far further than the trapped air allows.
    std::vector<double> trapped;
};

inline GAS_NETWORK& Gas_Network() {
    static GAS_NETWORK network;
    return network;
}

struct GAS_SUCTION_RING {
    std::vector<int> vert;
    double t[3] = {0, 0, 1};
    double sign = 1, Aref = 0, ell = 0, K0 = 0, L0 = 1, Cd = 0.8, T = 1, fricT = 0, Aflow = 1;
};

inline std::vector<GAS_SUCTION_RING>& Gas_Suction_Rings() {
    static std::vector<GAS_SUCTION_RING> rings;
    return rings;
}

inline double Gas_Suction_Loss(const GAS_SUCTION_RING& r, double a)
{
    const double sigma = std::min(1.0, a / r.T);
    const double cc = r.Cd + (1 - r.Cd) * sigma * sigma * sigma;
    const double j = std::max(1.0 / (cc * a) - 1.0 / r.T, 0.0);
    return std::max(j * j + r.fricT, 1e-9 / (r.T * r.T));
}

inline double Gas_Suction_Pressure(const GAS_SUCTION_RING& r, double a)
{
    if (a >= r.Aref) return 0.0;
    const double K = r.K0 * r.L0 / Gas_Suction_Loss(r, std::min(a, r.Aflow));
    return K * (1.0 / (a * a) - 1.0 / (r.Aref * r.Aref));
}

// Energy (J) and dE/dA of one ring at open area A. The integral is split at
// A_t, where K(A) switches (a kink in s): Simpson below A_t, where s is smooth,
// and the closed form K0 [(1/a - 1/A_ref) - (A_ref - a)/A_ref^2] above it, so
// the quadrature's derivative matches dE/dA = ell s (FD check ~1e-5).
inline void Gas_Suction_Energy(const GAS_SUCTION_RING& r, double A, double& E, double& dEdA)
{
    const double Amin = 1e-3 * r.Aref;
    const double a = std::max(A, Amin);
    if (a >= r.Aref) { E = 0; dEdA = 0; return; }
    const double lo = std::min(r.Aflow, r.Aref);
    double I = 0;
    if (a < lo) {
        const int n = 128;
        const double h = (lo - a) / n;
        double sum = 0;
        for (int i = 0; i <= n; ++i) {
            const double w = (i == 0 || i == n) ? 1.0 : (i % 2 ? 4.0 : 2.0);
            sum += w * Gas_Suction_Pressure(r, a + i * h);
        }
        I += sum * h / 3.0;
    }
    const double b0 = std::max(a, lo);
    if (b0 < r.Aref) I += r.K0 * ((1.0 / b0 - 1.0 / r.Aref) - (r.Aref - b0) / (r.Aref * r.Aref));
    E = -r.ell * I;
    dEdA = r.ell * Gas_Suction_Pressure(r, a);
    if (A < Amin) E += dEdA * (A - Amin);
}

// params: tx ty tz sign Aref ell K0 A_t Cd T friction (A_t: the throat area the chain's flow
// went through; friction = f s / D_h, as the chain's throat law)
inline void Add_Gas_Suction_Ring(const std::vector<int>& vert, const std::vector<double>& params)
{
    if (vert.size() < 3 || params.size() != 11) throw std::invalid_argument("Add_Gas_Suction_Ring: bad sizes");
    for (double v : params) if (!std::isfinite(v)) throw std::invalid_argument("Add_Gas_Suction_Ring: non-finite parameter");
    for (int v : vert) if (v < 0) throw std::invalid_argument("Add_Gas_Suction_Ring: negative vertex");
    GAS_SUCTION_RING r;
    r.vert = vert;
    for (int d = 0; d < 3; ++d) r.t[d] = params[d];
    r.sign = params[3] >= 0 ? 1.0 : -1.0;
    r.Aref = params[4]; r.ell = params[5]; r.K0 = params[6];
    const double At = params[7];
    r.Cd = params[8]; r.T = params[9]; r.fricT = params[10] / (params[9] * params[9]);  // friction term / T^2
    if (!(r.Aref > 0 && r.ell >= 0 && r.K0 >= 0 && At > 0 && r.T > 0 && r.fricT >= 0 && r.Cd > 0 && r.Cd <= 1)) {
        throw std::invalid_argument("Add_Gas_Suction_Ring: parameter out of range");
    }
    r.Aflow = std::max(At, 1e-3 * r.Aref);
    r.L0 = Gas_Suction_Loss(r, r.Aflow);
    Gas_Suction_Rings().push_back(r);
}

inline int Gas_Suction_Count() { return int(Gas_Suction_Rings().size()); }

// Open area of a ring and its gradient (3 per ring vertex) at X.
template <class T, int dim>
double Gas_Suction_Area(const GAS_SUCTION_RING& r, MESH_NODE<T, dim>& X, std::vector<double>* grad)
{
    const size_t n = r.vert.size();
    std::vector<double> p(3 * n);
    for (size_t i = 0; i < n; ++i) {
        const VECTOR<T, dim>& x = std::get<0>(X.Get_Unchecked(r.vert[i]));
        for (int d = 0; d < 3; ++d) p[3 * i + d] = d < dim ? double(x[d]) : 0.0;
    }
    auto cross = [](const double* a, const double* b, double* c) {
        c[0] = a[1] * b[2] - a[2] * b[1]; c[1] = a[2] * b[0] - a[0] * b[2]; c[2] = a[0] * b[1] - a[1] * b[0];
    };
    double A = 0;
    for (size_t i = 0; i < n; ++i) {
        double c[3];
        cross(&p[3 * i], &p[3 * ((i + 1) % n)], c);
        A += 0.5 * (c[0] * r.t[0] + c[1] * r.t[1] + c[2] * r.t[2]);
    }
    A *= r.sign;
    if (grad) {
        grad->assign(3 * n, 0.0);
        for (size_t i = 0; i < n; ++i) {
            const double* a = &p[3 * ((i + 1) % n)];
            const double* b = &p[3 * ((i + n - 1) % n)];
            const double d[3] = {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
            double c[3];
            cross(d, r.t, c);  // dA/dp_i = 1/2 (p_i+1 - p_i-1) x t
            for (int k = 0; k < 3; ++k) (*grad)[3 * i + k] = 0.5 * r.sign * c[k];
        }
    }
    return A;
}

template <class T, int dim>
double Compute_Gas_Suction_Energy(MESH_NODE<T, dim>& X)
{
    double E = 0;
    for (const auto& r : Gas_Suction_Rings()) {
        double e, g;
        Gas_Suction_Energy(r, Gas_Suction_Area(r, X, nullptr), e, g);
        E += e;
    }
    return E;
}

// Adds w * dE/dx to the gradient (skipping Dirichlet vertices when DBCb is given).
template <class T, int dim>
void Add_Gas_Suction_Gradient(MESH_NODE<T, dim>& X, const std::vector<bool>* DBCb, double w,
    const std::function<void(int, int, double)>& add)
{
    std::vector<double> grad;
    for (const auto& r : Gas_Suction_Rings()) {
        const double A = Gas_Suction_Area(r, X, &grad);
        double e, dEdA;
        Gas_Suction_Energy(r, A, e, dEdA);
        if (dEdA == 0) continue;
        for (size_t i = 0; i < r.vert.size(); ++i) {
            if (DBCb && (*DBCb)[r.vert[i]]) continue;
            for (int d = 0; d < dim && d < 3; ++d) add(r.vert[i], d, w * dEdA * grad[3 * i + d]);
        }
    }
}

inline void Clear_Gas_Bands() { Gas_Bands().clear(); Gas_Network() = GAS_NETWORK(); Gas_Suction_Rings().clear(); }

// Step control (tube.py): snapshot and restore of the shell state a native step
// changes (positions; per-node x0, v, g, m), so a step whose coupling check
// fails can be redone in halves. The barrier stiffnesses are restored in Python.
struct GAS_MECHANICS_SNAPSHOT {
    std::vector<double> x, attr;
    size_t n = 0;
};
inline GAS_MECHANICS_SNAPSHOT& Gas_Mechanics_Snapshot() {
    static GAS_MECHANICS_SNAPSHOT s;
    return s;
}
inline void Save_Mechanics_State(MESH_NODE<double, 3>& X, MESH_NODE_ATTR<double, 3>& nodeAttr)
{
    auto& s = Gas_Mechanics_Snapshot();
    s.n = X.size;
    s.x.assign(3 * s.n, 0.0);
    s.attr.assign(10 * s.n, 0.0);
    for (size_t i = 0; i < s.n; ++i) {
        const VECTOR<double, 3>& x = std::get<0>(X.Get_Unchecked(i));
        for (int d = 0; d < 3; ++d) s.x[3 * i + d] = x[d];
        auto attr = nodeAttr.Get_Unchecked(i);
        for (int d = 0; d < 3; ++d) {
            s.attr[10 * i + d] = std::get<0>(attr)[d];
            s.attr[10 * i + 3 + d] = std::get<1>(attr)[d];
            s.attr[10 * i + 6 + d] = std::get<2>(attr)[d];
        }
        s.attr[10 * i + 9] = std::get<3>(attr);
    }
}
inline void Restore_Mechanics_State(MESH_NODE<double, 3>& X, MESH_NODE_ATTR<double, 3>& nodeAttr)
{
    auto& s = Gas_Mechanics_Snapshot();
    if (s.n == 0 || s.n != size_t(X.size) || s.n != size_t(nodeAttr.size)) {
        throw std::runtime_error("Restore_Mechanics_State: no matching snapshot");
    }
    for (size_t i = 0; i < s.n; ++i) {
        VECTOR<double, 3>& x = std::get<0>(X.Get_Unchecked(i));
        for (int d = 0; d < 3; ++d) x[d] = s.x[3 * i + d];
        auto attr = nodeAttr.Get_Unchecked(i);
        for (int d = 0; d < 3; ++d) {
            std::get<0>(attr)[d] = s.attr[10 * i + d];
            std::get<1>(attr)[d] = s.attr[10 * i + 3 + d];
            std::get<2>(attr)[d] = s.attr[10 * i + 6 + d];
        }
        std::get<3>(attr) = s.attr[10 * i + 9];
    }
}

inline bool Gas_Network_Active() { return Gas_Network().active; }

// Call after every band of the step has been added.
inline void Set_Gas_Network(const std::vector<double>& g, const std::vector<double>& C)
{
    const size_t nb = Gas_Bands().size();
    if (nb == 0 || g.size() != nb || C.size() != nb * nb) {
        throw std::invalid_argument("Gas network sizes do not match the registered bands");
    }
    for (double v : g) if (!std::isfinite(v)) throw std::invalid_argument("Invalid gas network pressure");
    Eigen::MatrixXd M(nb, nb);
    for (size_t i = 0; i < nb; ++i) {
        for (size_t j = 0; j < nb; ++j) {
            const double v = C[i * nb + j];
            if (!std::isfinite(v)) throw std::invalid_argument("Invalid gas network stiffness");
            M(i, j) = v;
        }
    }
    M = 0.5 * (M + M.transpose());
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig(M);
    if (eig.info() != Eigen::Success) throw std::runtime_error("Gas network eigen decomposition failed");
    const Eigen::VectorXd& lambda = eig.eigenvalues();
    const double top = std::max(lambda.maxCoeff(), 0.0);
    GAS_NETWORK network;
    network.active = true;
    network.g = g;
    network.C.resize(nb * nb);
    std::vector<int> keep;
    for (int j = 0; j < int(nb); ++j) if (lambda[j] > 1e-12 * top) keep.push_back(j);
    network.rank = int(keep.size());
    network.L.assign(nb * keep.size(), 0.0);
    Eigen::MatrixXd P = Eigen::MatrixXd::Zero(nb, nb);
    for (size_t c = 0; c < keep.size(); ++c) {
        const int j = keep[c];
        const double s = std::sqrt(lambda[j]);
        for (size_t i = 0; i < nb; ++i) network.L[i * keep.size() + c] = s * eig.eigenvectors()(i, j);
        P += lambda[j] * eig.eigenvectors().col(j) * eig.eigenvectors().col(j).transpose();
    }
    // Store the PSD projection actually used, so energy, gradient and Hessian agree.
    for (size_t i = 0; i < nb; ++i) for (size_t j = 0; j < nb; ++j) network.C[i * nb + j] = P(i, j);
    Gas_Network() = network;
}

// Optional, after Set_Gas_Network: nonlinear trapped-air weights per band (Pa m^3, >= 0).
inline void Set_Gas_Network_Trapped(const std::vector<double>& w)
{
    GAS_NETWORK& net = Gas_Network();
    if (!net.active || w.size() != Gas_Bands().size()) {
        throw std::invalid_argument("Set_Gas_Network_Trapped needs an active network and one weight per band");
    }
    for (double v : w) if (!(std::isfinite(v) && v >= 0)) throw std::invalid_argument("Invalid trapped-air weight");
    net.trapped = w;
}

inline int Gas_Band_Count() { return int(Gas_Bands().size()); }

inline void Add_Gas_Band(const std::vector<int>& vert, const std::vector<double>& n,
    const std::vector<double>& x0, double V0, double mRT, double patm)
{
    if (vert.empty() || n.size() != 3 * vert.size() || x0.size() != 3 * vert.size() ||
        !std::isfinite(V0) || !(V0 > 0) || !std::isfinite(mRT) || !(mRT > 0) ||
        !std::isfinite(patm) || patm < 0) {
        throw std::invalid_argument("Invalid gas band");
    }
    for (int v : vert) {
        if (v < 0) throw std::invalid_argument("Negative gas band vertex");
    }
    Gas_Bands().push_back(GAS_BAND{vert, n, x0, V0, mRT, patm});
}

// Closed-surface volume of a band from local vertex positions (3 per vertex),
// and optionally its gradient (3 per vertex).
inline double Gas_Surface_Volume(const GAS_BAND& band, const std::vector<double>& pos, std::vector<double>* grad)
{
    const size_t nv = band.vert.size();
    const size_t nr = band.ring_start.empty() ? 0 : band.ring_start.size() - 1;
    std::vector<double> pts(3 * (nv + nr));
    for (size_t i = 0; i < nv; ++i) for (int d = 0; d < 3; ++d) pts[3 * i + d] = pos[3 * i + d] - band.origin[d];
    for (size_t r = 0; r < nr; ++r) {
        const int a = band.ring_start[r], b = band.ring_start[r + 1];
        for (int d = 0; d < 3; ++d) {
            double s = 0;
            for (int j = a; j < b; ++j) s += pts[3 * band.ring_vert[j] + d];
            pts[3 * (nv + r) + d] = s / double(b - a);
        }
    }
    std::vector<double> gp;
    if (grad) gp.assign(pts.size(), 0.0);
    double V = 0;
    for (size_t t = 0; t + 2 < band.tri.size(); t += 3) {
        const double* a = &pts[3 * band.tri[t]];
        const double* b = &pts[3 * band.tri[t + 1]];
        const double* c = &pts[3 * band.tri[t + 2]];
        const double bc[3] = {b[1] * c[2] - b[2] * c[1], b[2] * c[0] - b[0] * c[2], b[0] * c[1] - b[1] * c[0]};
        V += (a[0] * bc[0] + a[1] * bc[1] + a[2] * bc[2]) / 6.0;
        if (grad) {
            const double ca[3] = {c[1] * a[2] - c[2] * a[1], c[2] * a[0] - c[0] * a[2], c[0] * a[1] - c[1] * a[0]};
            const double ab[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
            for (int d = 0; d < 3; ++d) {
                gp[3 * band.tri[t] + d] += bc[d] / 6.0;
                gp[3 * band.tri[t + 1] + d] += ca[d] / 6.0;
                gp[3 * band.tri[t + 2] + d] += ab[d] / 6.0;
            }
        }
    }
    if (grad) {
        grad->assign(3 * nv, 0.0);
        for (size_t i = 0; i < nv; ++i) for (int d = 0; d < 3; ++d) (*grad)[3 * i + d] = gp[3 * i + d];
        for (size_t r = 0; r < nr; ++r) {
            const int a = band.ring_start[r], b = band.ring_start[r + 1];
            for (int j = a; j < b; ++j)
                for (int d = 0; d < 3; ++d) (*grad)[3 * band.ring_vert[j] + d] += gp[3 * (nv + r) + d] / double(b - a);
        }
    }
    return V;
}

template <class T, int dim>
std::vector<double> Gas_Band_Positions(const GAS_BAND& band, MESH_NODE<T, dim>& X)
{
    std::vector<double> pos(3 * band.vert.size(), 0.0);
    for (size_t i = 0; i < band.vert.size(); ++i) {
        const VECTOR<T, dim>& x = std::get<0>(X.Get_Unchecked(band.vert[i]));
        for (int d = 0; d < dim && d < 3; ++d) pos[3 * i + d] = double(x[d]);
    }
    return pos;
}

// Optional, after Add_Gas_Band(k): the band's exact closed surface (see top).
inline void Set_Gas_Band_Surface(int k, const std::vector<int>& tri, const std::vector<int>& ring_start,
    const std::vector<int>& ring_vert)
{
    auto& bands = Gas_Bands();
    if (k < 0 || k >= int(bands.size()) || tri.empty() || tri.size() % 3 != 0) {
        throw std::invalid_argument("Set_Gas_Band_Surface: bad band or triangle list");
    }
    GAS_BAND& band = bands[k];
    const int nv = int(band.vert.size());
    const int nr = ring_start.empty() ? 0 : int(ring_start.size()) - 1;
    if (nr > 0 && (ring_start.front() != 0 || ring_start.back() != int(ring_vert.size()))) {
        throw std::invalid_argument("Set_Gas_Band_Surface: bad ring offsets");
    }
    for (int r = 0; r < nr; ++r) if (ring_start[r + 1] <= ring_start[r]) throw std::invalid_argument("Set_Gas_Band_Surface: empty ring");
    for (int v : ring_vert) if (v < 0 || v >= nv) throw std::invalid_argument("Set_Gas_Band_Surface: ring vertex out of range");
    for (int p : tri) if (p < 0 || p >= nv + nr) throw std::invalid_argument("Set_Gas_Band_Surface: triangle point out of range");
    band.tri = tri;
    band.ring_start = ring_start;
    band.ring_vert = ring_vert;
    for (int d = 0; d < 3; ++d) {
        double s = 0;
        for (int i = 0; i < nv; ++i) s += band.x0[3 * i + d];
        band.origin[d] = s / double(nv);
    }
    band.Vs0 = Gas_Surface_Volume(band, band.x0, nullptr);
}

// Volume-change direction of a band at X: exact surface gradient, or the frozen n.
template <class T, int dim>
const std::vector<double>& Gas_Band_Direction(const GAS_BAND& band, MESH_NODE<T, dim>& X, std::vector<double>& work)
{
    if (band.tri.empty()) return band.n;
    Gas_Surface_Volume(band, Gas_Band_Positions(band, X), &work);
    return work;
}

template <class T, int dim>
T Gas_Band_Volume(const GAS_BAND& band, MESH_NODE<T, dim>& X)
{
    if (!band.tri.empty()) {
        return T(band.V0 + Gas_Surface_Volume(band, Gas_Band_Positions(band, X), nullptr) - band.Vs0);
    }
    T V = band.V0;
    for (size_t i = 0; i < band.vert.size(); ++i) {
        const VECTOR<T, dim>& x = std::get<0>(X.Get_Unchecked(band.vert[i]));
        for (int d = 0; d < dim && d < 3; ++d) {
            V += band.n[3 * i + d] * (x[d] - band.x0[3 * i + d]);
        }
    }
    return V;
}

template <class T, int dim>
std::vector<double> Gas_Network_Delta(MESH_NODE<T, dim>& X)
{
    const auto& bands = Gas_Bands();
    std::vector<double> dV(bands.size());
    for (size_t k = 0; k < bands.size(); ++k) dV[k] = double(Gas_Band_Volume(bands[k], X)) - bands[k].V0;
    return dV;
}

// Network load coefficient per band: -p(dV)_k = -g_k + (C dV)_k.
inline std::vector<double> Gas_Network_Coefficients(const std::vector<double>& dV)
{
    const GAS_NETWORK& net = Gas_Network();
    const size_t nb = dV.size();
    std::vector<double> c(nb);
    for (size_t i = 0; i < nb; ++i) {
        double s = -net.g[i];
        for (size_t j = 0; j < nb; ++j) s += net.C[i * nb + j] * dV[j];
        if (!net.trapped.empty() && net.trapped[i] > 0) {
            const double V0 = Gas_Bands()[i].V0;
            const double V = std::max(V0 + dV[i], 1e-6 * V0);
            s += net.trapped[i] * (-1.0 / V + 1.0 / V0);
        }
        c[i] = s;
    }
    return c;
}

// Returns false when a band volume is no longer positive, so the line search backtracks.
template <class T, int dim>
bool Compute_Gas_Energy(MESH_NODE<T, dim>& X, T w, T& E)
{
    if constexpr (dim != 3) {
        return true;
    }
    if (!Gas_Suction_Rings().empty()) E += w * T(Compute_Gas_Suction_Energy(X));
    if (Gas_Network().active) {
        const std::vector<double> dV = Gas_Network_Delta(X);
        const GAS_NETWORK& net = Gas_Network();
        const size_t nb = dV.size();
        double e = 0;
        for (size_t i = 0; i < nb; ++i) {
            double Cd = 0;
            for (size_t j = 0; j < nb; ++j) Cd += net.C[i * nb + j] * dV[j];
            e += -net.g[i] * dV[i] + 0.5 * dV[i] * Cd;
        }
        if (!net.trapped.empty()) {
            const auto& bands = Gas_Bands();
            for (size_t i = 0; i < nb; ++i) {
                if (net.trapped[i] <= 0) continue;
                const double V = bands[i].V0 + dV[i];
                if (!(V > 1e-6 * bands[i].V0)) return false;
                e += net.trapped[i] * (-std::log(V / bands[i].V0) + dV[i] / bands[i].V0);
            }
        }
        E += w * T(e);
        return true;
    }
    for (const auto& band : Gas_Bands()) {
        const T V = Gas_Band_Volume(band, X);
        if (!(V > 1e-6 * band.V0)) {
            return false;
        }
        E += w * (band.patm * V - band.mRT * std::log(V));
    }
    return true;
}

template <class T, int dim>
void Compute_Gas_Gradient(MESH_NODE<T, dim>& X, const std::vector<bool>& DBCb, T w,
    MESH_NODE_ATTR<T, dim>& nodeAttr)
{
    if constexpr (dim != 3) {
        return;
    }
    const bool network = Gas_Network().active;
    if (!Gas_Suction_Rings().empty()) {
        Add_Gas_Suction_Gradient(X, &DBCb, double(w), [&](int v, int d, double value) {
            std::get<FIELDS<MESH_NODE_ATTR<T, dim>>::g>(nodeAttr.Get_Unchecked(v))[d] += T(value);
        });
    }
    const std::vector<double> netCoef = network ? Gas_Network_Coefficients(Gas_Network_Delta(X)) : std::vector<double>();
    for (size_t k = 0; k < Gas_Bands().size(); ++k) {
        const auto& band = Gas_Bands()[k];
        T coef;
        if (network) {
            coef = w * T(netCoef[k]);
        } else {
            const T V = Gas_Band_Volume(band, X);
            if (!(V > 0)) continue;
            coef = w * (band.patm - band.mRT / V);
        }
        std::vector<double> work;
        const std::vector<double>& dir = Gas_Band_Direction(band, X, work);
        for (size_t i = 0; i < band.vert.size(); ++i) {
            const int v = band.vert[i];
            if (DBCb[v]) continue;
            VECTOR<T, dim>& g = std::get<FIELDS<MESH_NODE_ATTR<T, dim>>::g>(nodeAttr.Get_Unchecked(v));
            for (int d = 0; d < dim; ++d) {
                g[d] += coef * dir[3 * i + d];
            }
        }
    }
}

struct GAS_LOW_RANK {
    bool enabled = true;
    std::vector<double> U;  // column-major, rows x cols
    int rows = 0, cols = 0;
};

inline GAS_LOW_RANK& Gas_Low_Rank() {
    static GAS_LOW_RANK state;
    return state;
}

inline void Set_Gas_Low_Rank(bool enabled) {
    Gas_Low_Rank().enabled = enabled;
    Gas_Low_Rank().U.clear();
    Gas_Low_Rank().cols = 0;
}

inline bool Gas_Low_Rank_Enabled() { return Gas_Low_Rank().enabled; }

template <class T, int dim>
void Compute_Gas_Hessian(MESH_NODE<T, dim>& X, const std::vector<bool>& DBCb, T w,
    std::vector<Eigen::Triplet<T>>& triplets)
{
    GAS_LOW_RANK& lowRank = Gas_Low_Rank();
    lowRank.U.clear();
    lowRank.cols = 0;
    lowRank.rows = X.size * dim;
    if constexpr (dim != 3) {
        return;
    }
    if (Gas_Network().active) {
        if (!lowRank.enabled) {
            throw std::runtime_error("Network gas coupling needs the low-rank gas solve");
        }
        const GAS_NETWORK& net = Gas_Network();
        const auto& bands = Gas_Bands();
        const double sw = std::sqrt(double(w));
        std::vector<std::vector<double>> dirs(bands.size());
        std::vector<const std::vector<double>*> dir(bands.size());
        for (size_t k = 0; k < bands.size(); ++k) dir[k] = &Gas_Band_Direction(bands[k], X, dirs[k]);
        // Trapped-air columns: sqrt(w * w_k) / V_k n_k at the current iterate.
        std::vector<std::pair<size_t, double>> trappedCols;
        for (size_t k = 0; k < net.trapped.size(); ++k) {
            if (net.trapped[k] <= 0) continue;
            const double V = std::max(double(Gas_Band_Volume(bands[k], X)), 1e-6 * bands[k].V0);
            trappedCols.emplace_back(k, std::sqrt(double(w) * net.trapped[k]) / V);
        }
        lowRank.cols = net.rank + int(trappedCols.size());
        lowRank.U.assign(size_t(lowRank.rows) * lowRank.cols, 0.0);
        for (size_t c = 0; c < trappedCols.size(); ++c) {
            const auto& band = bands[trappedCols[c].first];
            double* col = lowRank.U.data() + size_t(net.rank + c) * lowRank.rows;
            for (size_t i = 0; i < band.vert.size(); ++i) {
                const int v = band.vert[i];
                if (DBCb[v]) continue;
                for (int a = 0; a < dim; ++a) col[size_t(v) * dim + a] += trappedCols[c].second * (*dir[trappedCols[c].first])[3 * i + a];
            }
        }
        for (size_t k = 0; k < bands.size(); ++k) {
            const auto& band = bands[k];
            for (int c = 0; c < net.rank; ++c) {
                const double coef = sw * net.L[k * net.rank + c];
                if (coef == 0) continue;
                double* col = lowRank.U.data() + size_t(c) * lowRank.rows;
                for (size_t i = 0; i < band.vert.size(); ++i) {
                    const int v = band.vert[i];
                    if (DBCb[v]) continue;
                    for (int a = 0; a < dim; ++a) col[size_t(v) * dim + a] += coef * (*dir[k])[3 * i + a];
                }
            }
        }
        return;
    }
    if (lowRank.enabled) {
        for (const auto& band : Gas_Bands()) {
            const T V = Gas_Band_Volume(band, X);
            if (!(V > 0)) continue;
            const double scale = std::sqrt(double(w * band.mRT / (V * V)));
            std::vector<double> work;
            const std::vector<double>& dir = Gas_Band_Direction(band, X, work);
            const size_t start = lowRank.U.size();
            lowRank.U.resize(start + size_t(lowRank.rows), 0.0);
            for (size_t i = 0; i < band.vert.size(); ++i) {
                const int v = band.vert[i];
                if (DBCb[v]) continue;
                for (int a = 0; a < dim; ++a) {
                    lowRank.U[start + size_t(v) * dim + a] += scale * dir[3 * i + a];
                }
            }
            ++lowRank.cols;
        }
        return;
    }
    for (const auto& band : Gas_Bands()) {
        const T V = Gas_Band_Volume(band, X);
        if (!(V > 0)) continue;
        const T coef = w * band.mRT / (V * V);
        std::vector<double> work;
        const std::vector<double>& dir = Gas_Band_Direction(band, X, work);
        std::vector<int> active;
        active.reserve(band.vert.size());
        for (size_t i = 0; i < band.vert.size(); ++i) {
            if (!DBCb[band.vert[i]]) active.push_back(int(i));
        }
        const size_t start = triplets.size();
        triplets.resize(start + active.size() * active.size() * dim * dim);
        size_t t = start;
        for (int i : active) {
            for (int j : active) {
                for (int a = 0; a < dim; ++a) {
                    for (int b = 0; b < dim; ++b) {
                        triplets[t++] = Eigen::Triplet<T>(band.vert[i] * dim + a, band.vert[j] * dim + b,
                            coef * dir[3 * i + a] * dir[3 * j + b]);
                    }
                }
            }
        }
    }
}

// Wall-clock split of the gas solves (CIPC_GAS_TIMING=1 prints one line per solve).
struct GAS_SOLVE_TIMING {
    double analyze = 0, factor = 0, solve = 0, small = 0;
    long calls = 0, reused = 0;
};

inline GAS_SOLVE_TIMING& Gas_Solve_Timing() {
    static GAS_SOLVE_TIMING timing;
    return timing;
}

inline std::vector<double> Gas_Solve_Timing_Values() {
    const GAS_SOLVE_TIMING& t = Gas_Solve_Timing();
    return {t.analyze, t.factor, t.solve, t.small, double(t.calls), double(t.reused)};
}

inline void Reset_Gas_Solve_Timing() { Gas_Solve_Timing() = GAS_SOLVE_TIMING(); }

inline double Gas_Now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

#ifdef CHOLMOD_DIRECT_SOLVER
// CHOLMOD symbolic analysis (fill-reducing ordering) kept between solves and
// reused while the matrix sparsity pattern is unchanged (it changes only when
// the contact set does). CIPC_REUSE_ANALYSIS=0 disables the reuse.
struct GAS_CHOLMOD_CACHE {
    bool started = false;
    cholmod_common cm;
    cholmod_factor* L = nullptr;
    std::vector<int> p, i;
};

inline GAS_CHOLMOD_CACHE& Gas_Cholmod_Cache() {
    static GAS_CHOLMOD_CACHE cache;
    return cache;
}
#endif

// Factor sysMtr once and solve it for `cols` right-hand sides (column-major).
template <class T>
bool Solve_Direct_Multi(CSR_MATRIX<T>& sysMtr, std::vector<double>& B, int cols, std::vector<double>& Xout)
{
    const int n = int(sysMtr.Get_Matrix().rows());
    Xout.assign(size_t(n) * cols, 0.0);
    GAS_SOLVE_TIMING& timing = Gas_Solve_Timing();
    ++timing.calls;
#ifdef CHOLMOD_DIRECT_SOLVER
    GAS_CHOLMOD_CACHE& cache = Gas_Cholmod_Cache();
    if (!cache.started) {
        cholmod_start(&cache.cm);
        cache.started = true;
    }
    cholmod_common& cm = cache.cm;
    const auto& M = sysMtr.Get_Matrix();
    const int nnz = int(M.nonZeros());
    cholmod_sparse* A = cholmod_allocate_sparse(n, M.cols(), nnz, true, true, -1, CHOLMOD_REAL, &cm);
    void* Ax = A->x;
    void* Ap = A->p;
    void* Ai = A->i;
    A->i = const_cast<int*>(M.innerIndexPtr());
    A->p = const_cast<int*>(M.outerIndexPtr());
    A->x = const_cast<T*>(M.valuePtr());
    const char* reuseEnv = std::getenv("CIPC_REUSE_ANALYSIS");
    const bool allowReuse = !(reuseEnv && std::string(reuseEnv) == "0");
    const bool same = allowReuse && cache.L != nullptr && int(cache.p.size()) == n + 1 && int(cache.i.size()) == nnz &&
        std::memcmp(cache.p.data(), M.outerIndexPtr(), sizeof(int) * (n + 1)) == 0 &&
        std::memcmp(cache.i.data(), M.innerIndexPtr(), sizeof(int) * size_t(nnz)) == 0;
    double t0 = Gas_Now();
    if (!same) {
        if (cache.L) cholmod_free_factor(&cache.L, &cm);
        cache.L = cholmod_analyze(A, &cm);
        cache.p.assign(M.outerIndexPtr(), M.outerIndexPtr() + n + 1);
        cache.i.assign(M.innerIndexPtr(), M.innerIndexPtr() + nnz);
    } else {
        ++timing.reused;
    }
    double t1 = Gas_Now();
    cholmod_factorize(A, cache.L, &cm);
    double t2 = Gas_Now();
    bool ok = cm.status != CHOLMOD_NOT_POSDEF;
    if (ok) {
        cholmod_dense* b = cholmod_allocate_dense(n, cols, n, CHOLMOD_REAL, &cm);
        void* bx = b->x;
        b->x = B.data();
        cholmod_dense* x = cholmod_solve(CHOLMOD_A, cache.L, b, &cm);
        ok = x != nullptr;
        if (ok) {
            std::memcpy(Xout.data(), x->x, sizeof(double) * Xout.size());
            cholmod_free_dense(&x, &cm);
        }
        b->x = bx;
        cholmod_free_dense(&b, &cm);
    } else {
        // A failed factor may be left in an unusable state: analyze afresh next time.
        cholmod_free_factor(&cache.L, &cm);
    }
    double t3 = Gas_Now();
    A->i = Ai;
    A->p = Ap;
    A->x = Ax;
    cholmod_free_sparse(&A, &cm);
    timing.analyze += t1 - t0;
    timing.factor += t2 - t1;
    timing.solve += t3 - t2;
    const char* timingEnv = std::getenv("CIPC_GAS_TIMING");
    if (timingEnv && std::string(timingEnv) == "1") {
        printf("GasSolve n=%d rhs=%d reuse=%d analyze=%.4f factor=%.4f solve=%.4f\n", n, cols, int(same), t1 - t0, t2 - t1, t3 - t2);
    }
    return ok;
#else
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<T>> solver;
    solver.compute(sysMtr.Get_Matrix());
    if (solver.info() != Eigen::Success) {
        printf("Eigen::SimplicialLDLT factorization failed\n");
        return false;
    }
    Eigen::Map<Eigen::MatrixXd> Bm(B.data(), n, cols);
    Eigen::MatrixXd Xm = solver.solve(Bm);
    if (solver.info() != Eigen::Success) {
        printf("Eigen::SimplicialLDLT back solve failed\n");
        return false;
    }
    std::memcpy(Xout.data(), Xm.data(), sizeof(double) * Xout.size());
    return true;
#endif
}

// Newton direction with the gas bands' rank-one terms applied by Woodbury
// (see the top of this file). Falls back to the plain solve when no low-rank
// terms were stored by the last Hessian evaluation.
template <class T>
bool Solve_Direct_Gas(CSR_MATRIX<T>& sysMtr, const std::vector<T>& rhs, std::vector<T>& sol)
{
    GAS_LOW_RANK& lowRank = Gas_Low_Rank();
    const int n = int(sysMtr.Get_Matrix().rows());
    if (!lowRank.enabled || lowRank.cols == 0) {
        if (int(rhs.size()) != n) return Solve_Direct(sysMtr, rhs, sol);
        std::vector<double> B1(rhs.begin(), rhs.end()), X1;
        if (!Solve_Direct_Multi(sysMtr, B1, 1, X1)) return false;
        sol.assign(X1.begin(), X1.end());
        return true;
    }
    if (lowRank.rows != n || int(rhs.size()) != n) {
        printf("Gas low-rank solve: dimension mismatch\n");
        return false;
    }
    const int m = lowRank.cols;
    std::vector<double> B(size_t(n) * (m + 1));
    for (int i = 0; i < n; ++i) B[i] = double(rhs[i]);
    std::memcpy(B.data() + n, lowRank.U.data(), sizeof(double) * size_t(n) * m);
    std::vector<double> Xs;
    if (!Solve_Direct_Multi(sysMtr, B, m + 1, Xs)) {
        return false;
    }
    const double tSmall = Gas_Now();
    Eigen::Map<const Eigen::MatrixXd> U(lowRank.U.data(), n, m);
    Eigen::Map<const Eigen::VectorXd> z(Xs.data(), n);
    Eigen::Map<const Eigen::MatrixXd> Y(Xs.data() + n, n, m);
    Eigen::MatrixXd S = Eigen::MatrixXd::Identity(m, m) + U.transpose() * Y;
    S = 0.5 * (S + S.transpose());
    Eigen::LDLT<Eigen::MatrixXd> small(S);
    if (small.info() != Eigen::Success || !small.isPositive()) {
        printf("Gas low-rank solve: capacitance matrix not SPD\n");
        return false;
    }
    const Eigen::VectorXd c = small.solve(U.transpose() * z);
    const Eigen::VectorXd x = z - Y * c;
    sol.resize(n);
    for (int i = 0; i < n; ++i) sol[i] = T(x[i]);
    Gas_Solve_Timing().small += Gas_Now() - tSmall;
    return true;
}

// ---------------------------------------------------------------------------
// Project addition: per-vertex normal air terms (added mass of the air and
// quadratic normal drag, both linearized at the start of the step).
//
// Each registered vertex j carries a unit normal n_j, a coefficient k_j and a
// target t_j, and adds the kinetic-convention energy
//     E_j(x) = 1/2 k_j (n_j . x_j - t_j)^2
// with k_j = m_a,j + h b_j and t_j = (m_a,j n.(x_n + h v_n) + h b_j n.x_n) / k_j.
// m_a is the air added mass along n (its momentum change resists normal wall
// acceleration, so (m + m_a) a_n = F_n); b is the drag damping
// rho C |v_n^old| A frozen at the start of the step (semi-implicit quadratic
// drag). The energy is in the same units as the inertia term 1/2|x - xtilde|^2_M,
// so it is added with weight 1 in dynamic solves and skipped in static solves.
// Hessian k_j n n^T is constant and PSD. With nothing registered: no-op.

struct NORMAL_AIR {
    std::vector<int> vert;
    std::vector<double> n;   // 3 per vertex, unit
    std::vector<double> k;   // 1 per vertex, kg
    std::vector<double> t;   // 1 per vertex, m
};

inline NORMAL_AIR& Normal_Air() {
    static NORMAL_AIR terms;
    return terms;
}

inline void Clear_Normal_Air() { Normal_Air() = NORMAL_AIR(); }

inline int Normal_Air_Count() { return int(Normal_Air().vert.size()); }

inline void Set_Normal_Air(const std::vector<int>& vert, const std::vector<double>& n,
    const std::vector<double>& k, const std::vector<double>& t)
{
    if (n.size() != 3 * vert.size() || k.size() != vert.size() || t.size() != vert.size()) {
        throw std::invalid_argument("Normal air arrays have inconsistent sizes");
    }
    for (size_t i = 0; i < vert.size(); ++i) {
        if (vert[i] < 0 || !std::isfinite(k[i]) || k[i] < 0 || !std::isfinite(t[i]) ||
            !std::isfinite(n[3 * i]) || !std::isfinite(n[3 * i + 1]) || !std::isfinite(n[3 * i + 2])) {
            throw std::invalid_argument("Invalid normal air entry");
        }
    }
    Normal_Air() = NORMAL_AIR{vert, n, k, t};
}

template <class T, int dim>
T Normal_Air_Offset(const NORMAL_AIR& air, size_t i, MESH_NODE<T, dim>& X)
{
    const VECTOR<T, dim>& x = std::get<0>(X.Get_Unchecked(air.vert[i]));
    T s = -air.t[i];
    for (int d = 0; d < dim && d < 3; ++d) {
        s += air.n[3 * i + d] * x[d];
    }
    return s;
}

template <class T, int dim>
void Compute_Normal_Air_Energy(MESH_NODE<T, dim>& X, T w, T& E)
{
    if constexpr (dim != 3) {
        return;
    }
    if (w == T(0)) return;
    const NORMAL_AIR& air = Normal_Air();
    for (size_t i = 0; i < air.vert.size(); ++i) {
        const T s = Normal_Air_Offset(air, i, X);
        E += w * T(0.5) * air.k[i] * s * s;
    }
}

template <class T, int dim>
void Compute_Normal_Air_Gradient(MESH_NODE<T, dim>& X, const std::vector<bool>& DBCb, T w,
    MESH_NODE_ATTR<T, dim>& nodeAttr)
{
    if constexpr (dim != 3) {
        return;
    }
    if (w == T(0)) return;
    const NORMAL_AIR& air = Normal_Air();
    for (size_t i = 0; i < air.vert.size(); ++i) {
        const int v = air.vert[i];
        if (DBCb[v]) continue;
        const T coef = w * air.k[i] * Normal_Air_Offset(air, i, X);
        VECTOR<T, dim>& g = std::get<FIELDS<MESH_NODE_ATTR<T, dim>>::g>(nodeAttr.Get_Unchecked(v));
        for (int d = 0; d < dim; ++d) {
            g[d] += coef * air.n[3 * i + d];
        }
    }
}

template <class T, int dim>
void Compute_Normal_Air_Hessian(const std::vector<bool>& DBCb, T w, std::vector<Eigen::Triplet<T>>& triplets)
{
    if constexpr (dim != 3) {
        return;
    }
    if (w == T(0)) return;
    const NORMAL_AIR& air = Normal_Air();
    for (size_t i = 0; i < air.vert.size(); ++i) {
        const int v = air.vert[i];
        if (DBCb[v] || air.k[i] == 0) continue;
        for (int a = 0; a < dim; ++a) {
            for (int b = 0; b < dim; ++b) {
                triplets.emplace_back(v * dim + a, v * dim + b, w * air.k[i] * air.n[3 * i + a] * air.n[3 * i + b]);
            }
        }
    }
}

inline double Normal_Air_Energy_At(MESH_NODE<double, 3>& X)
{
    double E = 0;
    Compute_Normal_Air_Energy<double, 3>(X, 1.0, E);
    return E;
}

// Debug/test helpers exposed to Python (unit weight, no Dirichlet masking).
inline std::vector<double> Gas_Band_Volumes_At(MESH_NODE<double, 3>& X)
{
    std::vector<double> v;
    for (const auto& band : Gas_Bands()) v.push_back(Gas_Band_Volume(band, X));
    return v;
}

inline double Gas_Energy_At(MESH_NODE<double, 3>& X)
{
    double E = 0;
    if (!Compute_Gas_Energy<double, 3>(X, 1.0, E)) {
        throw std::domain_error("Gas band volume is not positive");
    }
    return E;
}

inline std::vector<double> Gas_Suction_Pressures_At(MESH_NODE<double, 3>& X)
{
    std::vector<double> out;
    for (const auto& r : Gas_Suction_Rings()) {
        const double A = std::max(Gas_Suction_Area(r, X, nullptr), 1e-3 * r.Aref);
        out.push_back(Gas_Suction_Pressure(r, A));
    }
    return out;
}

inline std::vector<double> Gas_Gradient_At(MESH_NODE<double, 3>& X)
{
    std::vector<double> g(X.size * 3, 0.0);
    Add_Gas_Suction_Gradient(X, (const std::vector<bool>*)nullptr, 1.0, [&](int v, int d, double value) { g[v * 3 + d] += value; });
    const bool network = Gas_Network().active;
    const std::vector<double> netCoef = network ? Gas_Network_Coefficients(Gas_Network_Delta(X)) : std::vector<double>();
    for (size_t k = 0; k < Gas_Bands().size(); ++k) {
        const auto& band = Gas_Bands()[k];
        const double coef = network ? netCoef[k] : band.patm - band.mRT / Gas_Band_Volume(band, X);
        std::vector<double> work;
        const std::vector<double>& dir = Gas_Band_Direction(band, X, work);
        for (size_t i = 0; i < band.vert.size(); ++i) {
            for (int d = 0; d < 3; ++d) {
                g[band.vert[i] * 3 + d] += coef * dir[3 * i + d];
            }
        }
    }
    return g;
}

}  // namespace JGSL
