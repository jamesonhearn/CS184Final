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
};

inline std::vector<GAS_BAND>& Gas_Bands() {
    static std::vector<GAS_BAND> bands;
    return bands;
}

inline void Clear_Gas_Bands() { Gas_Bands().clear(); }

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

template <class T, int dim>
T Gas_Band_Volume(const GAS_BAND& band, MESH_NODE<T, dim>& X)
{
    T V = band.V0;
    for (size_t i = 0; i < band.vert.size(); ++i) {
        const VECTOR<T, dim>& x = std::get<0>(X.Get_Unchecked(band.vert[i]));
        for (int d = 0; d < dim && d < 3; ++d) {
            V += band.n[3 * i + d] * (x[d] - band.x0[3 * i + d]);
        }
    }
    return V;
}

// Returns false when a band volume is no longer positive, so the line search backtracks.
template <class T, int dim>
bool Compute_Gas_Energy(MESH_NODE<T, dim>& X, T w, T& E)
{
    if constexpr (dim != 3) {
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
    for (const auto& band : Gas_Bands()) {
        const T V = Gas_Band_Volume(band, X);
        if (!(V > 0)) continue;
        const T coef = w * (band.patm - band.mRT / V);
        for (size_t i = 0; i < band.vert.size(); ++i) {
            const int v = band.vert[i];
            if (DBCb[v]) continue;
            VECTOR<T, dim>& g = std::get<FIELDS<MESH_NODE_ATTR<T, dim>>::g>(nodeAttr.Get_Unchecked(v));
            for (int d = 0; d < dim; ++d) {
                g[d] += coef * band.n[3 * i + d];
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
    if (lowRank.enabled) {
        for (const auto& band : Gas_Bands()) {
            const T V = Gas_Band_Volume(band, X);
            if (!(V > 0)) continue;
            const double scale = std::sqrt(double(w * band.mRT / (V * V)));
            const size_t start = lowRank.U.size();
            lowRank.U.resize(start + size_t(lowRank.rows), 0.0);
            for (size_t i = 0; i < band.vert.size(); ++i) {
                const int v = band.vert[i];
                if (DBCb[v]) continue;
                for (int a = 0; a < dim; ++a) {
                    lowRank.U[start + size_t(v) * dim + a] += scale * band.n[3 * i + a];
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
                            coef * band.n[3 * i + a] * band.n[3 * j + b]);
                    }
                }
            }
        }
    }
}

// Factor sysMtr once and solve it for `cols` right-hand sides (column-major).
template <class T>
bool Solve_Direct_Multi(CSR_MATRIX<T>& sysMtr, std::vector<double>& B, int cols, std::vector<double>& Xout)
{
    const int n = int(sysMtr.Get_Matrix().rows());
    Xout.assign(size_t(n) * cols, 0.0);
#ifdef CHOLMOD_DIRECT_SOLVER
    cholmod_common cm;
    cholmod_start(&cm);
    cholmod_sparse* A = cholmod_allocate_sparse(n, sysMtr.Get_Matrix().cols(), sysMtr.Get_Matrix().nonZeros(),
        true, true, -1, CHOLMOD_REAL, &cm);
    void* Ax = A->x;
    void* Ap = A->p;
    void* Ai = A->i;
    A->i = sysMtr.Get_Matrix().innerIndexPtr();
    A->p = sysMtr.Get_Matrix().outerIndexPtr();
    A->x = sysMtr.Get_Matrix().valuePtr();
    cholmod_factor* L = cholmod_analyze(A, &cm);
    cholmod_factorize(A, L, &cm);
    bool ok = cm.status != CHOLMOD_NOT_POSDEF;
    if (ok) {
        cholmod_dense* b = cholmod_allocate_dense(n, cols, n, CHOLMOD_REAL, &cm);
        void* bx = b->x;
        b->x = B.data();
        cholmod_dense* x = cholmod_solve(CHOLMOD_A, L, b, &cm);
        ok = x != nullptr;
        if (ok) {
            std::memcpy(Xout.data(), x->x, sizeof(double) * Xout.size());
            cholmod_free_dense(&x, &cm);
        }
        b->x = bx;
        cholmod_free_dense(&b, &cm);
    }
    A->i = Ai;
    A->p = Ap;
    A->x = Ax;
    cholmod_free_sparse(&A, &cm);
    cholmod_free_factor(&L, &cm);
    cholmod_finish(&cm);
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
        return Solve_Direct(sysMtr, rhs, sol);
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
inline double Gas_Energy_At(MESH_NODE<double, 3>& X)
{
    double E = 0;
    if (!Compute_Gas_Energy<double, 3>(X, 1.0, E)) {
        throw std::domain_error("Gas band volume is not positive");
    }
    return E;
}

inline std::vector<double> Gas_Gradient_At(MESH_NODE<double, 3>& X)
{
    std::vector<double> g(X.size * 3, 0.0);
    for (const auto& band : Gas_Bands()) {
        const double V = Gas_Band_Volume(band, X);
        const double coef = band.patm - band.mRT / V;
        for (size_t i = 0; i < band.vert.size(); ++i) {
            for (int d = 0; d < 3; ++d) {
                g[band.vert[i] * 3 + d] += coef * band.n[3 * i + d];
            }
        }
    }
    return g;
}

}  // namespace JGSL
