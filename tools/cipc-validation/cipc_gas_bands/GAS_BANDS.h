#pragma once
// Project addition (CS184Final air-chain coupling): implicit isothermal gas bands.
//
// Each band k contributes an energy to the incremental potential
//     E_k(x) = p_atm * Vt - mRT * ln(Vt),   Vt = V0 + sum_j n_j . (x_j - x0_j)
// where n_j are the band's pressure-load quadrature vectors at the start of the
// step (sum of (b-a)x(c-a)/6 over the band's fabric triangles touching j),
// V0 the band volume at the start of the step and mRT = m_k R T with the band's
// air mass held fixed during the structural step.
//   gradient  dE/dx_j = (p_atm - mRT/Vt) n_j = -p_gauge(Vt) n_j   (the pressure load)
//   Hessian   mRT/Vt^2 n_i n_j^T                                  (rank one, PSD)
// So the stiff gas-volume response is implicit; only the load directions lag.
// With no bands registered every function is a no-op.

#include <cmath>
#include <stdexcept>
#include <vector>
#include <Eigen/Sparse>
#include <Math/VECTOR.h>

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

template <class T, int dim>
void Compute_Gas_Hessian(MESH_NODE<T, dim>& X, const std::vector<bool>& DBCb, T w,
    std::vector<Eigen::Triplet<T>>& triplets)
{
    if constexpr (dim != 3) {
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
