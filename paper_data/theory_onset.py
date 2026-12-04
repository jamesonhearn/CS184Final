"""Rigid-pipe theory for the Cros et al. (2012) tubes: stability of a vertical cantilever conveying fluid.

Paidoussis (1970) equation, xi measured from the clamped end, gamma < 0 for a standing tube:
    eta'''' + [u^2 - gamma (1 - xi)] eta'' + 2 sqrt(beta) u d(eta')/dt + gamma eta' + d2(eta)/dt2 = 0
Galerkin projection on clamped-free beam modes; a state is stable when every eigenvalue has Re <= 0.
Checks printed: self-weight buckling at u = 0 (exact |gamma| = 7.837) and convergence with the mode count.

Run from the repo root:  python3 paper_data/theory_onset.py   (numpy only)
Writes paper_data/results/cros-theory.csv.
"""
import csv
import os
import numpy as np

X = np.linspace(0, 1, 20001)


def modes(n):
    roots = []
    for k in range(1, n + 1):
        lo, hi = (k - 0.5) * np.pi, (k + 0.5) * np.pi
        f = lambda z: 1 + np.cos(z) * np.cosh(z)
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if np.sign(f(lo)) == np.sign(f(mid)):
                lo = mid
            else:
                hi = mid
        roots.append(0.5 * (lo + hi))
    lam = np.array(roots)
    P, D1, D2 = [], [], []
    for l in lam:
        s = (np.sinh(l) - np.sin(l)) / (np.cosh(l) + np.cos(l))
        P.append(np.cosh(l * X) - np.cos(l * X) - s * (np.sinh(l * X) - np.sin(l * X)))
        D1.append(l * (np.sinh(l * X) + np.sin(l * X) - s * (np.cosh(l * X) - np.cos(l * X))))
        D2.append(l ** 2 * (np.cosh(l * X) + np.cos(l * X) - s * (np.sinh(l * X) + np.sin(l * X))))
    P, D1, D2 = map(np.array, (P, D1, D2))
    nrm = np.sqrt(np.trapezoid(P ** 2, X, axis=-1))
    P, D1, D2 = P / nrm[:, None], D1 / nrm[:, None], D2 / nrm[:, None]
    integ = lambda f: np.trapezoid(f, X, axis=-1)
    B = integ(P[:, None, :] * D1[None, :, :])
    C = integ(P[:, None, :] * D2[None, :, :])
    D = integ(P[:, None, :] * ((1 - X) * D2)[None, :, :])
    return lam, B, C, D


def max_growth(M, u, beta, gamma):
    lam, B, C, D = M
    n = len(lam)
    K = np.diag(lam ** 4) + u ** 2 * C - gamma * D + gamma * B
    G = 2 * np.sqrt(beta) * u * B
    A = np.block([[np.zeros((n, n)), np.eye(n)], [-K, -G]])
    return np.linalg.eigvals(A).real.max()


def window(M, beta, gamma, us=np.arange(0.005, 16, 0.005)):
    """[(u, 'stabilises' | 'destabilises')] transitions; stable at u -> 0 flag."""
    st = np.array([max_growth(M, u, beta, gamma) <= 1e-9 for u in us])
    out = [(round(float(us[i]), 3), 'stabilises' if st[i] else 'destabilises') for i in range(1, len(us)) if st[i] != st[i - 1]]
    return bool(st[0]), out


if __name__ == '__main__':
    M8 = modes(8)
    g = np.linspace(-7.5, -8.2, 141)
    print('check: u=0 self-weight buckling |gamma| =', -g[np.argmax([max_growth(M8, 0, 0.1, x) > 1e-9 for x in g])], '(exact 7.837)')
    for n in (6, 8, 10):
        print(f'check: {n} modes, beta 0.095, gamma 0 ->', window(modes(n), 0.095, 0.0, np.arange(0.005, 8, 0.005)))
    rho, rs, g0, L = 1.2, 0.083, 9.81, 0.95
    tubes = [(1.5, 6e-4, 20.9), (2.2, 21e-4, 27.7), (2.9, 42e-4, 32.8)]  # d (cm), EI (N m2, Table 1), measured onset (m/s)
    rows = []
    for d, EI, vm in tubes:
        D_ = d / 100
        mf, mt = rho * np.pi * D_ ** 2 / 4, rs * np.pi * D_
        beta, gamma = mf / (mf + mt), -(mf + mt) * L ** 3 * g0 / EI
        scale = np.sqrt(EI / mf) / L
        stable0, tr = window(M8, beta, gamma)
        flutter0 = window(M8, beta, 0.0, np.arange(0.005, 8, 0.005))[1]
        rows.append({'tube_cm': d, 'EI_Nm2': EI, 'beta': round(beta, 3), 'gamma_L095': round(gamma, 2),
                     'theory_at_this_gamma': 'no stable state at any u' if (not stable0 and not tr) else str(tr),
                     'theory_flutter_u_at_gamma0': flutter0[0][0] if flutter0 else '',
                     'measured_onset_m_s': vm, 'measured_onset_u': round(vm / scale, 2), 'u_per_m_s': round(1 / scale, 4)})
        print(rows[-1])
    os.makedirs('paper_data/results', exist_ok=True)
    with open('paper_data/results/cros-theory.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print('wrote paper_data/results/cros-theory.csv')
