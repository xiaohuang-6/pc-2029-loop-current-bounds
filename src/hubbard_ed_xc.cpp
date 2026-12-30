// Independent zero-dependency ISO C++17 exact Lanczos diagonalization engine
// for PC-2029: Intra-unit-cell magnetic order in a minimal cuprate Hubbard model.
//
// Builds with: g++ -std=c++17 -O2 -Wall -Wextra -Werror src/hubbard_ed_xc.cpp -o hubbard_ed_xc
//
// Computes:
//   1. Single-band t-t'-U (and extended t-t'-U-V) Hubbard model on periodic
//      clusters 8A (C4), 10A (C4, simple graph), and 12B = (3,1),(0,4) (bipartite,
//      simple graph, C2), with PBC & APBC, measuring:
//        - E0, gap dE1 = E1 - E0 (full-reorth Ritz gap for dim <= 6000; not converged for dim > 6000)
//        - Intensive fluctuations V*<O^2> for I_x, O_x^perp, jtilde_+, J_DDW,
//          B1g nematic, S_AFM(pi, pi), and farthest-distance C_{O^perp}(r_max)
//        - Cold-started finite-field second quotient chi_O = -(E(+h)-2E(0)+E(-h))/(V*h^2)
//          (fresh independent random seed per field/sign so lanczos_ground never stays
//          trapped in the h=0 symmetry sector; equals static susceptibility on non-degenerate
//          gapped GS, or 2*alpha/|h| + chi^(2) under first-order degenerate splitting alpha),
//          exact TRS asymmetry residual trs_asym_O = -(E(+h)-E(-h))/(2*V*h) (identically 0
//          for purely imaginary O with real H0 and real BC because H(-h) = H(h)* — solver
//          check only, NOT an order-parameter test!), and true Hellmann-Feynman expectation
//          value hf_O = <psi0(+h)|O|psi0(+h)>
//        - Gauge-invariant triangular flux stiffness dE(Phi)/V (10A, 12B; zero net square flux)
//   2. Three-band Cu4O8 (12 orbitals, C4, hole representation) Emery cluster
//      with Kung et al. (arXiv:1408.6231) parameters and Theta_II (Eu-) pinning field,
//      O-O current correlations, Cu AFM S_dd(pi,pi), and hole density n_p.
//
// Outputs structured JSON to stdout or file path passed as argv[1].

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace {

using cd = std::complex<double>;
constexpr double PI = 3.1415926535897932384626433832795;

struct HopEdge {
    int from;
    int to;
    cd amp;
};

struct DensityPair {
    int i;
    int j;
    double coeff;
};

struct Model {
    int n_orb = 0;
    int n_cell = 0;
    int n_up = 0;
    int n_dn = 0;
    std::vector<double> eps;
    std::vector<double> U;
    std::vector<HopEdge> hop;
    std::vector<DensityPair> V_pairs;
};

inline int popcount_u32(uint32_t x) {
    return __builtin_popcount(x);
}

inline int hop_sign(uint32_t mask, int from, int to) {
    if (from == to) return 1;
    int lo = std::min(from, to);
    int hi = std::max(from, to);
    uint32_t between = ((1u << hi) - 1u) ^ ((1u << (lo + 1)) - 1u);
    return (popcount_u32(mask & between) & 1) ? -1 : 1;
}

struct Basis {
    int n_orb = 0;
    std::vector<uint32_t> up_states;
    std::vector<uint32_t> dn_states;
    std::vector<int> up_idx;
    std::vector<int> dn_idx;
    size_t dim_up = 0;
    size_t dim_dn = 0;
    size_t dim = 0;

    Basis(int norb, int nup, int ndn) : n_orb(norb) {
        const uint32_t full = 1u << norb;
        up_idx.assign(full, -1);
        dn_idx.assign(full, -1);
        for (uint32_t s = 0; s < full; ++s) {
            int pc = popcount_u32(s);
            if (pc == nup) {
                up_idx[s] = static_cast<int>(up_states.size());
                up_states.push_back(s);
            }
            if (pc == ndn) {
                dn_idx[s] = static_cast<int>(dn_states.size());
                dn_states.push_back(s);
            }
        }
        dim_up = up_states.size();
        dim_dn = dn_states.size();
        dim = dim_up * dim_dn;
    }
};

struct HopTrans {
    int to_idx;
    cd amp;
};

// Coalesce duplicate (from, to) edges before generating transition list (2x fewer inner loop iterations!)
std::vector<std::vector<HopTrans>> build_single_spin_hops(
    const std::vector<uint32_t>& states,
    const std::vector<int>& idx_map,
    const std::vector<HopEdge>& edges) {
    int max_orb = 0;
    for (const auto& e : edges) {
        max_orb = std::max(max_orb, std::max(e.from, e.to) + 1);
    }
    std::vector<std::vector<cd>> mat(max_orb, std::vector<cd>(max_orb, cd(0.0, 0.0)));
    for (const auto& e : edges) mat[e.from][e.to] += e.amp;
    std::vector<HopEdge> merged;
    for (int f = 0; f < max_orb; ++f) {
        for (int t = 0; t < max_orb; ++t) {
            if (std::abs(mat[f][t]) > 1e-15) merged.push_back({f, t, mat[f][t]});
        }
    }
    std::vector<std::vector<HopTrans>> adj(states.size());
    for (size_t a = 0; a < states.size(); ++a) {
        uint32_t s = states[a];
        for (const auto& e : merged) {
            if (e.from == e.to) {
                if ((s >> e.from) & 1u) adj[a].push_back({static_cast<int>(a), e.amp});
                continue;
            }
            if (!((s >> e.from) & 1u) || ((s >> e.to) & 1u)) continue;
            uint32_t ns = (s ^ (1u << e.from)) | (1u << e.to);
            int b = idx_map[ns];
            adj[a].push_back({b, e.amp * static_cast<double>(hop_sign(s, e.from, e.to))});
        }
    }
    return adj;
}

std::vector<double> build_diag(const Basis& bas, const Model& mod) {
    std::vector<double> d(bas.dim, 0.0);
    std::vector<double> e_up(bas.dim_up, 0.0), e_dn(bas.dim_dn, 0.0);
    for (size_t a = 0; a < bas.dim_up; ++a) {
        uint32_t s = bas.up_states[a];
        double ev = 0.0;
        for (int i = 0; i < mod.n_orb; ++i) if ((s >> i) & 1u) ev += mod.eps[i];
        e_up[a] = ev;
    }
    for (size_t b = 0; b < bas.dim_dn; ++b) {
        uint32_t s = bas.dn_states[b];
        double ev = 0.0;
        for (int i = 0; i < mod.n_orb; ++i) if ((s >> i) & 1u) ev += mod.eps[i];
        e_dn[b] = ev;
    }
    std::vector<double> v_up(bas.dim_up, 0.0), v_dn(bas.dim_dn, 0.0);
    if (!mod.V_pairs.empty()) {
        for (size_t a = 0; a < bas.dim_up; ++a) {
            uint32_t s = bas.up_states[a];
            double vv = 0.0;
            for (const auto& p : mod.V_pairs) if (((s >> p.i) & 1u) && ((s >> p.j) & 1u)) vv += p.coeff;
            v_up[a] = vv;
        }
        for (size_t b = 0; b < bas.dim_dn; ++b) {
            uint32_t s = bas.dn_states[b];
            double vv = 0.0;
            for (const auto& p : mod.V_pairs) if (((s >> p.i) & 1u) && ((s >> p.j) & 1u)) vv += p.coeff;
            v_dn[b] = vv;
        }
    }
    for (size_t a = 0; a < bas.dim_up; ++a) {
        uint32_t su = bas.up_states[a];
        const size_t base = a * bas.dim_dn;
        for (size_t b = 0; b < bas.dim_dn; ++b) {
            uint32_t sd = bas.dn_states[b];
            double val = e_up[a] + e_dn[b] + v_up[a] + v_dn[b];
            uint32_t dbl = su & sd;
            while (dbl) {
                int i = __builtin_ctz(dbl);
                val += mod.U[i];
                dbl &= (dbl - 1u);
            }
            if (!mod.V_pairs.empty()) {
                for (const auto& p : mod.V_pairs) {
                    int cross = (((su >> p.i) & 1u) && ((sd >> p.j) & 1u))
                              + (((sd >> p.i) & 1u) && ((su >> p.j) & 1u));
                    val += p.coeff * cross;
                }
            }
            d[base + b] = val;
        }
    }
    return d;
}

void apply_H(
    const Basis& bas,
    const std::vector<double>& diag,
    const std::vector<std::vector<HopTrans>>& hop_up,
    const std::vector<std::vector<HopTrans>>& hop_dn,
    const std::vector<cd>& x,
    std::vector<cd>& y) {
    const size_t dn = bas.dim_dn;
    const size_t up = bas.dim_up;
    for (size_t i = 0; i < bas.dim; ++i) y[i] = diag[i] * x[i];
    for (size_t a = 0; a < up; ++a) {
        const auto& tr = hop_up[a];
        if (tr.empty()) continue;
        const size_t src_base = a * dn;
        for (const auto& h : tr) {
            const size_t dst_base = static_cast<size_t>(h.to_idx) * dn;
            const cd amp = h.amp;
            for (size_t b = 0; b < dn; ++b) y[dst_base + b] += amp * x[src_base + b];
        }
    }
    for (size_t b = 0; b < dn; ++b) {
        const auto& tr = hop_dn[b];
        if (tr.empty()) continue;
        for (const auto& h : tr) {
            const cd amp = h.amp;
            const size_t dst_off = static_cast<size_t>(h.to_idx);
            for (size_t a = 0; a < up; ++a) y[a * dn + dst_off] += amp * x[a * dn + b];
        }
    }
}

void apply_onebody_op(
    const Basis& bas,
    const std::vector<std::vector<HopTrans>>& op_up,
    const std::vector<std::vector<HopTrans>>& op_dn,
    const std::vector<cd>& x,
    std::vector<cd>& y) {
    const size_t dn = bas.dim_dn;
    const size_t up = bas.dim_up;
    std::fill(y.begin(), y.end(), cd(0.0, 0.0));
    for (size_t a = 0; a < up; ++a) {
        const size_t src_base = a * dn;
        for (const auto& h : op_up[a]) {
            const size_t dst_base = static_cast<size_t>(h.to_idx) * dn;
            const cd amp = h.amp;
            for (size_t b = 0; b < dn; ++b) y[dst_base + b] += amp * x[src_base + b];
        }
    }
    for (size_t b = 0; b < dn; ++b) {
        for (const auto& h : op_dn[b]) {
            const cd amp = h.amp;
            const size_t dst_off = static_cast<size_t>(h.to_idx);
            for (size_t a = 0; a < up; ++a) y[a * dn + dst_off] += amp * x[a * dn + b];
        }
    }
}

inline cd vdot(const std::vector<cd>& a, const std::vector<cd>& b) {
    cd s(0.0, 0.0);
    for (size_t i = 0; i < a.size(); ++i) s += std::conj(a[i]) * b[i];
    return s;
}

inline double vnorm(const std::vector<cd>& a) {
    double s = 0.0;
    for (const auto& z : a) s += std::norm(z);
    return std::sqrt(s);
}

void tridiag_eigh(
    std::vector<double> d,
    std::vector<double> e,
    std::vector<double>& evals,
    std::vector<std::vector<double>>& evecs) {
    const int n = static_cast<int>(d.size());
    std::vector<double> off(n, 0.0);
    for (int i = 0; i < n - 1; ++i) off[i] = e[i + 1];
    evecs.assign(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) evecs[i][i] = 1.0;

    for (int l = 0; l < n; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < n - 1; ++m) {
                double dd = std::abs(d[m]) + std::abs(d[m + 1]);
                if (std::abs(off[m]) <= 1e-15 * dd) break;
            }
            if (m == l) break;
            if (++iter > 100) break;
            double g = (d[l + 1] - d[l]) / (2.0 * off[l]);
            double r = std::hypot(g, 1.0);
            g = d[m] - d[l] + off[l] / (g + (g >= 0.0 ? r : -r));
            double s = 1.0, c = 1.0, p = 0.0;
            int i = m - 1;
            for (; i >= l; --i) {
                double f = s * off[i];
                double b = c * off[i];
                r = std::hypot(f, g);
                off[i + 1] = r;
                if (r == 0.0) {
                    d[i + 1] -= p;
                    off[m] = 0.0;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                for (int k = 0; k < n; ++k) {
                    f = evecs[k][i + 1];
                    evecs[k][i + 1] = s * evecs[k][i] + c * f;
                    evecs[k][i] = c * evecs[k][i] - s * f;
                }
            }
            if (r == 0.0 && i >= l) continue;
            d[l] -= p;
            off[l] = g;
            off[m] = 0.0;
        }
    }
    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    std::sort(perm.begin(), perm.end(), [&](int a, int b) { return d[a] < d[b]; });
    evals.resize(n);
    std::vector<std::vector<double>> sorted_v(n, std::vector<double>(n, 0.0));
    for (int j = 0; j < n; ++j) {
        evals[j] = d[perm[j]];
        for (int i = 0; i < n; ++i) sorted_v[i][j] = evecs[i][perm[j]];
    }
    evecs.swap(sorted_v);
}

struct LanczosResult {
    double E0 = 0.0;
    double E1 = 0.0;
    double res = 0.0;
    int steps = 0;
    std::vector<cd> psi0;
};

// Fast Lanczos:
// - Uses optional warm-start vector v_init (cuts field-perturbed solves from ~80 to ~6-12 matvecs!)
// - Uses full reorth only for N <= 6000 (where O(m^2 N) is negligible), and clean 3-term + restart
//   (verified by exact residual ||H psi - E psi|| < tol!) for larger N.
LanczosResult lanczos_ground(
    const Basis& bas,
    const std::vector<double>& diag,
    const std::vector<std::vector<HopTrans>>& hop_up,
    const std::vector<std::vector<HopTrans>>& hop_dn,
    uint64_t seed,
    bool need_psi,
    bool need_E1,
    const std::vector<cd>* v_init = nullptr,
    int max_steps = 80,
    double tol = 1e-10) {
    const size_t N = bas.dim;
    const bool keep_full_basis = (N <= 6000) && need_E1;

    std::vector<cd> v0(N);
    if (v_init != nullptr && v_init->size() == N) {
        v0 = *v_init;
    } else {
        std::mt19937_64 rng(seed);
        std::normal_distribution<double> nd(0.0, 1.0);
        for (size_t i = 0; i < N; ++i) v0[i] = cd(nd(rng), nd(rng));
    }
    double nrm = vnorm(v0);
    for (auto& z : v0) z /= nrm;

    const int n_restarts = 5;
    LanczosResult out;
    std::vector<cd> psi_est(N, cd(0.0, 0.0));
    std::vector<cd> w(N), v_prev(N), v_curr(N);
    int m_use = std::min(max_steps, static_cast<int>(N));

    for (int rst = 0; rst < n_restarts; ++rst) {
        std::vector<double> alpha, beta;
        alpha.reserve(m_use);
        beta.reserve(m_use);
        std::vector<std::vector<cd>> Q;
        if (keep_full_basis) {
            Q.reserve(m_use);
            Q.push_back(v0);
        }
        v_curr = v0;
        std::fill(v_prev.begin(), v_prev.end(), cd(0.0, 0.0));
        double b_prev = 0.0;
        int m_done = 0;
        std::vector<double> evals;
        std::vector<std::vector<double>> evecs;

        const int check_start = (v_init != nullptr && rst == 0) ? 4 : 16;
        const int check_stride = (v_init != nullptr && rst == 0) ? 4 : 8;

        for (int k = 0; k < m_use; ++k) {
            apply_H(bas, diag, hop_up, hop_dn, v_curr, w);
            if (k > 0) for (size_t i = 0; i < N; ++i) w[i] -= b_prev * v_prev[i];
            double ak = vdot(v_curr, w).real();
            for (size_t i = 0; i < N; ++i) w[i] -= ak * v_curr[i];
            if (keep_full_basis) {
                for (int j = 0; j <= k; ++j) {
                    cd ov = vdot(Q[j], w);
                    for (size_t i = 0; i < N; ++i) w[i] -= ov * Q[j][i];
                }
            }
            double bk = vnorm(w);
            alpha.push_back(ak);
            beta.push_back(b_prev);
            m_done = k + 1;
            if (bk < 1e-13) break;

            if ((k >= check_start && (k % check_stride == 0)) || k == m_use - 1) {
                tridiag_eigh(alpha, beta, evals, evecs);
                double ritz_res = bk * std::abs(evecs[k][0]);
                bool e1_ok = (!need_E1) || (k >= 16 && evals.size() >= 2 && bk * std::abs(evecs[k][1]) < 1e-6);
                if (ritz_res < tol * 0.5 && e1_ok) break;
            }
            if (k + 1 < m_use) {
                double inv_b = 1.0 / bk;
                v_prev = std::move(v_curr);
                v_curr.resize(N);
                for (size_t i = 0; i < N; ++i) v_curr[i] = w[i] * inv_b;
                if (keep_full_basis) Q.push_back(v_curr);
                b_prev = bk;
            }
        }
        tridiag_eigh(alpha, beta, evals, evecs);
        out.E0 = evals[0];
        out.E1 = (evals.size() > 1 ? evals[1] : evals[0]);
        out.steps += m_done;

        // If we don't need psi0 and Ritz residual is already tiny on the last pass, still verify via 2nd pass!
        if (keep_full_basis) {
            std::fill(psi_est.begin(), psi_est.end(), cd(0.0, 0.0));
            for (int j = 0; j < m_done; ++j) {
                double cj = evecs[j][0];
                for (size_t i = 0; i < N; ++i) psi_est[i] += cj * Q[j][i];
            }
        } else {
            // Fast 2nd-pass reconstruction
            std::fill(psi_est.begin(), psi_est.end(), cd(0.0, 0.0));
            v_curr = v0;
            std::fill(v_prev.begin(), v_prev.end(), cd(0.0, 0.0));
            for (int k = 0; k < m_done; ++k) {
                double ck = evecs[k][0];
                for (size_t i = 0; i < N; ++i) psi_est[i] += ck * v_curr[i];
                if (k + 1 < m_done) {
                    apply_H(bas, diag, hop_up, hop_dn, v_curr, w);
                    if (k > 0) for (size_t i = 0; i < N; ++i) w[i] -= beta[k] * v_prev[i];
                    for (size_t i = 0; i < N; ++i) w[i] -= alpha[k] * v_curr[i];
                    double bk = vnorm(w);
                    if (bk < 1e-13) break;
                    double inv_b = 1.0 / bk;
                    v_prev = std::move(v_curr);
                    v_curr.resize(N);
                    for (size_t i = 0; i < N; ++i) v_curr[i] = w[i] * inv_b;
                }
            }
        }
        double pn = vnorm(psi_est);
        for (auto& z : psi_est) z /= pn;
        apply_H(bas, diag, hop_up, hop_dn, psi_est, w);
        double ev = vdot(psi_est, w).real();
        double res2 = 0.0;
        for (size_t i = 0; i < N; ++i) res2 += std::norm(w[i] - ev * psi_est[i]);
        out.E0 = ev;
        out.res = std::sqrt(res2);
        if (out.res < tol) break;
        v0 = psi_est;
    }
    if (need_psi) out.psi0 = std::move(psi_est);
    return out;
}

void add_scaled_edges(std::vector<HopEdge>& dst, const std::vector<HopEdge>& op, double scale) {
    for (const auto& e : op) dst.push_back({e.from, e.to, e.amp * scale});
}

void add_current_bond(std::vector<HopEdge>& dst, int from, int to, double coeff) {
    dst.push_back({from, to, cd(0.0, coeff)});
    dst.push_back({to, from, cd(0.0, -coeff)});
}

void add_sym_bond(std::vector<HopEdge>& dst, int from, int to, double coeff) {
    dst.push_back({from, to, cd(coeff, 0.0)});
    dst.push_back({to, from, cd(coeff, 0.0)});
}

struct Cluster1B {
    std::string name;
    std::array<int, 2> T1;
    std::array<int, 2> T2;
    int V = 0;
    std::vector<std::array<int, 2>> pts;
    std::vector<int> sublat;
    struct DirBond { int i; int j; int dx; int dy; int wrap_x; int wrap_y; };
    std::vector<DirBond> bx, by, bp, bm;
    int max_dist_sq = 0;
    std::vector<std::pair<int, int>> max_dist_pairs;
    bool has_dup_nnn = false;
};

Cluster1B make_cluster_1b(const std::string& name, std::array<int, 2> T1, std::array<int, 2> T2) {
    Cluster1B c;
    c.name = name;
    c.T1 = T1;
    c.T2 = T2;
    int det = T1[0] * T2[1] - T1[1] * T2[0];
    c.V = std::abs(det);
    auto reduce = [&](int x, int y) -> std::tuple<int, int, int, int> {
        double ddet = static_cast<double>(det);
        int w1 = static_cast<int>(std::floor((x * T2[1] - y * T2[0]) / ddet + 1e-12));
        int w2 = static_cast<int>(std::floor((T1[0] * y - T1[1] * x) / ddet + 1e-12));
        return {x - w1 * T1[0] - w2 * T2[0], y - w1 * T1[1] - w2 * T2[1], w1, w2};
    };
    for (int x = -12; x <= 12; ++x) {
        for (int y = -12; y <= 12; ++y) {
            auto [rx, ry, w1, w2] = reduce(x, y);
            (void)w1; (void)w2;
            std::array<int, 2> pt{rx, ry};
            if (std::find(c.pts.begin(), c.pts.end(), pt) == c.pts.end()) c.pts.push_back(pt);
        }
    }
    std::sort(c.pts.begin(), c.pts.end());
    c.sublat.resize(c.V);
    auto find_pt = [&](int x, int y) -> std::tuple<int, int, int> {
        auto [rx, ry, w1, w2] = reduce(x, y);
        auto it = std::find(c.pts.begin(), c.pts.end(), std::array<int, 2>{rx, ry});
        return {static_cast<int>(it - c.pts.begin()), w1, w2};
    };
    for (int i = 0; i < c.V; ++i) {
        int x = c.pts[i][0], y = c.pts[i][1];
        c.sublat[i] = std::abs(x + y) & 1;
        auto [jx, w1x, w2x] = find_pt(x + 1, y); c.bx.push_back({i, jx, 1, 0, w1x, w2x});
        auto [jy, w1y, w2y] = find_pt(x, y + 1); c.by.push_back({i, jy, 0, 1, w1y, w2y});
        auto [jp, w1p, w2p] = find_pt(x + 1, y + 1); c.bp.push_back({i, jp, 1, 1, w1p, w2p});
        auto [jm, w1m, w2m] = find_pt(x + 1, y - 1); c.bm.push_back({i, jm, 1, -1, w1m, w2m});
    }
    for (const auto& b1 : c.bp) for (const auto& b2 : c.bp) if (b1.i == b2.j && b1.j == b2.i) c.has_dup_nnn = true;
    int maxd2 = 0;
    std::vector<std::vector<int>> d2(c.V, std::vector<int>(c.V, 1000000));
    for (int i = 0; i < c.V; ++i) for (int j = 0; j < c.V; ++j) {
        int best = 1000000;
        for (int m = -2; m <= 2; ++m) for (int n = -2; n <= 2; ++n) {
            int dx = c.pts[j][0] + m * T1[0] + n * T2[0] - c.pts[i][0];
            int dy = c.pts[j][1] + m * T1[1] + n * T2[1] - c.pts[i][1];
            best = std::min(best, dx * dx + dy * dy);
        }
        d2[i][j] = best;
        if (best > maxd2) maxd2 = best;
    }
    c.max_dist_sq = maxd2;
    for (int i = 0; i < c.V; ++i) for (int j = i + 1; j < c.V; ++j) if (d2[i][j] == maxd2) c.max_dist_pairs.push_back({i, j});
    return c;
}

Model build_1b_model(
    const Cluster1B& c, int nup, int ndn, double t, double tp, double U, double Vnn,
    double th1, double th2, double phi_tri,
    const std::vector<HopEdge>* pin_op = nullptr, double h_pin = 0.0) {
    Model m;
    m.n_orb = c.V; m.n_cell = c.V; m.n_up = nup; m.n_dn = ndn;
    m.eps.assign(c.V, 0.0);
    m.U.assign(c.V, U);
    auto add_dir_hop = [&](const std::vector<Cluster1B::DirBond>& bl, double amp_t, double extra_phi) {
        for (const auto& b : bl) {
            cd ph = std::polar(1.0, b.wrap_x * th1 + b.wrap_y * th2 + extra_phi);
            m.hop.push_back({b.i, b.j, -amp_t * ph});
            m.hop.push_back({b.j, b.i, -amp_t * std::conj(ph)});
        }
    };
    add_dir_hop(c.bx, t, 0.0);
    add_dir_hop(c.by, t, 0.0);
    add_dir_hop(c.bp, tp, phi_tri);
    add_dir_hop(c.bm, tp, 0.0);
    if (std::abs(Vnn) > 0.0) {
        for (const auto& b : c.bx) m.V_pairs.push_back({std::min(b.i, b.j), std::max(b.i, b.j), Vnn});
        for (const auto& b : c.by) m.V_pairs.push_back({std::min(b.i, b.j), std::max(b.i, b.j), Vnn});
    }
    if (pin_op != nullptr && std::abs(h_pin) > 0.0) {
        add_scaled_edges(m.hop, *pin_op, -h_pin * static_cast<double>(c.V));
    }
    return m;
}

double compute_afm_structure_factor(const Basis& bas, const Cluster1B& c, const std::vector<cd>& psi) {
    std::vector<double> m_up(bas.dim_up, 0.0), m_dn(bas.dim_dn, 0.0);
    for (size_t a = 0; a < bas.dim_up; ++a) {
        uint32_t s = bas.up_states[a];
        double v = 0.0;
        for (int i = 0; i < c.V; ++i) if ((s >> i) & 1u) v += (c.sublat[i] ? -1.0 : 1.0);
        m_up[a] = v;
    }
    for (size_t b = 0; b < bas.dim_dn; ++b) {
        uint32_t s = bas.dn_states[b];
        double v = 0.0;
        for (int i = 0; i < c.V; ++i) if ((s >> i) & 1u) v -= (c.sublat[i] ? -1.0 : 1.0);
        m_dn[b] = v;
    }
    double s2 = 0.0;
    const size_t dn = bas.dim_dn;
    for (size_t a = 0; a < bas.dim_up; ++a) {
        const size_t base = a * dn;
        for (size_t b = 0; b < dn; ++b) {
            double mz = m_up[a] + m_dn[b];
            s2 += std::norm(psi[base + b]) * (mz * mz);
        }
    }
    return s2 / static_cast<double>(c.V);
}

std::pair<double, double> op_moments(
    const Basis& bas, const std::vector<HopEdge>& op_edges, const std::vector<cd>& psi) {
    auto oup = build_single_spin_hops(bas.up_states, bas.up_idx, op_edges);
    auto odn = build_single_spin_hops(bas.dn_states, bas.dn_idx, op_edges);
    std::vector<cd> y(bas.dim);
    apply_onebody_op(bas, oup, odn, psi, y);
    double mean = vdot(psi, y).real();
    double sq = 0.0;
    for (const auto& z : y) sq += std::norm(z);
    return {mean, sq};
}

double compute_farthest_curr_corr(
    const Basis& bas, const Cluster1B& c, double t, double tp, double th1, double th2,
    const std::vector<cd>& psi) {
    if (c.max_dist_pairs.empty()) return 0.0;
    std::vector<std::vector<cd>> ov(c.V);
    for (int r = 0; r < c.V; ++r) {
        std::vector<HopEdge> e;
        auto push_b = [&](const Cluster1B::DirBond& b, double cf) {
            cd ph = std::polar(1.0, b.wrap_x * th1 + b.wrap_y * th2);
            e.push_back({b.i, b.j, cd(0.0, cf) * ph});
            e.push_back({b.j, b.i, cd(0.0, -cf) * std::conj(ph)});
        };
        push_b(c.bx[r], 2.0 * tp);
        push_b(c.bp[r], -t);
        push_b(c.bm[r], -t);
        auto oup = build_single_spin_hops(bas.up_states, bas.up_idx, e);
        auto odn = build_single_spin_hops(bas.dn_states, bas.dn_idx, e);
        ov[r].resize(bas.dim);
        apply_onebody_op(bas, oup, odn, psi, ov[r]);
    }
    double sum = 0.0;
    for (auto [i, j] : c.max_dist_pairs) sum += vdot(ov[i], ov[j]).real();
    return sum / static_cast<double>(c.max_dist_pairs.size());
}

void build_1b_ops(
    const Cluster1B& c, double t, double tp, double th1, double th2,
    std::vector<HopEdge>& Ix, std::vector<HopEdge>& Ox_perp,
    std::vector<HopEdge>& jt_plus, std::vector<HopEdge>& J_ddw, std::vector<HopEdge>& N_b1g) {
    const double invV = 1.0 / static_cast<double>(c.V);
    auto push_tw = [&](std::vector<HopEdge>& dst, const Cluster1B::DirBond& b, double cf) {
        cd ph = std::polar(1.0, b.wrap_x * th1 + b.wrap_y * th2);
        dst.push_back({b.i, b.j, cd(0.0, cf) * ph});
        dst.push_back({b.j, b.i, cd(0.0, -cf) * std::conj(ph)});
    };
    auto push_tw_sym = [&](std::vector<HopEdge>& dst, const Cluster1B::DirBond& b, double cf) {
        cd ph = std::polar(1.0, b.wrap_x * th1 + b.wrap_y * th2);
        dst.push_back({b.i, b.j, cd(cf, 0.0) * ph});
        dst.push_back({b.j, b.i, cd(cf, 0.0) * std::conj(ph)});
    };
    Ix.clear(); Ox_perp.clear(); jt_plus.clear(); J_ddw.clear(); N_b1g.clear();
    for (int r = 0; r < c.V; ++r) {
        double sgn = c.sublat[r] ? -1.0 : 1.0;
        push_tw(Ix, c.bx[r], t * invV); push_tw(Ix, c.bp[r], tp * invV); push_tw(Ix, c.bm[r], tp * invV);
        push_tw(Ox_perp, c.bx[r], 2.0 * tp * invV); push_tw(Ox_perp, c.bp[r], -t * invV); push_tw(Ox_perp, c.bm[r], -t * invV);
        push_tw(jt_plus, c.bp[r], invV);
        push_tw(J_ddw, c.bx[r], sgn * invV); push_tw(J_ddw, c.by[r], -sgn * invV);
        push_tw_sym(N_b1g, c.bx[r], invV); push_tw_sym(N_b1g, c.by[r], -invV);
    }
}

void run_1b_case(
    std::ostream& os, bool& first,
    const Cluster1B& c, const Basis& bas,
    int nup, int ndn, double t, double tp, double U, double Vnn,
    double th1, double th2, const std::string& bc_label,
    bool do_flux, bool do_corr) {
    std::vector<HopEdge> Ix, Ox_perp, jt_plus, J_ddw, N_b1g;
    build_1b_ops(c, t, tp, th1, th2, Ix, Ox_perp, jt_plus, J_ddw, N_b1g);

    Model m0 = build_1b_model(c, nup, ndn, t, tp, U, Vnn, th1, th2, 0.0);
    auto diag0 = build_diag(bas, m0);
    auto hup0 = build_single_spin_hops(bas.up_states, bas.up_idx, m0.hop);
    auto hdn0 = build_single_spin_hops(bas.dn_states, bas.dn_idx, m0.hop);
    auto res0 = lanczos_ground(bas, diag0, hup0, hdn0, 202901ULL + c.V * 17 + nup * 3, true, (bas.dim <= 6000), nullptr, 90, 1e-10);

    auto [m_ix, sq_ix] = op_moments(bas, Ix, res0.psi0);
    auto [m_ox, sq_ox] = op_moments(bas, Ox_perp, res0.psi0);
    auto [m_jp, sq_jp] = op_moments(bas, jt_plus, res0.psi0);
    auto [m_ddw, sq_ddw] = op_moments(bas, J_ddw, res0.psi0);
    auto [m_nem, sq_nem] = op_moments(bas, N_b1g, res0.psi0);
    double s_afm = compute_afm_structure_factor(bas, c, res0.psi0);
    double c_far = do_corr ? compute_farthest_curr_corr(bas, c, t, tp, th1, th2, res0.psi0) : 0.0;

    // Cold-started finite-field response (fresh independent random complex vector per
    // solve so Lanczos never remains trapped in the h=0 symmetry sector across level crossings):
    //   chi_fd   = -(E(+h)-2E(0)+E(-h))/(V*h^2)  [2*alpha/|h| + chi^(2) if GS is degenerate!]
    //   trs_asym = -(E(+h)-E(-h))/(2*V*h)        [=== 0 identically for imaginary O & real H0,BC]
    //   hf_pos   = <psi0(+h)|O|psi0(+h)>         [true Hellmann-Feynman expectation value at +h]
    struct FieldResp { double chi_fd; double trs_asym; double hf_pos; };
    const uint64_t case_salt = static_cast<uint64_t>(c.V * 131 + nup * 31 + ndn * 17)
                             + static_cast<uint64_t>(std::llround((U + 10.0) * 100.0)) * 7ULL
                             + static_cast<uint64_t>(std::llround((Vnn + 10.0) * 100.0)) * 13ULL
                             + static_cast<uint64_t>(std::llround((tp + 5.0) * 1000.0)) * 19ULL
                             + static_cast<uint64_t>(std::llround((th1 + th2) * 100.0)) * 23ULL;
    auto field_chi = [&](const std::vector<HopEdge>& op, double h, bool need_hf, uint64_t op_tag) -> FieldResp {
        const uint64_t h_tag = static_cast<uint64_t>(std::llround(h * 1000.0));
        const uint64_t seed_p = 202902001ULL + case_salt * 97ULL + op_tag * 1009ULL + h_tag * 37ULL;
        const uint64_t seed_m = seed_p + 7919ULL;
        Model mp = build_1b_model(c, nup, ndn, t, tp, U, Vnn, th1, th2, 0.0, &op, +h);
        auto rp = lanczos_ground(bas, diag0, build_single_spin_hops(bas.up_states, bas.up_idx, mp.hop),
                                 build_single_spin_hops(bas.dn_states, bas.dn_idx, mp.hop), seed_p, need_hf, false, nullptr, 90, 1e-10);
        double hf_pos = need_hf ? op_moments(bas, op, rp.psi0).first : 0.0;
        Model mm = build_1b_model(c, nup, ndn, t, tp, U, Vnn, th1, th2, 0.0, &op, -h);
        auto rm = lanczos_ground(bas, diag0, build_single_spin_hops(bas.up_states, bas.up_idx, mm.hop),
                                 build_single_spin_hops(bas.dn_states, bas.dn_idx, mm.hop), seed_m, false, false, nullptr, 90, 1e-10);
        return {-(rp.E0 - 2.0 * res0.E0 + rm.E0) / (static_cast<double>(c.V) * h * h),
                -(rp.E0 - rm.E0) / (2.0 * static_cast<double>(c.V) * h),
                hf_pos};
    };

    FieldResp r_ox002 = field_chi(Ox_perp, 0.02, true, 1ULL);
    FieldResp r_ox010 = field_chi(Ox_perp, 0.10, true, 1ULL);
    FieldResp r_ddw   = field_chi(J_ddw,   0.02, false, 2ULL);
    double chi_ox_ratio = (std::abs(r_ox010.chi_fd) > 1e-6) ? (r_ox002.chi_fd / r_ox010.chi_fd) : 0.0;
    double chi_jp = 0.0, chi_nem = 0.0;
    if (c.V <= 10) {
        chi_jp  = field_chi(jt_plus, 0.02, false, 3ULL).chi_fd;
        chi_nem = field_chi(N_b1g,   0.02, false, 4ULL).chi_fd;
    }

    double dE_phi_01 = 0.0, dE_phi_03 = 0.0, dE_phi_05 = 0.0;
    if (do_flux && !c.has_dup_nnn) {
        auto flux_dE = [&](double phi) {
            const uint64_t seed_f = 202903001ULL + case_salt * 97ULL + static_cast<uint64_t>(std::llround(phi * 1000.0)) * 53ULL;
            Model mf = build_1b_model(c, nup, ndn, t, tp, U, Vnn, th1, th2, phi);
            auto rf = lanczos_ground(bas, diag0, build_single_spin_hops(bas.up_states, bas.up_idx, mf.hop),
                                     build_single_spin_hops(bas.dn_states, bas.dn_idx, mf.hop), seed_f, false, false, nullptr, 90, 1e-10);
            return (rf.E0 - res0.E0) / static_cast<double>(c.V);
        };
        dE_phi_01 = flux_dE(0.1);
        if (c.V <= 10) {
            dE_phi_03 = flux_dE(0.3);
            dE_phi_05 = flux_dE(0.5);
        }
    }

    if (!first) os << ",\n";
    first = false;
    os << std::setprecision(12)
       << "    {"
       << "\"cluster\":\"" << c.name << "\","
       << "\"V\":" << c.V << ","
       << "\"n_up\":" << nup << ",\"n_dn\":" << ndn << ","
       << "\"doping\":" << (1.0 - static_cast<double>(nup + ndn) / c.V) << ","
       << "\"dim\":" << bas.dim << ","
       << "\"bc\":\"" << bc_label << "\","
       << "\"t\":" << t << ",\"tp\":" << tp << ",\"U\":" << U << ",\"Vnn\":" << Vnn << ","
       << "\"E0\":" << res0.E0 << ",\"E0_per_site\":" << res0.E0 / c.V << ","
       << "\"gap_E1\":" << (res0.E1 - res0.E0) << ","
       << "\"lanczos_res\":" << res0.res << ","
       << "\"mean_Ix\":" << m_ix << ",\"V_Ix_sq\":" << c.V * sq_ix << ","
       << "\"mean_Ox\":" << m_ox << ",\"V_Ox_sq\":" << c.V * sq_ox << ","
       << "\"V_jp_sq\":" << c.V * sq_jp << ","
       << "\"V_ddw_sq\":" << c.V * sq_ddw << ","
       << "\"V_nem_sq\":" << c.V * sq_nem << ","
       << "\"S_AFM_pipi\":" << s_afm << ",\"C_Ox_far\":" << c_far << ","
       << "\"chi_Ox_h002\":" << r_ox002.chi_fd << ",\"trs_asym_Ox_h002\":" << r_ox002.trs_asym << ",\"hf_Ox_h002\":" << r_ox002.hf_pos << ","
       << "\"chi_Ox_h010\":" << r_ox010.chi_fd << ",\"trs_asym_Ox_h010\":" << r_ox010.trs_asym << ",\"hf_Ox_h010\":" << r_ox010.hf_pos << ","
       << "\"chi_Ox_ratio_002_010\":" << chi_ox_ratio << ","
       << "\"chi_jp_h002\":" << chi_jp << ","
       << "\"chi_ddw_h002\":" << r_ddw.chi_fd << ",\"chi_nem_h002\":" << chi_nem << ","
       << "\"has_dup_nnn\":" << (c.has_dup_nnn ? "true" : "false") << ","
       << "\"dE_phi_01\":" << dE_phi_01 << ",\"dE_phi_03\":" << dE_phi_03 << ",\"dE_phi_05\":" << dE_phi_05
       << "}";
    os.flush();
}

void run_cu4o8_case(
    std::ostream& os, bool& first, const Basis& bas, int nup, int ndn,
    const std::string& label, double tpd, double tpp, double delta, double Ud, double Up, double Vpd) {
    auto id_d = [](int x, int y) { return 3 * (((x & 1) + 2 * (y & 1))) + 0; };
    auto id_px = [](int x, int y) { return 3 * (((x & 1) + 2 * (y & 1))) + 1; };
    auto id_py = [](int x, int y) { return 3 * (((x & 1) + 2 * (y & 1))) + 2; };
    Model m;
    m.n_orb = 12; m.n_cell = 4; m.n_up = nup; m.n_dn = ndn;
    m.eps.assign(12, 0.0); m.U.assign(12, 0.0);
    std::vector<HopEdge> theta2_op;
    const double invV = 0.25;
    for (int x = 0; x < 2; ++x) for (int y = 0; y < 2; ++y) {
        int d = id_d(x, y), pxp = id_px(x, y), pxm = id_px(x - 1, y), pyp = id_py(x, y), pym = id_py(x, y - 1);
        m.eps[d] = 0.0; m.eps[pxp] = delta; m.eps[pyp] = delta;
        m.U[d] = Ud; m.U[pxp] = Up; m.U[pyp] = Up;
        add_sym_bond(m.hop, d, pxp, +tpd); add_sym_bond(m.hop, d, pxm, -tpd);
        add_sym_bond(m.hop, d, pyp, -tpd); add_sym_bond(m.hop, d, pym, +tpd);
        add_sym_bond(m.hop, pxp, pyp, -tpp); add_sym_bond(m.hop, pxm, pyp, +tpp);
        add_sym_bond(m.hop, pxm, pym, -tpp); add_sym_bond(m.hop, pxp, pym, +tpp);
        if (Vpd > 0.0) for (int o : {pxp, pxm, pyp, pym}) m.V_pairs.push_back({std::min(d, o), std::max(d, o), Vpd});
        add_current_bond(theta2_op, d, pxp, +invV); add_current_bond(theta2_op, pxp, pyp, +invV);
        add_current_bond(theta2_op, pyp, d, +invV); add_current_bond(theta2_op, d, pxm, +invV);
        add_current_bond(theta2_op, pxm, pym, +invV); add_current_bond(theta2_op, pym, d, +invV);
    }
    auto diag0 = build_diag(bas, m);
    auto hu0 = build_single_spin_hops(bas.up_states, bas.up_idx, m.hop);
    auto hd0 = build_single_spin_hops(bas.dn_states, bas.dn_idx, m.hop);
    auto res0 = lanczos_ground(bas, diag0, hu0, hd0, 202911ULL + nup * 7, true, (bas.dim <= 6000), nullptr, 90, 1e-10);
    auto [m_th2, sq_th2] = op_moments(bas, theta2_op, res0.psi0);

    const uint64_t cu_salt = static_cast<uint64_t>(nup * 31 + ndn * 17)
                           + static_cast<uint64_t>(std::llround((delta + 5.0) * 100.0)) * 7ULL
                           + static_cast<uint64_t>(std::llround((Up + 5.0) * 100.0)) * 13ULL
                           + static_cast<uint64_t>(std::llround((Vpd + 5.0) * 100.0)) * 19ULL
                           + static_cast<uint64_t>(std::llround((tpp + 5.0) * 100.0)) * 29ULL;
    auto cu_field = [&](double h) -> std::tuple<double, double, double> {
        const uint64_t seed_p = 202912001ULL + cu_salt * 97ULL + static_cast<uint64_t>(std::llround(h * 1000.0)) * 41ULL;
        const uint64_t seed_m = seed_p + 7919ULL;
        auto hp = m.hop; add_scaled_edges(hp, theta2_op, -h * 4.0);
        auto rpp = lanczos_ground(bas, diag0, build_single_spin_hops(bas.up_states, bas.up_idx, hp),
                                  build_single_spin_hops(bas.dn_states, bas.dn_idx, hp), seed_p, true, false, nullptr, 90, 1e-10);
        double hf_p = op_moments(bas, theta2_op, rpp.psi0).first;
        auto hm = m.hop; add_scaled_edges(hm, theta2_op, +h * 4.0);
        auto rmm = lanczos_ground(bas, diag0, build_single_spin_hops(bas.up_states, bas.up_idx, hm),
                                  build_single_spin_hops(bas.dn_states, bas.dn_idx, hm), seed_m, false, false, nullptr, 90, 1e-10);
        return {-(rpp.E0 - 2.0 * res0.E0 + rmm.E0) / (4.0 * h * h),
                -(rpp.E0 - rmm.E0) / (8.0 * h),
                hf_p};
    };
    auto [chi_th2, trs_th2, hf_th2] = cu_field(0.02);
    auto [chi_th2_010, trs_th2_010, hf_th2_010] = cu_field(0.10);
    double chi_th2_ratio = (std::abs(chi_th2_010) > 1e-6) ? (chi_th2 / chi_th2_010) : 0.0;

    std::vector<double> mz_u(bas.dim_up, 0.0), mz_d(bas.dim_dn, 0.0), np_u(bas.dim_up, 0.0), np_d(bas.dim_dn, 0.0);
    for (size_t a = 0; a < bas.dim_up; ++a) {
        uint32_t s = bas.up_states[a];
        double mc = 0.0, npv = 0.0;
        for (int x = 0; x < 2; ++x) for (int y = 0; y < 2; ++y) {
            double sg = ((x + y) & 1) ? -1.0 : 1.0;
            if ((s >> id_d(x, y)) & 1u) mc += sg;
            if ((s >> id_px(x, y)) & 1u) npv += 1.0;
            if ((s >> id_py(x, y)) & 1u) npv += 1.0;
        }
        mz_u[a] = mc; np_u[a] = npv;
    }
    for (size_t b = 0; b < bas.dim_dn; ++b) {
        uint32_t s = bas.dn_states[b];
        double mc = 0.0, npv = 0.0;
        for (int x = 0; x < 2; ++x) for (int y = 0; y < 2; ++y) {
            double sg = ((x + y) & 1) ? -1.0 : 1.0;
            if ((s >> id_d(x, y)) & 1u) mc -= sg;
            if ((s >> id_px(x, y)) & 1u) npv += 1.0;
            if ((s >> id_py(x, y)) & 1u) npv += 1.0;
        }
        mz_d[b] = mc; np_d[b] = npv;
    }
    double s_dd = 0.0, n_p = 0.0;
    for (size_t a = 0; a < bas.dim_up; ++a) {
        size_t base = a * bas.dim_dn;
        for (size_t b = 0; b < bas.dim_dn; ++b) {
            double p = std::norm(res0.psi0[base + b]);
            double mc = mz_u[a] + mz_d[b];
            s_dd += p * mc * mc;
            n_p += p * (np_u[a] + np_d[b]);
        }
    }
    s_dd /= 4.0; n_p /= 4.0;

    std::vector<HopEdge> oo_00, oo_11;
    add_current_bond(oo_00, id_px(0, 0), id_py(0, 0), 1.0);
    add_current_bond(oo_11, id_px(1, 1), id_py(1, 1), 1.0);
    std::vector<cd> v00(bas.dim), v11(bas.dim);
    apply_onebody_op(bas, build_single_spin_hops(bas.up_states, bas.up_idx, oo_00),
                     build_single_spin_hops(bas.dn_states, bas.dn_idx, oo_00), res0.psi0, v00);
    apply_onebody_op(bas, build_single_spin_hops(bas.up_states, bas.up_idx, oo_11),
                     build_single_spin_hops(bas.dn_states, bas.dn_idx, oo_11), res0.psi0, v11);
    double c_oo_00 = vdot(v00, v00).real() * tpp * tpp;
    double c_oo_11 = vdot(v00, v11).real() * tpp * tpp;

    if (!first) os << ",\n";
    first = false;
    os << std::setprecision(12)
       << "    {"
       << "\"label\":\"" << label << "\",\"n_up\":" << nup << ",\"n_dn\":" << ndn << ","
       << "\"doping\":" << (static_cast<double>(nup + ndn - 4) / 4.0) << ",\"dim\":" << bas.dim << ","
       << "\"tpd\":" << tpd << ",\"tpp\":" << tpp << ",\"delta\":" << delta << ","
       << "\"Ud\":" << Ud << ",\"Up\":" << Up << ",\"Vpd\":" << Vpd << ","
       << "\"E0\":" << res0.E0 << ",\"gap_E1\":" << (res0.E1 - res0.E0) << ",\"lanczos_res\":" << res0.res << ","
       << "\"n_p_per_cell\":" << n_p << ",\"S_dd_pipi\":" << s_dd << ","
       << "\"mean_Theta2\":" << m_th2 << ",\"V_Theta2_sq\":" << 4.0 * sq_th2 << ","
       << "\"chi_Theta2_h002\":" << chi_th2 << ",\"trs_asym_Theta2_h002\":" << trs_th2 << ",\"hf_Theta2_h002\":" << hf_th2 << ","
       << "\"chi_Theta2_h010\":" << chi_th2_010 << ",\"trs_asym_Theta2_h010\":" << trs_th2_010 << ",\"hf_Theta2_h010\":" << hf_th2_010 << ","
       << "\"chi_Theta2_ratio_002_010\":" << chi_th2_ratio << ","
       << "\"C_oo_00_tpp2\":" << c_oo_00 << ",\"C_oo_11_tpp2\":" << c_oo_11
       << "}";
    os.flush();
}

} // namespace

int main(int argc, char** argv) {
    const std::string out_path = (argc > 1) ? argv[1] : "";
    bool with_12b = false;
    bool only_12b = false;
    bool only_cu4o8 = false;
    for (int i = 2; i < argc; ++i) {
        std::string a(argv[i]);
        if (a == "--with-12b") with_12b = true;
        else if (a == "--only-12b") { only_12b = true; with_12b = true; }
        else if (a == "--only-cu4o8") only_cu4o8 = true;
    }
    std::ofstream ofs;
    std::ostream* osp = &std::cout;
    if (!out_path.empty()) {
        ofs.open(out_path);
        if (!ofs) { std::cerr << "Cannot open output file: " << out_path << "\n"; return 1; }
        osp = &ofs;
    }
    std::ostream& os = *osp;
    os << "{\n  \"one_band\": [\n";
    bool first = true;

    // 1. Cluster 8A (C4, bipartite; note nnn_maxmult=2 => sin(kx +/- ky) == 0 identically)
    if (!only_12b && !only_cu4o8) {
        Cluster1B c8 = make_cluster_1b("8A", {2, 2}, {2, -2});
        for (auto [nu, nd] : std::vector<std::pair<int, int>>{{3, 3}, {4, 3}, {4, 4}}) {
            Basis b8(8, nu, nd);
            std::vector<double> tps = (nu == 4 && nd == 4) ? std::vector<double>{-0.3, 0.0} : std::vector<double>{-0.3, 0.0, 0.2};
            std::vector<double> Us = (nu == 4 && nd == 4) ? std::vector<double>{0.0, 8.0} : std::vector<double>{0.0, 4.0, 8.0};
            for (double tp : tps) for (double U : Us) {
                run_1b_case(os, first, c8, b8, nu, nd, 1.0, tp, U, 0.0, 0.0, 0.0, "PBC", false, true);
            }
            if (nu == 3 && nd == 3) {
                run_1b_case(os, first, c8, b8, nu, nd, 1.0, -0.3, 0.0, 0.0, PI, PI, "APBC", false, true);
                run_1b_case(os, first, c8, b8, nu, nd, 1.0, -0.3, 8.0, 0.0, PI, PI, "APBC", false, true);
                for (double Vnn : {1.0, 2.0, 3.0, 4.0}) {
                    run_1b_case(os, first, c8, b8, nu, nd, 1.0, -0.3, 8.0, Vnn, 0.0, 0.0, "PBC", false, true);
                }
            }
        }
    }

    // 2. Cluster 10A (C4, bipartite, simple graph!)
    if (!only_12b && !only_cu4o8) {
        Cluster1B c10 = make_cluster_1b("10A", {3, 1}, {-1, 3});
        for (auto [nu, nd] : std::vector<std::pair<int, int>>{{4, 4}, {5, 4}}) {
            Basis b10(10, nu, nd);
            std::vector<double> tps = (nu == 4 && nd == 4) ? std::vector<double>{-0.3, 0.0, 0.2} : std::vector<double>{-0.3, 0.0};
            std::vector<double> Us = (nu == 4 && nd == 4) ? std::vector<double>{0.0, 4.0, 8.0} : std::vector<double>{0.0, 8.0};
            for (double tp : tps) for (double U : Us) {
                run_1b_case(os, first, c10, b10, nu, nd, 1.0, tp, U, 0.0, 0.0, 0.0, "PBC", (tp != 0.0), true);
            }
            if (nu == 4 && nd == 4) {
                run_1b_case(os, first, c10, b10, nu, nd, 1.0, -0.3, 0.0, 0.0, PI, 0.0, "APBC_x", true, true);
                run_1b_case(os, first, c10, b10, nu, nd, 1.0, -0.3, 8.0, 0.0, PI, 0.0, "APBC_x", true, true);
                run_1b_case(os, first, c10, b10, nu, nd, 1.0, -0.3, 0.0, 0.0, PI, PI, "APBC_xy", true, true);
                run_1b_case(os, first, c10, b10, nu, nd, 1.0, -0.3, 8.0, 0.0, PI, PI, "APBC_xy", true, true);
                for (double Vnn : {1.0, 2.0, 3.0}) {
                    run_1b_case(os, first, c10, b10, nu, nd, 1.0, -0.3, 8.0, Vnn, 0.0, 0.0, "PBC", true, true);
                }
                for (double Vnn : {1.0, 2.0, 3.0}) {
                    run_1b_case(os, first, c10, b10, nu, nd, 1.0, -0.3, 8.0, Vnn, PI, 0.0, "APBC_x", true, true);
                }
            }
        }
    }

    // 3. Cluster 12B = (3,1),(0,4) (bipartite, (pi,pi), simple graph, C2; p=1/6, dim=627,264)
    if (with_12b) {
        Cluster1B c12 = make_cluster_1b("12B", {3, 1}, {0, 4});
        Basis b12(12, 5, 5);
        run_1b_case(os, first, c12, b12, 5, 5, 1.0, -0.3, 0.0, 0.0, 0.0, 0.0, "PBC", true, false);
        run_1b_case(os, first, c12, b12, 5, 5, 1.0, -0.3, 8.0, 0.0, 0.0, 0.0, "PBC", true, false);
        run_1b_case(os, first, c12, b12, 5, 5, 1.0, -0.3, 8.0, 0.0, PI, PI, "APBC_xy", true, false);
    }

    os << "\n  ],\n  \"three_band_cu4o8\": [\n";
    first = true;
    if (!only_12b) {
        Basis b4_0(12, 2, 2);
        run_cu4o8_case(os, first, b4_0, 2, 2, "kung_std_p0",     1.5, 0.65, 3.6, 10.5, 4.0, 1.2);
        run_cu4o8_case(os, first, b4_0, 2, 2, "kung_delta0_p0",  1.5, 0.65, 0.0, 10.5, 4.0, 1.2);
        Basis b4_25(12, 3, 2);
        run_cu4o8_case(os, first, b4_25, 3, 2, "kung_nonint_p25", 1.5, 0.65, 3.6,  0.0, 0.0, 0.0);
        run_cu4o8_case(os, first, b4_25, 3, 2, "kung_std_p25",    1.5, 0.65, 3.6, 10.5, 4.0, 1.2);
        run_cu4o8_case(os, first, b4_25, 3, 2, "kung_Vpd0_p25",   1.5, 0.65, 3.6, 10.5, 4.0, 0.0);
        run_cu4o8_case(os, first, b4_25, 3, 2, "kung_Vpd3_p25",   1.5, 0.65, 3.6, 10.5, 4.0, 3.0);
        run_cu4o8_case(os, first, b4_25, 3, 2, "kung_Vpd5_p25",   1.5, 0.65, 3.6, 10.5, 4.0, 5.0);
        run_cu4o8_case(os, first, b4_25, 3, 2, "kung_Up0_p25",    1.5, 0.65, 3.6, 10.5, 0.0, 1.2);
        run_cu4o8_case(os, first, b4_25, 3, 2, "kung_delta0_p25", 1.5, 0.65, 0.0, 10.5, 4.0, 1.2);
        run_cu4o8_case(os, first, b4_25, 3, 2, "kung_tpp_neg_p25",1.5,-0.65, 3.6, 10.5, 4.0, 1.2);
        run_cu4o8_case(os, first, b4_25, 3, 2, "kung_tpp_big_p25",1.5, 1.30, 3.6, 10.5, 4.0, 1.2);
    }
    os << "\n  ]\n}\n";
    return 0;
}
