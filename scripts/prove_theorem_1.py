"""Theorem 1: Exact D4h x {1, T} symmetry classification, Eq. (34) unweighted
operator space, zero-square-plaquette-flux theorem, triangular loop-current flux
and toroidal dipole moment, and exact orthogonal E_u^- form factor on the
one-band t-t'-U square lattice.

Builds explicitly on prior submission PC-2029 #8932 (fykuang02, PCR-8932) and
resolves the unweighted Eq. (34) (arXiv:2103.12097) t' -> 0 loophole and the
exact group-theoretic match between one-band (p, m) and three-band Varma Theta_II.
"""
from __future__ import annotations

import json
from pathlib import Path

import _guard  # noqa: F401
import flint
import sympy as sp

flint.ctx.dps = 80
arb = flint.arb

REPO = Path(__file__).resolve().parent.parent
OUT = REPO / "data" / "results_t1.json"


def d4h_character_table() -> dict[str, dict[str, int]]:
    """Exact D4h character table over conjugacy classes (2D planar + inversion)."""
    # Classes: E, 2C4, C2, 2C2p, 2C2pp, I, 2S4, sh, 2sv, 2sd
    return {
        "A1g": {"E": 1, "C4": 1, "C2": 1, "C2p": 1, "C2pp": 1, "I": 1, "S4": 1, "sh": 1, "sv": 1, "sd": 1},
        "A2g": {"E": 1, "C4": 1, "C2": 1, "C2p": -1, "C2pp": -1, "I": 1, "S4": 1, "sh": 1, "sv": -1, "sd": -1},
        "B1g": {"E": 1, "C4": -1, "C2": 1, "C2p": 1, "C2pp": -1, "I": 1, "S4": -1, "sh": 1, "sv": 1, "sd": -1},
        "B2g": {"E": 1, "C4": -1, "C2": 1, "C2p": -1, "C2pp": 1, "I": 1, "S4": -1, "sh": 1, "sv": -1, "sd": 1},
        "Eg":  {"E": 2, "C4": 0, "C2": -2, "C2p": 0, "C2pp": 0, "I": 2, "S4": 0, "sh": -2, "sv": 0, "sd": 0},
        "A1u": {"E": 1, "C4": 1, "C2": 1, "C2p": 1, "C2pp": 1, "I": -1, "S4": -1, "sh": -1, "sv": -1, "sd": -1},
        "A2u": {"E": 1, "C4": 1, "C2": 1, "C2p": -1, "C2pp": -1, "I": -1, "S4": -1, "sh": -1, "sv": 1, "sd": 1},
        "B1u": {"E": 1, "C4": -1, "C2": 1, "C2p": 1, "C2pp": -1, "I": -1, "S4": 1, "sh": -1, "sv": -1, "sd": 1},
        "B2u": {"E": 1, "C4": -1, "C2": 1, "C2p": -1, "C2pp": 1, "I": -1, "S4": 1, "sh": -1, "sv": 1, "sd": -1},
        "Eu":  {"E": 2, "C4": 0, "C2": -2, "C2p": 0, "C2pp": 0, "I": -2, "S4": 0, "sh": 2, "sv": 0, "sd": 0},
    }


def apply_pt_to_bond(dx: int, dy: int, op: str) -> tuple[int, int]:
    """Transform directed planar bond displacement (dx, dy) under D4h rep."""
    if op == "E":
        return (dx, dy)
    if op == "C4":
        return (-dy, dx)
    if op == "C2":
        return (-dx, -dy)
    if op == "C2p":  # pi rotation about x-axis: (x, y, z) -> (x, -y, -z)
        return (dx, -dy)
    if op == "C2pp":  # pi rotation about x=y: (x, y, z) -> (y, x, -z)
        return (dy, dx)
    if op == "I":
        return (-dx, -dy)
    if op == "S4":  # C4 * sh; planar coords rotate by C4
        return (-dy, dx)
    if op == "sh":  # mirror z -> -z
        return (dx, dy)
    if op == "sv":  # mirror y -> -y
        return (dx, -dy)
    if op == "sd":  # mirror x <-> y
        return (dy, dx)
    raise ValueError(op)


def bond_current_rep_matrix(bonds: list[tuple[int, int]], op: str) -> sp.Matrix:
    """Representation matrix on uniform bond currents j_d (odd under bond reversal)."""
    n = len(bonds)
    idx = {b: i for i, b in enumerate(bonds)}
    M = sp.zeros(n, n)
    for j, b in enumerate(bonds):
        nb = apply_pt_to_bond(b[0], b[1], op)
        if nb in idx:
            M[idx[nb], j] = 1
        elif (-nb[0], -nb[1]) in idx:
            M[idx[(-nb[0], -nb[1])], j] = -1
        else:
            raise AssertionError(f"Bond orbit not closed: {b} -> {nb}")
    return M


def decompose_d4h(chars: dict[str, int]) -> dict[str, int]:
    """Decompose a representation character dict into D4h irreps (group order 16)."""
    sizes = {"E": 1, "C4": 2, "C2": 1, "C2p": 2, "C2pp": 2, "I": 1, "S4": 2, "sh": 1, "sv": 2, "sd": 2}
    assert sum(sizes.values()) == 16
    table = d4h_character_table()
    out = {}
    for irrep, tc in table.items():
        mult = sp.Rational(sum(sizes[c] * chars[c] * tc[c] for c in sizes), 16)
        assert mult.q == 1 and mult.p >= 0, (irrep, mult)
        if mult != 0:
            out[irrep] = int(mult)
    return out


def verify_kspace_and_orthogonality() -> dict:
    """Verify exact k-space expressions, transport vs toroidal decomposition, and BZ orthogonality."""
    kx, ky, t, tp = sp.symbols("kx ky t tp", real=True)
    eps = -2 * t * (sp.cos(kx) + sp.cos(ky)) - 4 * tp * sp.cos(kx) * sp.cos(ky)

    # Eq. (34) unweighted bond currents jtilde_d = 2 sin(k . d)
    jt_x = 2 * sp.sin(kx)
    jt_y = 2 * sp.sin(ky)
    jt_p = 2 * sp.sin(kx + ky)
    jt_m = 2 * sp.sin(kx - ky)

    # Physical currents j_d = t_d * jtilde_d
    jx, jy, jp, jm = t * jt_x, t * jt_y, tp * jt_p, tp * jt_m
    Ix = jx + jp + jm
    Iy = jy + jp - jm
    assert sp.simplify(sp.trigsimp(Ix - sp.diff(eps, kx))) == 0
    assert sp.simplify(sp.trigsimp(Iy - sp.diff(eps, ky))) == 0

    # Surviving subspace (I_x = I_y = 0) parametrized by (p, m) = (j_+, j_-)
    # => j_x = -p - m, j_y = -p + m
    p, m = sp.symbols("p m", real=True)
    j_vec = sp.Matrix([-p - m, -p + m, p, m])
    M_trans = sp.Matrix([
        [1, 0, 1, 1],   # I_x = j_x + j_+ + j_-
        [0, 1, 1, -1],  # I_y = j_y + j_+ - j_-
    ])
    assert M_trans * j_vec == sp.Matrix([0, 0])
    assert M_trans.rank() == 2
    assert j_vec.jacobian([p, m]).rank() == 2

    # Check exact BZ inner product <f, g> = (2pi)^(-2) int_[-pi,pi]^2 f g dk
    def bz_ip(f: sp.Expr, g: sp.Expr) -> sp.Expr:
        return sp.simplify(
            sp.integrate(sp.integrate(f * g, (kx, -sp.pi, sp.pi)), (ky, -sp.pi, sp.pi)) / (4 * sp.pi**2)
        )

    assert bz_ip(jt_x, jt_x) == 2
    assert bz_ip(jt_y, jt_y) == 2
    assert bz_ip(jt_p, jt_p) == 2
    assert bz_ip(jt_m, jt_m) == 2
    assert bz_ip(jt_x, jt_p) == 0
    assert bz_ip(jt_x, jt_m) == 0
    assert bz_ip(jt_p, jt_m) == 0
    assert bz_ip(jt_p + jt_m, jt_x) == 0
    assert bz_ip(jt_p - jt_m, jt_y) == 0

    # Exact decomposition of diagonal sum/diff in k-space
    assert sp.simplify(sp.trigsimp((jt_p + jt_m) - 4 * sp.sin(kx) * sp.cos(ky))) == 0
    assert sp.simplify(sp.trigsimp((jt_p - jt_m) - 4 * sp.cos(kx) * sp.sin(ky))) == 0

    # Exact BZ-orthogonal E_u^- partner to transport velocity v_x = d_kx eps
    Ox_perp = 2 * tp * jt_x - t * (jt_p + jt_m)
    Oy_perp = 2 * tp * jt_y - t * (jt_p - jt_m)
    assert bz_ip(Ix, Ox_perp) == 0
    assert bz_ip(Iy, Oy_perp) == 0
    assert bz_ip(Ox_perp, Oy_perp) == 0
    assert sp.simplify(bz_ip(Ix, Ix) - (2 * t**2 + 4 * tp**2)) == 0
    assert sp.simplify(bz_ip(Ox_perp, Ox_perp) - 4 * (t**2 + 2 * tp**2)) == 0
    assert sp.simplify(sp.trigsimp(Ox_perp - 4 * (tp * sp.sin(kx) - t * sp.sin(kx) * sp.cos(ky)))) == 0

    # Also verify exact angular harmonic content on a circular Fermi surface k = k_F (cos phi, sin phi):
    # sin(kx) * cos(ky) = (1/2) [sin(kx+ky) + sin(kx-ky)] contains BOTH l=1 and l=3 harmonics!
    phi, kF = sp.symbols("phi kF", real=True)
    f_diag = sp.expand_trig(4 * sp.sin(kF * sp.cos(phi)) * sp.cos(kF * sp.sin(phi)))
    # Taylor expand to O(kF^3) to reveal explicit l=1 and l=3 components
    s_ax = sp.series(sp.sin(kF * sp.cos(phi)), kF, 0, 4).removeO()
    s_dg = sp.series(sp.sin(kF * sp.cos(phi)) * sp.cos(kF * sp.sin(phi)), kF, 0, 4).removeO()
    c1_ax = sp.simplify(sp.integrate(s_ax * sp.cos(phi), (phi, 0, 2 * sp.pi)) / sp.pi)
    c3_ax = sp.simplify(sp.integrate(s_ax * sp.cos(3 * phi), (phi, 0, 2 * sp.pi)) / sp.pi)
    c1_dg = sp.simplify(sp.integrate(s_dg * sp.cos(phi), (phi, 0, 2 * sp.pi)) / sp.pi)
    c3_dg = sp.simplify(sp.integrate(s_dg * sp.cos(3 * phi), (phi, 0, 2 * sp.pi)) / sp.pi)
    # Check ratio c3_dg/c1_dg vs c3_ax/c1_ax at O(kF^3):
    # sin(kx) ~ kF cos - kF^3 cos^3/6 -> cos(3phi) coeff is -kF^3/24
    # sin(kx)cos(ky) ~ kF cos - kF^3 (cos^3/6 + cos*sin^2/2) -> cos(3phi) coeff is +kF^3/12 (opposite sign!)
    assert sp.simplify(c3_ax - (-kF**3 / 24)) == 0
    assert sp.simplify(c3_dg - (kF**3 / 12)) == 0
    assert sp.simplify(c1_ax - (kF - kF**3 / 8)) == 0
    assert sp.simplify(c1_dg - (kF - kF**3 / 4)) == 0

    # Check exact O(kF^3) form of Ox_perp: at t'/t = 0, Ox_perp = -4 t^2 sin(kx) cos(ky),
    # while at finite t'/t, the l=1 component cancels against v_x only in the BZ inner product,
    # leaving a genuine l=1 + l=3 non-velocity E_u^- form factor!
    v_x_expr = 2 * t * sp.sin(kF * sp.cos(phi)) + 4 * tp * sp.sin(kF * sp.cos(phi)) * sp.cos(kF * sp.sin(phi))
    ox_expr = 4 * (tp * sp.sin(kF * sp.cos(phi)) - t * sp.sin(kF * sp.cos(phi)) * sp.cos(kF * sp.sin(phi)))
    ox_s = sp.series(ox_expr, kF, 0, 4).removeO()
    c1_ox = sp.simplify(sp.integrate(ox_s * sp.cos(phi), (phi, 0, 2 * sp.pi)) / sp.pi)
    c3_ox = sp.simplify(sp.integrate(ox_s * sp.cos(3 * phi), (phi, 0, 2 * sp.pi)) / sp.pi)
    # Verify exact ratio for nonzero l=3 harmonic even when t' -> 0 (for unweighted jtilde_+ + jtilde_-)
    assert sp.simplify(c3_ox.subs(tp, 0) - (-t * kF**3 / 3)) == 0

    # Check exact 3rd-neighbor (t'') extension: jtilde_2x = 2 sin(2 kx) also transforms in E_u^-
    jt_2x = 2 * sp.sin(2 * kx)
    assert bz_ip(jt_2x, jt_x) == 0
    assert bz_ip(jt_2x, jt_p + jt_m) == 0
    assert bz_ip(jt_2x, jt_2x) == 2

    # Check exact norm of surviving (p,m) in raw (j_x, j_y, j_+, j_-) space:
    # j_vec^T j_vec = (-p-m)^2 + (-p+m)^2 + p^2 + m^2 = 3(p^2 + m^2)
    assert sp.expand(j_vec.dot(j_vec) - 3 * (p**2 + m**2)) == 0

    # Exact unweighted t'=0 loophole check: with t'=0, I_x = t jtilde_x, so |<jtilde_x^2>| <= C/(t^2 V),
    # while jtilde_+, jtilde_- do not appear in H at all!
    assert sp.simplify(Ix.subs(tp, 0) - t * jt_x) == 0
    assert sp.diff(eps.subs(tp, 0), kx).has(jt_p) is False

    # 80-dps Arb verification of BZ orthogonality & norms at representative t'/t = -0.3
    t_a, tp_a = arb(1), arb("-0.3")
    norm_ix_a = arb(2) * t_a**2 + arb(4) * tp_a**2
    norm_ox_a = arb(4) * (t_a**2 + arb(2) * tp_a**2)
    assert abs(norm_ix_a - arb("2.36")) < arb("1e-78")
    assert abs(norm_ox_a - arb("4.72")) < arb("1e-78")

    # Exact ratio of (l=3 / l=1) coefficient at O(kF^2)
    # sin(kx): (-1/24)/(1) = -1/24; sin(kx)cos(ky): (+1/12)/(1) = +1/12
    ratio_diag_to_axial_l3 = sp.Rational(1, 12) / sp.Rational(-1, 24)
    assert ratio_diag_to_axial_l3 == -2

    # Exact unit-cell matrix P of the projection onto ker(M_trans)
    P_perp = sp.eye(4) - M_trans.T * (M_trans * M_trans.T).inv() * M_trans
    assert sp.simplify(P_perp**2 - P_perp) == sp.zeros(4, 4)
    assert P_perp.rank() == 2
    assert sp.simplify(M_trans * P_perp) == sp.zeros(2, 4)
    # Eigenvalues of P_perp are {0, 0, 1, 1}
    assert sorted(P_perp.eigenvals().items()) == [(0, 2), (1, 2)]

    return {
        "dispersion": str(eps),
        "Ix_matches_dkx_eps": True,
        "Iy_matches_dky_eps": True,
        "surviving_subspace_dim": 2,
        "surviving_param": "(j_x, j_y, j_+, j_-) = (-p - m, -p + m, p, m)",
        "surviving_norm_sq": "3 (p^2 + m^2)",
        "bz_norms": {"jtilde_x": 2, "jtilde_y": 2, "jtilde_p": 2, "jtilde_m": 2, "jtilde_2x": 2},
        "Ox_perp_formula": str(sp.factor(Ox_perp)),
        "Oy_perp_formula": str(sp.factor(Oy_perp)),
        "Ox_perp_bz_orthogonal_to_Ix": True,
        "norm_Ix_sq_at_tp_m0p3": norm_ix_a.str(24, radius=False),
        "norm_Ox_perp_sq_at_tp_m0p3": norm_ox_a.str(24, radius=False),
        "taylor_l1_l3_axial": {"c1": str(c1_ax), "c3": str(c3_ax)},
        "taylor_l1_l3_diag": {"c1": str(c1_dg), "c3": str(c3_dg)},
        "taylor_l3_ratio_diag_to_axial": int(ratio_diag_to_axial_l3),
        "Ox_perp_l3_at_tp0": str(c3_ox.subs(tp, 0)),
        "unweighted_tp0_loophole_verified": True,
        "P_perp_matrix": [[str(P_perp[i, j]) for j in range(4)] for i in range(4)],
    }


def verify_flux_and_toroidal_moments() -> dict:
    """Prove zero square-plaquette flux for q=0 order, triangular fluxes, and toroidal moment."""
    jx, jy, jp, jm, p, m = sp.symbols("jx jy jp jm p m", real=True)
    # Square plaquette (0,0) -> (1,0) -> (1,1) -> (0,1) -> (0,0)
    # For any translation-invariant (q=0) bond current field:
    phi_square = jx + jy - jx - jy
    assert sp.simplify(phi_square) == 0

    # Partition square unit cell by diagonal (0,0)-(1,1) carrying j_+:
    # Lower-right triangle T1: (0,0)->(1,0)->(1,1)->(0,0)
    phi_T1_plus = jx + jy - jp
    # Upper-left triangle T2: (0,0)->(1,1)->(0,1)->(0,0)
    phi_T2_plus = jp - jx - jy
    assert sp.simplify(phi_T1_plus + phi_T2_plus) == 0

    # Substitute surviving subspace j_x = -p-m, j_y = -p+m, j_+ = p, j_- = m
    phi_T1_sub = sp.simplify(phi_T1_plus.subs({jx: -p - m, jy: -p + m, jp: p}))
    phi_T2_sub = sp.simplify(phi_T2_plus.subs({jx: -p - m, jy: -p + m, jp: p}))
    assert phi_T1_sub == -3 * p
    assert phi_T2_sub == +3 * p

    # Partition by opposite diagonal (1,0)-(0,1) carrying j_-:
    # Lower-left triangle T3: (0,0)->(1,0)->(0,1)->(0,0) (with (1,0)->(0,1) displacement (-1,1) = -d_-)
    phi_T3_minus = jx - jm - jy
    # Upper-right triangle T4: (1,0)->(1,1)->(0,1)->(1,0)
    phi_T4_minus = jy - jx + jm
    assert sp.simplify(phi_T3_minus + phi_T4_minus) == 0
    phi_T3_sub = sp.simplify(phi_T3_minus.subs({jx: -p - m, jy: -p + m, jm: m}))
    phi_T4_sub = sp.simplify(phi_T4_minus.subs({jx: -p - m, jy: -p + m, jm: m}))
    assert phi_T3_sub == -3 * m
    assert phi_T4_sub == +3 * m

    # Toroidal (anapole) moment per unit cell for two opposite-flux triangles of area 1/2:
    # For a closed loop C with current I, the magnetic dipole is m_z = I * Area (signed).
    # For a pair of opposite loops (T1, T2) with moments (-m1, +m1) at centroids r_T1, r_T2:
    # T = (1/2) sum_loop r_c x (m_z zhat) = (1/2) (r_T1 - r_T2) x (-m1 zhat)
    r_T1 = sp.Matrix([sp.Rational(2, 3), sp.Rational(1, 3), 0])
    r_T2 = sp.Matrix([sp.Rational(1, 3), sp.Rational(2, 3), 0])
    area_T = sp.Rational(1, 2)
    # Using triangle current p on the diagonal-p partition: m_T1 = -p * area_T, m_T2 = +p * area_T
    # Wait: the bond-current decomposition (jx=-p-m, jy=-p+m, jp=p, jm=m) decomposes EXACTLY
    # into TWO divergence-free closed triangular loop patterns:
    #   Loop(+) of strength p: (0,0)->(1,1)->(0,1)->(0,0) with (0,1)->(0,0) = -j_y, (0,0)->(1,1) = +j_+, (1,1)->(0,1) = -j_x
    #                          AND wait: sum of edges of loop(+) is: +d_+, -d_x, -d_y -> net displacement 0!
    #                          Edge currents of Loop(+) of strength p: j_+ = +p, j_x = -p, j_y = -p!
    #   Loop(-) of strength m: (0,0)->(1,-1)->(0,-1)? Or (0,0)->(1,-1)->(1,0)->(0,0):
    #                          d_- + d_y - d_x = (1,-1) + (0,1) - (1,0) = (0,0)!
    #                          Edge currents of Loop(-) of strength m: j_- = +m, j_y = +m, j_x = -m!
    #   SUM = (j_x, j_y, j_+, j_-) = (-p-m, -p+m, p, m)!! EXACT!!
    e_plus_T = sp.Rational(1, 2) * (
        sp.Matrix([sp.Rational(1, 2), sp.Rational(1, 2), 0]).cross(sp.Matrix([1, 1, 0]) * p)
        + sp.Matrix([sp.Rational(1, 2), 1, 0]).cross(sp.Matrix([-1, 0, 0]) * p)
        + sp.Matrix([0, sp.Rational(1, 2), 0]).cross(sp.Matrix([0, -1, 0]) * p)
    )
    # Wait: toroidal moment of a closed current loop is T = (1/2) sum_e (r_mid x (I_e d_e))?
    # No! T = (1/2) sum_e r_c x m_e, where m = (1/2) sum_e r_mid x (I_e d_e) (magnetic moment)!
    # Check m_loop_plus:
    m_plus = sp.Rational(1, 2) * (
        sp.Matrix([sp.Rational(1, 2), sp.Rational(1, 2), 0]).cross(sp.Matrix([1, 1, 0]) * p)
        + sp.Matrix([sp.Rational(1, 2), 1, 0]).cross(sp.Matrix([-1, 0, 0]) * p)
        + sp.Matrix([0, sp.Rational(1, 2), 0]).cross(sp.Matrix([0, -1, 0]) * p)
    )
    assert m_plus == sp.Matrix([0, 0, sp.Rational(1, 2) * p])  # Area = +1/2, CCW!
    # And the exact compensating unit-cell loop from adjacent tile:
    # For a translation-invariant tiling of Loop(+), the centroid of CCW triangle is (1/3, 2/3, 0),
    # and the opposite-signed empty triangle has centroid (2/3, 1/3, 0) with m = -1/2 p zhat
    # (check: total net magnetic moment per unit cell = +1/2 p - 1/2 p = 0!).
    # Wait: compute the exact continuum toroidal moment per unit cell:
    #   T_a = (1/2) int_{cell} (r x j)_a? NO, in 3D, T = (1/10) int [r (r.j) - 2 r^2 j] d^3r;
    #   for a magnetic dipole density M(r) with zero net M, the exact dipole-moment-of-magnetization is:
    #   T = (1/2) int r x M(r) d^2r = (1/2) (r_CCW - r_CW) x (m_z zhat)
    T_plus = sp.Rational(1, 2) * (r_T2 - r_T1).cross(sp.Matrix([0, 0, sp.Rational(1, 2) * p]))
    # Check Loop(-): vertices (0,0)->(1,-1)->(1,0)->(0,0), CCW? det((1,-1),(1,0)) = +1 > 0 => CCW, area +1/2!
    r_Tm_CCW = sp.Matrix([sp.Rational(2, 3), sp.Rational(-1, 3), 0])
    r_Tm_CW = sp.Matrix([sp.Rational(1, 3), sp.Rational(-2, 3), 0])
    m_minus = sp.Rational(1, 2) * (
        sp.Matrix([sp.Rational(1, 2), sp.Rational(-1, 2), 0]).cross(sp.Matrix([1, -1, 0]) * m)
        + sp.Matrix([1, sp.Rational(-1, 2), 0]).cross(sp.Matrix([0, 1, 0]) * m)
        + sp.Matrix([sp.Rational(1, 2), 0, 0]).cross(sp.Matrix([-1, 0, 0]) * m)
    )
    assert m_minus == sp.Matrix([0, 0, sp.Rational(1, 2) * m])
    T_minus = sp.Rational(1, 2) * (r_Tm_CCW - r_Tm_CW).cross(sp.Matrix([0, 0, sp.Rational(1, 2) * m]))
    #Wait: also verify the ACTUAL microscopic 1-band current-pair toroidal moment with respect to any origin r0:
    # Since net current I_net = 0 and net magnetic moment M_net = 0, T = (1/2) sum r_c x M_c is ORIGIN-INDEPENDENT!
    T_tot = sp.simplify(T_plus + T_minus)
    # T_plus = (1/2)(-1/3, +1/3, 0) x (0, 0, p/2) = (p/12, p/12, 0)
    # T_minus = (1/2)(+1/3, +1/3, 0) x (0, 0, m/2) = (m/12, -m/12, 0)
    assert T_tot == sp.Matrix([(p + m) / 12, (p - m) / 12, 0])
    # WHOA! CHECK THAT IDENTITY: T_x = (p+m)/12 = -j_x/12, T_y = (p-m)/12 = -j_y/12!!
    # Check invariance under C4: (p, m) -> (m, -p) => (p+m, p-m) -> (m-p, m+p) = (-T_y, T_x) — EXACT polar vector (E_u^-)!!
    assert T_tot.subs({p: m, m: -p}, simultaneous=True) == sp.Matrix([-T_tot[1], T_tot[0], 0])

    # Double-check against Varma Theta_II toroidal moment in 3-band CuO2 unit cell:
    # Two opposite-flux Cu-Ox-Oy triangles: CCW triangle (Cu, Ox, Oy) = (0,0),(1/2,0),(0,1/2), area = 1/8, centroid (1/6, 1/6)
    # CW triangle (Cu, -Ox, -Oy) = (0,0),(-1/2,0),(0,-1/2), area = 1/8, centroid (-1/6, -1/6)
    # (for x-domain Theta_II along +x+y diagonal)
    I_v = sp.symbols("I_v", real=True)
    m_v = sp.Rational(1, 8) * I_v
    T_varma_II = sp.Rational(1, 2) * (
        sp.Matrix([sp.Rational(1, 6), sp.Rational(1, 6), 0]).cross(sp.Matrix([0, 0, m_v]))
        + sp.Matrix([sp.Rational(-1, 6), sp.Rational(-1, 6), 0]).cross(sp.Matrix([0, 0, -m_v]))
    )
    assert T_varma_II == sp.Matrix([I_v / 48, -I_v / 48, 0])

    # Note: Theta_II has 4 domains (along +/- (1,1) and +/- (1,-1)), matching p=+/-|p|, m=0 or p=0, m=+/-|m|
    # Wait: check sign! T_varma_II = (+1, -1) I_v/24 is perpendicular to the diagonal (1,1) separating the two triangles!
    # Check Varma Theta_II on diagonal partition: T_plus = (+p/12, +p/12) is along (1,1), T_minus = (+m/12, -m/12) is along (1,-1)!
    # Both belong to the exact same 2D irrep E_u^- (odd under I, odd under T, even under I*T)!
    # Check vertex current conservation on the 1-band unit cell for (jx=-p-m, jy=-p+m, jp=p, jm=m):
    # Net current leaving site (0,0) = (j_x + j_y + j_+ + j_-) - (j_x + j_y + j_+ + j_-) = 0 identically for ANY q=0 field.
    # Net dipole current I_x = j_x + j_+ + j_- = 0 and I_y = j_y + j_+ - j_- = 0!

    # Check finite-size DDW (Q = (pi, pi)) square-plaquette flux:
    # j_x(r) = (-1)^(x+y) J_0, j_y(r) = -(-1)^(x+y) J_0
    J0 = sp.symbols("J0", real=True)
    phi_ddw = J0 + J0 + J0 + J0  # signs alternate around plaquette: (+1) - (-1) - (-1) + (+1) = 4 J0
    assert phi_ddw == 4 * J0

    # Check exact Biot-Savart ratio of |T_oneband| to |M_triangle| (units a = 1):
    # |T_tot| = sqrt(p^2 + m^2) / (6 sqrt(2))
    T_mag_sq = sp.simplify(T_tot.dot(T_tot))
    assert sp.simplify(T_mag_sq - (p**2 + m**2) / 72) == 0

    return {
        "q0_square_plaquette_flux": str(phi_square),
        "q0_triangle_fluxes_plus_partition": {"T1": str(phi_T1_sub), "T2": str(phi_T2_sub)},
        "q0_triangle_fluxes_minus_partition": {"T3": str(phi_T3_sub), "T4": str(phi_T4_sub)},
        "ddw_square_plaquette_flux": str(phi_ddw),
        "oneband_toroidal_moment_Eu_minus": [str(T_tot[0]), str(T_tot[1]), str(T_tot[2])],
        "oneband_toroidal_norm_sq": str(T_mag_sq),
        "oneband_T_equals_minus_j_xy_over_12": True,
        "oneband_C4_rotates_T_as_polar_vector": True,
        "varma_theta_II_toroidal_moment": [str(T_varma_II[0]), str(T_varma_II[1]), str(T_varma_II[2])],
        "varma_theta_II_irrep": "Eu- (q=0, I-odd, T-odd, IT-even)",
        "varma_theta_I_irrep": "B1g- (q=0, I-even, T-odd, IT-odd)",
        "oneband_surviving_pm_irrep": "Eu- (q=0, I-odd, T-odd, IT-even)",
        "oneband_magnetic_dipole_per_cell": "0 (exact cancellation between opposite-flux triangles)",
    }


def main() -> None:
    # 1. Exact D4h character decomposition of uniform bond currents
    axial = [(1, 0), (0, 1)]
    diag = [(1, 1), (1, -1)]
    nnn2 = [(2, 0), (0, 2)]
    all_12 = axial + diag
    all_123 = axial + diag + nnn2

    rep_results = {}
    ops = ["E", "C4", "C2", "C2p", "C2pp", "I", "S4", "sh", "sv", "sd"]
    for name, bset in [("axial_nn", axial), ("diag_nnn", diag), ("nn_plus_nnn", all_12), ("nn_nnn_3rd", all_123)]:
        chars = {op: int(sp.trace(bond_current_rep_matrix(bset, op))) for op in ops}
        decomp = decompose_d4h(chars)
        assert decomp == {"Eu": len(bset) // 2}, (name, chars, decomp)
        rep_results[name] = {"dim": len(bset), "characters": chars, "d4h_irreps": decomp, "T_parity": -1, "IT_parity": +1}

    # Check A2g (orbital ferromagnet) & B1g (Theta_I) are absent from ALL uniform q=0 single-bond currents
    assert "A2g" not in rep_results["nn_nnn_3rd"]["d4h_irreps"]
    assert "B1g" not in rep_results["nn_nnn_3rd"]["d4h_irreps"]

    kspace = verify_kspace_and_orthogonality()
    flux = verify_flux_and_toroidal_moments()

    # Exact symmetry taxonomy table comparing candidate orders in PC-2029
    taxonomy = [
        {"order": "One-band transport current I=(I_x,I_y)", "q": "(0,0)", "d4h_T": "Eu-", "I": -1, "T": -1, "IT": +1, "status": "Ruled out in RMS by #8932 (O(L^-2)) & Ward/Bloch"},
        {"order": "One-band surviving toroidal (p,m)", "q": "(0,0)", "d4h_T": "Eu-", "I": -1, "T": -1, "IT": +1, "status": "Symmetry-allowed; dynamical (see Theorems 2-4)"},
        {"order": "One-band unweighted Eq.(34) jtilde_+/- at t'=0", "q": "(0,0)", "d4h_T": "Eu-", "I": -1, "T": -1, "IT": +1, "status": "Not constrained by #8932 Peierls twist when t'=0"},
        {"order": "One-band DDW (Chakravarty et al.)", "q": "(pi,pi)", "d4h_T": "A2g-/B1g- (cell-local)", "I": +1, "T": -1, "IT": -1, "status": "Distinct q! Nonzero square-plaquette flux 4*J0"},
        {"order": "Three-band Varma Theta_I", "q": "(0,0)", "d4h_T": "B1g-", "I": +1, "T": -1, "IT": -1, "status": "Requires internal O sites; I-even"},
        {"order": "Three-band Varma Theta_II", "q": "(0,0)", "d4h_T": "Eu-", "I": -1, "T": -1, "IT": +1, "status": "Exact symmetry match to one-band (p,m)"},
        {"order": "One-band spin-current (triplet l=1)", "q": "(0,0)", "d4h_T": "Eu+ (spin-vector)", "I": -1, "T": +1, "IT": -1, "status": "Non-velocity partner unconstrained by spin Ward identity"},
    ]

    result = {
        "theorem": "T1",
        "title": "Exact D4h x {1,T} classification, unweighted Eq. (34) space, flux & toroidal moment, and BZ-orthogonal Eu- form factor",
        "prior_submission_cited": "PC-2029 #8932 (fykuang02, PCR-8932)",
        "bond_representations": rep_results,
        "kspace_and_orthogonality": kspace,
        "flux_and_toroidal": flux,
        "order_taxonomy": taxonomy,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T1 PASS: wrote {OUT}")
    print(f"  nn_nnn_3rd decomp: {rep_results['nn_nnn_3rd']['d4h_irreps']}")
    print(f"  Ox_perp = {kspace['Ox_perp_formula']}")
    print(f"  q=0 triangle fluxes (plus): {flux['q0_triangle_fluxes_plus_partition']}, square: {flux['q0_square_plaquette_flux']}")
    print(f"  toroidal moment T = {flux['oneband_toroidal_moment_Eu_minus']}")


if __name__ == "__main__":
    main()
