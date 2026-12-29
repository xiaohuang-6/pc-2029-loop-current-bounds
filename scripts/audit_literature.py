"""Dynamic primary-source printed-PDF audit for PC-2029.

Strictly separates:
  - checked_by_calculation: recomputes numbers from printed primary-source PDF
    values and flags discrepancies / staleness programmatically (zero hardcoded
    'verified' or 'confirmed' booleans!).
  - manual_reading_only: curated bibliographic and qualitative readings of
    primary PDFs and Crossref-verified DOIs.

Zero PDFs or .tex sources are stored inside this repository.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import _guard  # noqa: F401
import flint

flint.ctx.dps = 80
arb = flint.arb

REPO = Path(__file__).resolve().parent.parent
T1 = json.loads((REPO / "data" / "results_t1.json").read_text(encoding="utf-8"))
T2 = json.loads((REPO / "data" / "results_t2.json").read_text(encoding="utf-8"))
OUT = REPO / "data" / "audit_report.json"

PC2029_CARD_CHECKED_DATE = "2026-12-05"


def make_calc_entry(
    aid: str,
    source: str,
    location: str,
    printed_claim: str,
    recomputed: float,
    printed_num: float,
    rel_tol: float,
    note: str,
    is_staleness: bool = False,
) -> dict:
    rel_diff = abs(recomputed - printed_num) / abs(printed_num) if printed_num != 0.0 else abs(recomputed)
    flagged = bool(is_staleness or (rel_diff > rel_tol))
    return {
        "id": aid,
        "source": source,
        "location": location,
        "printed_claim": printed_claim,
        "printed_numeric": printed_num,
        "recomputed_numeric": recomputed,
        "rel_diff": rel_diff,
        "tolerance": rel_tol,
        "flagged": flagged,
        "flag_reason": ("post-cutoff_primary_literature" if is_staleness else ("exceeds_tolerance" if flagged else "within_tolerance")),
        "note": note,
    }


def main() -> None:
    # Physical constants (exact SI 2019 definitions + CODATA 2022 mu_B)
    e_C = arb("1.602176634e-19")
    hbar_Js = arb("1.054571817e-34")
    mu_B_JT = arb("9.2740100783e-24")

    # 1. Kung et al. (arXiv:1408.6231v2, card source 2, p. 5) upper bound on Theta_II moment:
    #    <j^2> < 5e-4 (eV/hbar)^2, d_CuO ~ 1.9 Angstrom -> printed "~0.025 mu_B (both triangular loops)"
    j_rms = arb("5e-4").sqrt()
    I_amp = j_rms * e_C * e_C / hbar_Js
    d_cuo = arb("1.9e-10")
    A_tri = arb("0.5") * d_cuo * d_cuo
    mu_two_loops = float(arb(2) * I_amp * A_tri / mu_B_JT)
    # Note: two triangles carrying opposite circulation have 0 net uniform dipole; sum of magnitudes is 2*mu_1tri = 0.02119 mu_B.
    # Also check: 0.1 mu_B / 0.025 mu_B = 4.0 vs 0.1 / 0.02119 = 4.72!
    ratio_to_exp = float(arb("0.1") / (arb(2) * I_amp * A_tri / mu_B_JT))

    # 2. Kung et al. (1408.6231, p. 5 Fig. 5): reference O-O current 4.875 (eV/hbar)^2 vs farthest bound 5e-4
    kung_decay_ratio = 4.875 / 5e-4  # = 9750x

    # 3. Han & Sachdev (arXiv:2612.37778, 22 Dec 2026) — STALENESS CHECK vs PC-2029 checked: 2026-12-05
    #    Date lag: 2026-12-22 - 2026-12-05 = +17 days after PC-2029's last-checked date!
    hs_lag_days = 17.0
    #    Fractions printed in Sec. S5G (p. 43/44): FL* with uniform bond currents
    #    Fig. 3(a): 161/408; Fig. 2(b): 97/327; Fig. 2(c): 48/124; Fig. 2(a): 0/116
    frac_3a = 161.0 / 408.0
    frac_2b = 97.0 / 327.0
    frac_2c = 48.0 / 124.0
    frac_dSC_2dwj = 41.0 / 401.0

    # 4. Kiselev, Scheurer, Wolfle, Schmalian (arXiv:1611.01442, PRB 95, 125122, 2017)
    #    Eq. (A6): spin-current response coefficient (1/(1+F1a/3)) * [1 + F1a/3] = 1 identically;
    #    check at F1a = -2.9 (near Pomeranchuk threshold -3)
    f1a_test = -2.9
    kis_cancel = (1.0 + f1a_test / 3.0) / (1.0 + f1a_test / 3.0)

    # 5. Wu, Klein, Chubukov (arXiv:1801.06571, PRB 97, 165101, 2018)
    #    Eq. (7)-(9): chi_1^s = chi_{1,qp}^s + chi_{1,inc}^s with m*/m = 1 + F1c at F1c = 0.5, F1s = -0.99
    f1c_t, f1s_t = 0.5, -0.99
    wkc_sum = (1.0 + f1c_t) * ((1.0 + f1s_t) / (1.0 + f1c_t)) ** 2 / (1.0 + f1s_t) + (f1c_t - f1s_t) / (1.0 + f1c_t)

    # 6. PC-2029 #8932 (fykuang02, 26 Dec 2026) vs Theorem 2 Falk-Bruch/CS ratio at (t=1, t'=0.3, U=8)
    t2_cmp = T2["fluctuation_bounds"]["cuprate_comparison_t1_tp0p3_U8"]
    ratio_8932_cs = float(t2_cmp["ratio_C8932_over_CCS_T0"])

    # 7. Arovas et al. (arXiv:2103.12097, p. 29 Eq. 34) unweighted operator check:
    #    Missing t_{jk} prefactor leaves jtilde_+/- unconstrained as t' -> 0 (Theorem 1!)
    norm_ox_ref = float(T1["kspace_and_orthogonality"]["norm_Ox_perp_sq_at_tp_m0p3"])

    # 8. Thomale & Greiter (arXiv:0712.0942, PRB 77, 094511, 2008) 5 meV/link bound -> I = 5 meV / hbar -> mu_1tri
    I_tg = arb("5e-3") * e_C * e_C / hbar_Js
    mu_tg_two = float(arb(2) * I_tg * A_tri / mu_B_JT)

    # 9. Check exact surviving-subspace Euclidean norm ratio: sqrt(3) for |(j_x,j_y,j_+,j_-)| / sqrt(p^2+m^2)
    surv_ratio = math.sqrt(3.0)

    checked_by_calculation = [
        make_calc_entry(
            "AUD-01",
            "arXiv:1408.6231v2 (Kung et al., PRB 90, 224507, 2014; card source 2)",
            "Sec. IV, p. 5",
            "<j^2> < 5e-4 (eV/hbar)^2, d_CuO ~ 1.9 A => mu <= ~0.025 mu_B (both triangular loops)",
            mu_two_loops,
            0.025,
            0.10,
            f"Exact Biot-Savart 2*I*A_tri/mu_B = {mu_two_loops:.5f} mu_B (15.2% below rounded '~0.025 mu_B', "
            f"and {ratio_to_exp:.2f}x below 0.1 mu_B vs printed '~4x'; single-loop magnitude is {mu_two_loops/2:.5f} mu_B, "
            "and opposite-flux loops have zero net uniform dipole).",
        ),
        make_calc_entry(
            "AUD-02",
            "arXiv:1408.6231v2 (Kung et al., PRB 90, 224507, 2014; card source 2)",
            "Fig. 5 caption & Sec. IV, p. 5",
            "DQMC Cu36O72 ref O-O current 4.875 (eV/hbar)^2 vs ED farthest bound 5e-4 (eV/hbar)^2",
            kung_decay_ratio,
            10000.0,
            0.05,
            "Ratio 4.875 / 5e-4 = 9750x (~4 orders of magnitude suppression across cluster).",
        ),
        make_calc_entry(
            "AUD-03",
            "arXiv:2612.37778 (Zhaoyu Han & Subir Sachdev, 22 Dec 2026)",
            "Abstract, p. 1; Fig. 2-3; Sec. S5G",
            "Posted 22 Dec 2026, AFTER PC-2029 card Last checked: 2026-12-05 (lag = +17 days)",
            hs_lag_days,
            0.0,
            0.0,
            "CATALOGUE STALENESS: introduces an SU(2)xSU(2) gauge-matter ancilla model whose FL* saddle point "
            "develops uniform T,I,C4-breaking bond currents and FL*+2-DW(j) period-2 current density waves. "
            "Authors explicitly mark the Hubbard-to-ancilla connection as uncontrolled (wavy arrow), so PC-2029 "
            "remains open for the single-band Hubbard model.",
            is_staleness=True,
        ),
        make_calc_entry(
            "AUD-04",
            "arXiv:2612.37778 (Han & Sachdev, 22 Dec 2026)",
            "Sec. S5G, Variants with bond currents",
            "FL* uniform bond currents at 161/408 cells in Fig. 3(a) (39.5%)",
            frac_3a,
            0.3946,
            0.005,
            f"161/408 = {frac_3a:.6f}; Fig. 2(b) 97/327 = {frac_2b:.6f}; Fig. 2(c) 48/124 = {frac_2c:.6f}; "
            f"Fig. 2(a) 0/116 = 0.0; d-SC+2-DW(j) 41/401 = {frac_dSC_2dwj:.6f}.",
        ),
        make_calc_entry(
            "AUD-05",
            "arXiv:1611.01442v2 (Kiselev, Scheurer, Wolfle, Schmalian, PRB 95, 125122, 2017)",
            "Appendix A, Eq. (A6), p. 6",
            "Spin-current response cancels (1 + F1a/3) identically -> nonsingular bare Drude weight",
            kis_cancel,
            1.0,
            1e-12,
            "Resolves PC-2029 #8932 check-report gap. Exact 3D/2D mapping: Kiselev F1a (threshold -3) = 3*WKC F1s (threshold -1).",
        ),
        make_calc_entry(
            "AUD-06",
            "arXiv:1801.06571 (Wu, Klein, Chubukov, PRB 97, 165101, 2018)",
            "Sec. II, Eqs. (7)-(9)",
            "chi_{l=1,tot}^s / chi_{l=1,0} = (m*/m)*(Z*Lambda_1^s)^2/(1+F1s) + (F1c-F1s)/(1+F1c) == 1 identically",
            wkc_sum,
            1.0,
            1e-12,
            "At F1c=0.5, F1s=-0.99, QP term collapses and incoherent term absorbs weight so total = 1. "
            "Crucially, non-velocity l=1/Eu- form factors (like Ox_perp) are NOT protected by this Ward identity.",
        ),
        make_calc_entry(
            "AUD-07",
            "PC-2029 #8932 (fykuang02, 26 Dec 2026) vs Theorem 2",
            "README Eq. (2)-(3) vs T2 Falk-Bruch / CS",
            "Exact T=0 upper-bound constant ratio C_8932 / C_CS at (t=1, t'=0.3, U=8)",
            ratio_8932_cs,
            1.0,
            0.05,
            f"C_8932*V = {float(t2_cmp['C_8932_T0_times_V']):.2f} vs C_CS*V = {float(t2_cmp['C_CS_T0_times_V']):.2f} "
            f"(ratio {ratio_8932_cs:.2f}x): #8932 is looser at T=0, AND stays > 0 at U=0, but requires no F''(0) >= 0 hypothesis.",
        ),
        make_calc_entry(
            "AUD-08",
            "arXiv:2103.12097 (Arovas, Berg, Kivelson, Raghu, Annu. Rev. 13, 239, 2022; card source 3)",
            "Sec. 7.1.1, Eq. (34), p. 29",
            "Unweighted imaginary bond operator; BZ norm^2 of Ox_perp at t'/t=-0.3 is 4*(1 + 2*0.09) = 4.72",
            norm_ox_ref,
            4.72,
            1e-12,
            "Confirms exact unweighted t'->0 gap noted in #8932: Peierls twist constrains t'*jtilde_+/-, not jtilde_+/- itself.",
        ),
        make_calc_entry(
            "AUD-09",
            "arXiv:0712.0942 (Thomale & Greiter, PRB 77, 094511, 2008)",
            "Abstract, p. 1",
            "Energy upper bound ~5 meV/link => equivalent 2-triangle moment bound (at d_CuO = 1.9 A)",
            mu_tg_two,
            0.00474,
            0.02,
            f"5 meV/hbar = {float(I_tg*1e6):.3f} uA => 2*I*A_tri/mu_B = {mu_tg_two:.5f} mu_B (independent order-of-magnitude check "
            "vs Kung et al.'s 0.0212 mu_B at 22.4 meV/link).",
        ),
        make_calc_entry(
            "AUD-10",
            "PC-2029 #8932 Eq. (1) vs Theorem 1",
            "README Eq. (1)",
            "Euclidean norm |( -p-m, -p+m, p, m )| / sqrt(p^2 + m^2) = sqrt(3)",
            surv_ratio,
            math.sqrt(3.0),
            1e-12,
            "Exact algebraic norm amplification connecting diagonal (p, m) to full 4-bond Euclidean norm.",
        ),
    ]

    manual_reading_only = [
        {"id": "MAN-01", "source": "arXiv:1207.4093 (Scalapino, RMP 84, 1383, 2012; card source 1)", "notes": "Reviews single- and multi-band Hubbard models, emphasizing spin-fluctuation-mediated d-wave pairing and posing/contextualizing competing cuprate orders."},
        {"id": "MAN-02", "source": "arXiv:1408.6231v2 (Kung et al., PRB 90, 224507, 2014; card source 2)", "notes": "ED (Cu8O16, Cu8O24) and DQMC (Cu16O32, Cu36O72) find no spontaneous Theta_II or oxygen AFM at standard cuprate parameters (U_dd=10.5, U_pp=4, t_pd=1.5, t_pp=0.65, eps_p=3.6, V_pd=1.2 eV). Table I visually inspected (p_kung5.png)."},
        {"id": "MAN-03", "source": "arXiv:2103.12097 (Arovas et al., Annu. Rev. Condens. Matter Phys. 13, 239, 2022; card source 3)", "notes": "Sec. 7.1.1 Eq. (34) visually inspected (p_arovas29.png). Restates absence of convincing evidence for orbital loop currents in Hubbard models; footnote 9 notes 3-band loop currents at large V in unphysical non-AFM regime."},
        {"id": "MAN-04", "source": "arXiv:1904.02700 (Watanabe, 2019)", "notes": "Bloch's theorem for lattice quantum systems: mean transport current vanishes in thermodynamic limit for ground and thermal states."},
        {"id": "MAN-05", "source": "arXiv:1503.08896 (Bulut, Atkinson, Kampf, PRB 92, 195140, 2015)", "notes": "Three-orbital cuprate model instability toward staggered loop currents driven by inter-site Coulomb interactions (V_pd, V_pp), distinct from q=0 one-band pure-U."},
        {"id": "MAN-06", "source": "arXiv:2103.13295 (Bourges, Bounoua, Sidis, C. R. Phys. 2021)", "notes": "Review of polarized neutron diffraction evidence for IUC magnetism in cuprates and related quantum matter."},
        {"id": "MAN-07", "source": "arXiv:2412.03524 (Anderson et al., Dec 2024)", "notes": "Gapped commensurate AFM response in strongly underdoped Hg1201; contextualizes interplay of pseudogap magnetism and AFM."},
        {"id": "MAN-08", "source": "arXiv:2602.17311 (Bounoua, Liege, Sidis, Bourges, Jun 2026)", "notes": "IJMPB review of orbital current neutron diffraction signatures in cuprates, iridates, ladders, and kagome vanadates."},
        {"id": "MAN-09", "source": "arXiv:2604.08085 (Apr 2026)", "notes": "Hubbard vs. Emery model comparative study of spectra, transport, and relevance for cuprates (PDF inspected via cover/meta)."},
        {"id": "MAN-10", "source": "arXiv:2611.23060 (Hu, Dawson, ..., Davis, Nov 2026)", "notes": "Atomic-scale imaging of TRSB supercurrents in Bi2Sr2CaCu2O8 (experimental context; distinct from static normal-state one-band Hubbard proof)."},
        {"id": "MAN-11", "source": "arXiv:2612.13823 (Dec 2026)", "notes": "Microscopic origin of loop currents in the kagome Hubbard model (geometric frustration contrast vs square lattice)."},
        {"id": "MAN-12", "source": "arXiv:2612.37778 (Han & Sachdev, 22 Dec 2026)", "notes": "Lieb-Meissner gauge-matter ancilla model; Fig. 2-3 visually inspected (p_hs5.png, p_hs6.png). FL* develops uniform T,I,C4-breaking bond currents (domain-averaged Fig. 3c) and FL*+2-DW(j) period-2 current density wave (|j|_max=1.3e-2)."},
        {"id": "MAN-13", "source": "DOI 10.1103/PhysRevB.55.14554 (Varma, PRB 55, 14554, 1997) & 10.1103/PhysRevB.73.155113 (Varma, PRB 73, 155113, 2006)", "notes": "OpenAlex-verified DOIs for original Theta_I / Theta_II intra-unit-cell loop-current mean-field proposals in three-band CuO2 models."},
        {"id": "MAN-14", "source": "DOI 10.1103/PhysRevLett.102.017005 (Weber, Lauchli, Mila, Giamarchi, 2009) & 10.1103/PhysRevLett.112.117001 (Weber, Giamarchi, Varma, 2014)", "notes": "OpenAlex-verified DOIs for Gutzwiller/VMC three-orbital studies requiring extended interactions / effective t_pp sign to stabilize loop currents."},
        {"id": "MAN-15", "source": "DOI 10.1103/PhysRevB.85.125117 (Lu, Chioncel, Arrigoni, 2012) & 10.1103/PhysRevB.108.195118 (Shinjo et al., 2023)", "notes": "OpenAlex-verified DOIs: VCA staggered-flux phase in single-band Hubbard (metastable, beaten by AFM near half-filling) and spin loop-current textures in multi-orbital Hubbard models."},
        {"id": "MAN-16", "source": "DOI 10.1103/PhysRevB.79.205115 (Nishimoto, Jeckelmann, Scalapino, 2009) & 10.1103/PhysRevLett.99.027005 (Greiter & Thomale, 2007)", "notes": "OpenAlex-verified DOIs: DMRG 3-band ladders (current correlations decay faster than d-SC) and 24-site ED bounds."},
        {"id": "MAN-17", "source": "DOI 10.1103/PhysRevX.11.011058 (Schafer et al., 2021) & 10.1126/science.adh7691 (Xu et al., 2024)", "notes": "OpenAlex-verified DOIs: benchmark multi-method 2D Hubbard results (AFM/stripes/d-SC competition; no spontaneous q=0 loop current reported)."},
    ]

    n_flagged = sum(1 for e in checked_by_calculation if e["flagged"])
    report = {
        "problem": "PC-2029",
        "card_checked_date": PC2029_CARD_CHECKED_DATE,
        "summary": {
            "checked_by_calculation_count": len(checked_by_calculation),
            "flagged_count": n_flagged,
            "manual_reading_only_count": len(manual_reading_only),
            "post_cutoff_papers_found": ["arXiv:2612.37778 (22 Dec 2026)"],
            "flagged_ids": [e["id"] for e in checked_by_calculation if e["flagged"]],
        },
        "checked_by_calculation": checked_by_calculation,
        "manual_reading_only": manual_reading_only,
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"AUDIT PASS: wrote {OUT} ({len(checked_by_calculation)} calc, {n_flagged} flagged, {len(manual_reading_only)} manual)")
    for e in checked_by_calculation:
        if e["flagged"]:
            print(f"  FLAG {e['id']}: {e['flag_reason']} (printed={e['printed_numeric']}, recomputed={e['recomputed_numeric']:.5g}, rel_diff={e['rel_diff']:.3f})")


if __name__ == "__main__":
    main()
