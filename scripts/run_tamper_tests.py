"""35 adversarial math, code, guard, and SHA-256 manifest tamper tests for PC-2029.

Every test operates inside a temporary copy (never mutating the repository) and
must trigger non-zero rejection when corrupted.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import _guard  # noqa: F401

REPO = Path(__file__).resolve().parent.parent


def run_cmd(args: list[str], cwd: Path, env_extra: dict[str, str] | None = None) -> subprocess.CompletedProcess:
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env.pop("PYTHONOPTIMIZE", None)
    if env_extra:
        env.update(env_extra)
    return subprocess.run(args, cwd=str(cwd), env=env, capture_output=True, text=True, timeout=120)


def copy_repo(dst: Path) -> None:
    shutil.copytree(REPO, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc", "scratch"))


def expect_fail(name: str, res: subprocess.CompletedProcess, expected_rc: int | None = None) -> None:
    ok = (res.returncode == expected_rc) if expected_rc is not None else (res.returncode != 0)
    if not ok:
        raise AssertionError(f"TAMPER TEST FAILED TO REJECT [{name}]: rc={res.returncode}, stdout={res.stdout[:200]}, stderr={res.stderr[:200]}")


def test_script_mutation(name: str, rel: str, old: str, new: str) -> None:
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td) / "repo"
        copy_repo(tmp)
        target = tmp / rel
        txt = target.read_text(encoding="utf-8")
        if old not in txt:
            raise AssertionError(f"Tamper anchor missing in {rel} for [{name}]: {old!r}")
        target.write_text(txt.replace(old, new, 1), encoding="utf-8")
        res = run_cmd([sys.executable, "-B", rel], tmp)
        expect_fail(name, res)


def test_manifest_mutation(name: str, mutator) -> None:
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td) / "repo"
        copy_repo(tmp)
        mutator(tmp)
        res = run_cmd([sys.executable, "-B", "scripts/build_manifest.py", "--verify"], tmp)
        expect_fail(name, res)


def test_validate_mutation(name: str, rel: str, content_fn) -> None:
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td) / "repo"
        copy_repo(tmp)
        p = tmp / rel
        p.write_text(content_fn(p.read_text(encoding="utf-8")), encoding="utf-8")
        res = run_cmd([sys.executable, "-B", "scripts/validate_md.py"], tmp)
        expect_fail(name, res)


def main() -> None:
    passed = 0

    # --- Group A: Optimization guard refusal (2 tests) ---
    r_opt = run_cmd([sys.executable, "-O", "scripts/prove_theorem_1.py"], REPO)
    expect_fail("A01_python_dash_O_refused", r_opt, expected_rc=2); passed += 1
    r_env = run_cmd([sys.executable, "-B", "scripts/prove_theorem_1.py"], REPO, {"PYTHONOPTIMIZE": "1"})
    expect_fail("A02_PYTHONOPTIMIZE_1_refused", r_env, expected_rc=2); passed += 1

    # --- Group B: Theorem 1 symmetry, orthogonality, flux, toroidal (8 tests) ---
    t1_cases = [
        ("B01_T1_D4h_order_15", "assert sum(sizes.values()) == 16", "assert sum(sizes.values()) == 15"),
        ("B02_T1_Eu_irrep_broken", 'assert decomp == {"Eu": len(bset) // 2}', 'assert decomp == {"A2g": len(bset) // 2}'),
        ("B03_T1_Ix_dkx_sign_flip", "Ix = jx + jp + jm", "Ix = jx - jp + jm"),
        ("B04_T1_Ox_perp_non_ortho", "Ox_perp = 2 * tp * jt_x - t * (jt_p + jt_m)", "Ox_perp = 2 * tp * jt_x + t * (jt_p + jt_m)"),
        ("B05_T1_surviving_norm_2", "j_vec.dot(j_vec) - 3 * (p**2 + m**2)", "j_vec.dot(j_vec) - 2 * (p**2 + m**2)"),
        ("B06_T1_square_flux_nonzero", "phi_square = jx + jy - jx - jy", "phi_square = jx + jy + jx - jy"),
        ("B07_T1_triangle_flux_sign", "assert phi_T1_sub == -3 * p", "assert phi_T1_sub == +3 * p"),
        ("B08_T1_varma_T_factor_24", "assert T_varma_II == sp.Matrix([I_v / 48, -I_v / 48, 0])", "assert T_varma_II == sp.Matrix([I_v / 24, -I_v / 24, 0])"),
    ]
    for nm, old, new in t1_cases:
        test_script_mutation(nm, "scripts/prove_theorem_1.py", old, new); passed += 1

    # --- Group C: Theorem 2 Falk-Bruch, commutator, WKC Ward identity, Fock (7 tests) ---
    t2_cases = [
        ("C01_T2_xcothx_sign_flip", "4 * n * (n - 1)", "4 * n * (n + 1)"),
        ("C02_T2_tail_bound_wrong", 'assert tail_bound < arb("0.015") < arb("0.25")', 'assert tail_bound < arb("0.001") < arb("0.25")'),
        ("C03_T2_DU_constant_32", "64 * U_s * (t_s + 2 * tp_s)**2", "32 * U_s * (t_s + 2 * tp_s)**2"),
        ("C04_T2_CS_factor_4", "2 * sp.sqrt(U_s) * B**sp.Rational(3, 2)", "4 * sp.sqrt(U_s) * B**sp.Rational(3, 2)"),
        ("C05_T2_pureU_RPA_nonzero", "assert bz_double_ip(g_ax, U / 2, g_ax_p) == 0", "assert bz_double_ip(g_ax, U / 2, g_ax_p) == U / 2"),
        ("C06_T2_Vnn_Fock_coeff_wrong", "assert proj_ax_V == -2 * Vnn", "assert proj_ax_V == +2 * Vnn"),
        ("C07_T2_WKC_spin_pole_cancel", "chi_qp_s = chi0 * (1 + F1c) * ZLam_s**2 / (1 + F1s)", "chi_qp_s = chi0 * ZLam_s**2 / (1 + F1s)"),
    ]
    for nm, old, new in t2_cases:
        test_script_mutation(nm, "scripts/prove_theorem_2.py", old, new); passed += 1

    # --- Group D: Theorem 3 RS2 diagram sign & mesh convergence (4 tests) ---
    t3_cases = [
        ("D01_T3_RS2_uu_sign_flip", "an_uu_01 = +cph_m / V", "an_uu_01 = -cph_m / V"),
        ("D02_T3_RS2_ud_pp_sign_flip", "an_ud_01 = (cph_m - cpp_p) / V", "an_ud_01 = (cph_m + cpp_p) / V"),
        ("D03_T3_conv_plus_flip", "assert np.max(np.abs(cp_chk - (-0.5 * np.sin(KX0)))) < 1e-13", "assert np.max(np.abs(cp_chk - (+0.5 * np.sin(KX0)))) < 1e-13"),
        ("D04_T3_FS_ortho_broken", "ox_fs_perp = ox_perp - c_proj * vx", "ox_fs_perp = ox_perp + c_proj * vx"),
    ]
    for nm, old, new in t3_cases:
        test_script_mutation(nm, "scripts/prove_theorem_3.py", old, new); passed += 1

    # --- Group E: Theorem 4 ED cross-check, Cu4O8 band, TRS & degeneracy checks (7 tests) ---
    t4_cases = [
        ("E01_T4_cu4o8_tpp_sign_flip", "pxy = -4.0 * tpp * np.sin(0.5 * kx) * np.sin(0.5 * ky)", "pxy = +4.0 * tpp * np.sin(0.5 * kx) * np.sin(0.5 * ky)"),
        ("E02_T4_hop_sign_disabled", "return -1 if (mask & between).bit_count() & 1 else 1", "return 1"),
        ("E03_T4_FB_ineq_wrong_const", "fb_rhs = chi_T / beta + (beta / 12.0) * comm_val", "fb_rhs = chi_T / beta + (beta / 24.0) * comm_val"),
        ("E04_T4_scipy_E0_tol_poisoned", "assert dE0 < 1e-8", "assert dE0 < 1e-16"),
        ("E05_T4_TRS_asym_tol_poisoned", "assert max_abs_trs_Ox < 1e-9, max_abs_trs_Ox", "assert max_abs_trs_Ox < 1e-20, max_abs_trs_Ox"),
        ("E06_T4_closed_shell_U0_lt_U8_broken", "assert r8[\"chi_Ox_h002\"] > r0[\"chi_Ox_h002\"]", "assert r8[\"chi_Ox_h002\"] < r0[\"chi_Ox_h002\"]"),
        ("E07_T4_chi010_crossing_tol_poisoned", "assert dChi10 < 1e-6, (cl, bc, Vnn, chi10, ref[\"chi_Ox_h010\"], dChi10)", "assert dChi10 < 1e-16, (cl, bc, Vnn, chi10, ref[\"chi_Ox_h010\"], dChi10)"),
    ]
    for nm, old, new in t4_cases:
        test_script_mutation(nm, "scripts/prove_theorem_4.py", old, new); passed += 1

    # --- Group F: Manifest SHA-256 tamper & extra-file rejection (4 tests) ---
    def mut_byte_flip(tmp: Path) -> None:
        p = tmp / "data" / "results_t1.json"
        p.write_text(p.read_text(encoding="utf-8") + " ", encoding="utf-8")
    def mut_extra_file(tmp: Path) -> None:
        (tmp / "data" / "rogue.json").write_text("{}\n", encoding="utf-8")
    def mut_delete_file(tmp: Path) -> None:
        (tmp / "data" / "results_t2.json").unlink()
    def mut_corrupt_sha(tmp: Path) -> None:
        m = json.loads((tmp / "manifest.json").read_text(encoding="utf-8"))
        k = next(iter(m["files"]))
        m["files"][k]["sha256"] = "0" * 64
        (tmp / "manifest.json").write_text(json.dumps(m, indent=2) + "\n", encoding="utf-8")

    test_manifest_mutation("F01_manifest_byte_flip", mut_byte_flip); passed += 1
    test_manifest_mutation("F02_manifest_extra_file", mut_extra_file); passed += 1
    test_manifest_mutation("F03_manifest_deleted_file", mut_delete_file); passed += 1
    test_manifest_mutation("F04_manifest_corrupt_sha256", mut_corrupt_sha); passed += 1

    # --- Group G: Markdown math / leak / PYC validator (3 tests) ---
    test_validate_mutation("G01_md_unbalanced_dollar", "proof.md", lambda s: s + "\nUnbalanced $x here.\n"); passed += 1
    test_validate_mutation("G02_md_blockquote_math", "proof.md", lambda s: s + "\n> ```math\n> x=1\n> ```\n"); passed += 1
    test_validate_mutation("G03_md_path_leak", "README.md", lambda s: s + "\n/" + "pscratch/leak\n"); passed += 1

    assert passed == 35, passed
    print(f"TAMPER SUITE PASS: {passed}/35 adversarial tests rejected")


if __name__ == "__main__":
    main()
