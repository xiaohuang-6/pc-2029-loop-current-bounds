# PC-2029 · Intra-unit-cell magnetic order in a minimal cuprate Hubbard model

**Status:** Partial result building explicitly on accepted community submission [`PC-2029 #8932`](https://github.com/OpenRSI-Foundation/physics-commons/issues/8932) (`fykuang02`, PCR-8932). Whether spontaneous $\mathbf{q}=0$ time-reversal-breaking (TRSB) orbital/loop-current order arises in the thermodynamic limit of the hole-doped single-orbital $t$-$t'$-$U$ square-lattice Hubbard model at strong coupling remains **open**.

## Summary of Contributions

1. **Theorem 1 — Exact $D_{4h}\times\{1,\mathcal{T}\}$ classification, unweighted Eq. (34) operator space, triangular flux & toroidal moment, and orthogonal $E_u^-$ form factor (`scripts/prove_theorem_1.py`, `data/results_t1.json`).**
   - Decomposes all uniform ($\mathbf{q}=0$) axial, diagonal, and third-neighbor single-bond currents into $E_u^-$ ($\mathcal{I}$-odd, $\mathcal{T}$-odd, $\mathcal{IT}$-even), excluding $A_{2g}^-$ (orbital ferromagnet) and $B_{1g}^-$ (Varma $\Theta_{\mathrm{I}}$).
   - Resolves the unweighted Arovas et al. (`arXiv:2103.12097`) Eq. (34) $t'\to 0$ loophole left open by `#8932`.
   - Proves zero square-plaquette flux ($\Phi_\square \equiv 0$) for any $\mathbf{q}=0$ bond-current field, exact opposite-signed triangular fluxes $\Phi_{T_{1,2}} = \mp 3p$, $\Phi_{T_{3,4}} = \mp 3m$, zero net magnetic dipole per unit cell, and exact toroidal moment $\mathbf{T} = ((p+m)/12, (p-m)/12, 0)$ (matching Varma $\Theta_{\mathrm{II}}$'s $E_u^-$ irrep, $\mathbf{T}_{\Theta_{\mathrm{II}}} = (I_v/48, -I_v/48, 0)$).
   - Derives the unique BZ-orthogonal surviving $E_u^-$ partner to transport velocity $v_x(\mathbf{k}) = \partial_{k_x}\varepsilon(\mathbf{k})$:
     $$O_x^\perp = 2t'\tilde{j}_x - t(\tilde{j}_+ + \tilde{j}_-) = 4(t'\sin k_x - t\sin k_x\cos k_y),$$
     carrying genuine $l=3$ angular harmonic content ($-k_F^3 t/3$ at $t'=0$) orthogonal to the conserved velocity.

2. **Theorem 2 — Falk–Bruch / Cauchy–Schwarz vs `#8932` twist bound, Kiselev / WKC Ward identities, pure-$U$ RPA no-go, and $V_{nn}/V_{nnn}$ Fock kernel (`scripts/prove_theorem_2.py`, `data/results_t2.json`).**
   - Proves $x\coth x < 1 + x^2/3$ for all $x>0$ (positive series coefficients $4n(n-1)/(3(2n+1)!)$) and derives the exact finite-$T$ Falk–Bruch bound $\langle I_x^2\rangle \le \beta^{-1}\chi_{I_x I_x}^T + \frac{\beta}{12}\langle [I_x,[H,I_x]]\rangle$ and $T=0$ Cauchy–Schwarz bound $\langle I_x^2\rangle \le \frac{1}{2}\sqrt{\chi_{I_x I_x}^T \langle [I_x,[H,I_x]]\rangle}$ with $\| [I_x,[H,I_x]]\| \le D_U/V$, $D_U = 64|U|(|t|+2|t'|)^2$.
   - At cuprate parameters $(t=1, t'=0.3, U=8)$ (when $F''(0)\ge 0$), $C_{\mathrm{CS}}V = 32.382$ vs `#8932`'s $C_{8932}V = 872.475$ (**`26.94x` tighter**), and vanishes identically at $U=0$; conversely, `#8932`'s twist bound needs no $F''(0)\ge 0$ assumption, which we verify fails at high $T$ on finite tori (`8A`).
   - Maps Kiselev et al. (`arXiv:1611.01442`) and Wu–Klein–Chubukov (`arXiv:1801.06571`) Ward identities ($F_{1a} = 3 F_{1s}$; total current response collapses to bare $\chi_0$), showing explicitly why the non-velocity $O_x^\perp$ form factor is *exempt* from the $l=1$ no-go theorem.
   - Proves pure on-site $U$ gives zero $E_u^-$ vertex to **all orders in RPA/Hartree–Fock**, while repulsive nonlocal $V_{nn}, V_{nnn}>0$ produce attractive Fock exchange $-2V_{nn}$ (axial $E_u^-$) and $-4V_{nnn}$ (diagonal $E_u^-$).

3. **Theorem 3 — Converged 2D BZ $\mathcal{O}(U^2)$ WKC/Kohn–Luttinger couplings and extended-Hubbard $V_{nn}/V_{nnn}$ thresholds (`scripts/prove_theorem_3.py`, `data/results_t3.json`).**
   - Exact 2nd-order vertex signs verified directly against 4-site exact diagonalization and finite-difference Rayleigh–Schrödinger Hessians (`uu_err = 1.25e-10`, `ud_err = 4.18e-11`): $\Gamma_c^{(2)} = U^2[2\chi_{\mathrm{ph}}(\mathbf{k}-\mathbf{p}) - \chi_{\mathrm{pp}}(\mathbf{k}+\mathbf{p})]$ and $\Gamma_s^{(2)} = U^2\chi_{\mathrm{pp}}(\mathbf{k}+\mathbf{p})$.
   - Converged from $N_k=24$ to $64$ (`48→64`: `rel_chi_afm = 1.63e-4`, `|dF2_c| = 5.14e-5`). Across all 20 cuprate points ($t'/t\in[-0.35,0.15]$, $p\in[0.05,0.30]$, $T=0.05t$), the **charge $E_u^-$ channel is strictly repulsive** ($F_2^c/U^2 \in [+0.00240, +0.02182]$), while spin $E_u^-$ is weakly attractive (min $-0.01377$, far weaker than $B_{1g}$ nematic $-0.05964$ and $d_{x^2-y^2}$ pairing $-0.03576$).
   - Mean-field $V_{nn}^{E_u^-}/V_{nn}^{\mathrm{CDW}} \ge 7.73$ across all 20 points (at $t'=-0.25, p=0.125$: $V_{nn}^{E_u^-}=4.681t$ vs $V_{nn}^{B_{1g}}=1.602t$, $V_{nn}^{\mathrm{DDW}}=2.948t$, $V_{nn}^{\mathrm{CDW}}=0.257t$).

4. **Theorem 4 — Non-perturbative Lanczos ED atlas across `8A`, `10A`, `12B` one-band clusters and `Cu4O8` three-band Emery (`src/hubbard_ed_xc.cpp`, `scripts/prove_theorem_4.py`, `data/results_t4.json`, `data/results_t4_ed_cpp.json`, `data/results_t4_12b_cpp.json`).**
   - Zero-warning ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`) engine running 48 one-band runs (`8A`, `10A`, PBC/APBC, $V_{nn}$ scans, triangular flux stiffness) + 11 `Cu4O8` three-band Emery runs + 3 `12B` (`dim = 627,264`, $p=1/6$) runs, with `max_lanczos_res = 9.23e-11`.
   - 7 independent Python/SciPy sparse ED cross-checks pass to `< 1e-8` on $E_0$ and `< 1e-6` on $\chi$ (with explicit degenerate $P_0 O_x^2 P_0$ bracketing for the $S=1$ triplet/quartet ground states on `8A APBC` and `10A PBC`), plus exact `Cu4O8` hole-band minimum verification ($E(\pi,\pi)=-2.1545 < E(\pi,0)=-1.6986 < E(0,0)=0$).
   - Exact finite-$T$ canonical-trace verification of Theorem 2 on `8A` ($U=0,4,8$, $\beta\in[0.5,16]$): Falk–Bruch holds everywhere (exact saturation `ratio = 1.000` at $U=0$), and explicitly exhibits the high-$T$ paramagnetic sign flip $F''(0) < 0$ at $\beta=0.5, 1.0$.
   - Key physics: pure $U$ **suppresses** $E_u^-$ susceptibility and flux softening relative to $U=0$ (open-shell `10A` PBC: $\chi_{O_x^\perp}: 84.38 \to 36.65 \to 19.47$); closed-shell `8A PBC`, `10A APBC_x`, `12B PBC` yield tiny $\chi_{O_x^\perp}$ (`4x–6.4x` below $\chi_{\mathrm{DDW}}$) and zero pinned-field linear order (`|ord| <= 1.88e-12`); repulsive $V_{nn}$ drives $\chi_{O_x^\perp}$ upward on `10A` (`19.47 → 42.68`), directly confirming Theorem 2's Fock mechanism. In `Cu4O8` (Kung et al. `arXiv:1408.6231` parameters), O–O current correlations decay `26x–151x` across a single unit cell, `Δ=0` enhances $\chi_{\Theta_{\mathrm{II}}}$ (`1.423 → 2.543`) while collapsing AFM (`S_dd: 1.608 → 0.399`), and `U_p=0` increases local $C_{OO}(0,0)$ by `+8.3%` matching Kung et al.'s `5–10%` report.

5. **Theorem 5 — Dynamic primary-source printed-PDF audit (`scripts/audit_literature.py`, `data/audit_report.json`).**
   - `10` `checked_by_calculation` entries (`3` programmatically flagged, zero hardcoded booleans) and `17` `manual_reading_only` entries covering all three card sources, `#8932`, Kiselev (`1611.01442`), WKC (`1801.06571`), Thomale & Greiter (`0712.0942`), and Dec 2026 preprints.
   - **Catalogue staleness flag (`AUD-03`):** `arXiv:2612.37778` (Han & Sachdev, **22 Dec 2026**, posted **17 days after** PC-2029's `Last checked: 2026-12-05`) finds uniform $T,I,C_4$-breaking bond currents and `FL*+2-DW(j)` period-2 current density waves in an $SU(2)\times SU(2)$ gauge–matter ancilla model (explicitly marking the Hubbard-to-ancilla link as uncontrolled).
   - **Biot–Savart flag (`AUD-01`):** Kung et al. (`1408.6231v2`, p. 5) exact two-loop magnitude is `0.02119 mu_B` (`15.3%` below rounded `~0.025 mu_B`, `4.72x` below `0.1 mu_B`).
   - **Bound ratio flag (`AUD-07`):** Theorem 2 `C_CS` is `26.94x` tighter than `#8932`'s `C_8932` at $T=0$, $(t=1, t'=0.3, U=8)$ (when $F''(0)\ge 0$).

## Reproduction

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
./verify.sh
```

`./verify.sh` checks `-O`/`PYTHONOPTIMIZE=1` refusal (exit `2`), runs Theorems 1–3, compiles and runs `src/hubbard_ed_xc.cpp` (`-std=c++17 -O2 -Wall -Wextra -Werror`) on `8A`, `10A`, and `Cu4O8`, runs Theorem 4 (SciPy cross-check + `8A` finite-$T$ trace), runs the dynamic audit, verifies `manifest.json` SHA-256 digests, checks markdown math/hygiene/leaks/`PYC_COUNT=0`, and runs the 32-test adversarial tamper suite. To regenerate the optional large `12B` (`dim = 627,264`) dataset (`data/results_t4_12b_cpp.json`):

```bash
g++ -std=c++17 -O2 -Wall -Wextra -Werror src/hubbard_ed_xc.cpp -o hubbard_ed_xc
./hubbard_ed_xc data/results_t4_12b_cpp.json --only-12b
```

## License

Text and data: CC BY 4.0. Code: Apache-2.0. Zero third-party PDFs or `.tex` sources are redistributed in this repository.
