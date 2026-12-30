# Certified Partial Result on PC-2029: Intra-Unit-Cell Magnetic Order in a Minimal Cuprate Hubbard Model

This manuscript provides full derivations, tables, cross-checks, and honest scope limitations for five interlocking results extending accepted submission [`PC-2029 #8932`](https://github.com/OpenRSI-Foundation/physics-commons/issues/8932) (`fykuang02`, PCR-8932). All scripts enforce unoptimized execution (`scripts/_guard.py`), and every numerical figure is reproduced by `./verify.sh` and stored in `data/`.

---

## Model and Conventions

On a periodic square lattice of $V$ unit cells with real nearest-neighbor hopping $t$, next-nearest-neighbor diagonal hopping $t'$, on-site repulsion $U \ge 0$, and optional nearest-/next-nearest-neighbor Coulomb repulsions $V_{nn}, V_{nnn}$:
$$H = -t \sum_{\mathbf{r},\sigma,\mathbf{d}\in\{\hat{x},\hat{y}\}} (c_{\mathbf{r}+\mathbf{d},\sigma}^\dagger c_{\mathbf{r},\sigma} + \mathrm{h.c.}) - t' \sum_{\mathbf{r},\sigma,\mathbf{d}\in\{\hat{x}+\hat{y},\hat{x}-\hat{y}\}} (c_{\mathbf{r}+\mathbf{d},\sigma}^\dagger c_{\mathbf{r},\sigma} + \mathrm{h.c.}) + U \sum_{\mathbf{r}} n_{\mathbf{r}\uparrow} n_{\mathbf{r}\downarrow} + H_V.$$
The bare dispersion is $\varepsilon(\mathbf{k}) = -2t(\cos k_x + \cos k_y) - 4t'\cos k_x \cos k_y$. Following Arovas et al. (`arXiv:2103.12097`, Sec. 7.1.1, Eq. (34)), the **unweighted** uniform imaginary hopping-bilinear operator is
$$\tilde{j}_d = \frac{i}{V}\sum_{\mathbf{r},\sigma}(c_{\mathbf{r}+\mathbf{d},\sigma}^\dagger c_{\mathbf{r},\sigma} - c_{\mathbf{r},\sigma}^\dagger c_{\mathbf{r}+\mathbf{d},\sigma}) = \frac{2}{V}\sum_{\mathbf{k},\sigma}\sin(\mathbf{k}\cdot\mathbf{d})\, n_{\mathbf{k}\sigma},$$
while the **physical** hopping current entering `#8932` is $j_d = t_d \tilde{j}_d$ ($t_x=t_y=t$, $t_+=t_-=t'$), with transport current $I_x = j_x + j_+ + j_- = \frac{1}{V}\sum_{\mathbf{k},\sigma}\partial_{k_x}\varepsilon(\mathbf{k})\,n_{\mathbf{k}\sigma}$ and $I_y = j_y + j_+ - j_- = \frac{1}{V}\sum_{\mathbf{k},\sigma}\partial_{k_y}\varepsilon(\mathbf{k})\,n_{\mathbf{k}\sigma}$.

---

## Theorem 1 · $D_{4h}\times\{1,\mathcal{T}\}$ Classification, Unweighted Eq. (34) Space, Flux/Toroidal Geometry, and Orthogonal $E_u^-$ Form Factor

*(Verified symbolically in SymPy 1.14.0 and to 80 dps in `python-flint` 0.9.0 Arb; `scripts/prove_theorem_1.py`, `data/results_t1.json`.)*

1. **Exact $D_{4h}$ decomposition.** Because every uniform ($\mathbf{q}=0$) directed bond current reverses sign under inversion $\mathcal{I}$ and time reversal $\mathcal{T}$, character decomposition over all 10 conjugacy classes of $D_{4h}$ (order 16) yields:
   - axial $(x, y)$: $1\cdot E_u^-$;
   - diagonal $(+, -)$: $1\cdot E_u^-$;
   - axial + diagonal (4D): $2\cdot E_u^-$;
   - axial + diagonal + third-neighbor $(2x, 2y)$ (6D): $3\cdot E_u^-$.
   All uniform single-bond currents are $\mathcal{I}$-odd, $\mathcal{T}$-odd, and $\mathcal{IT}$-even. Neither $A_{2g}^-$ (uniform orbital ferromagnet) nor $B_{1g}^-$ (Varma $\Theta_{\mathrm{I}}$) appears.

2. **Surviving subspace and unweighted Eq. (34) $t'\to 0$ loophole.** Imposing $I_x = I_y = 0$ leaves the 2D subspace $(j_x, j_y, j_+, j_-) = (-p-m, -p+m, p, m)$ with Euclidean norm $\sqrt{3(p^2+m^2)}$ and orthogonal projector $P_\perp = I_4 - M^\top (M M^\top)^{-1} M$ (rank 2, eigenvalues $\{0,0,1,1\}$). At $t'=0$, $I_x = t\tilde{j}_x$ contains no $\tilde{j}_\pm$, so Peierls twists bound $\langle \tilde{j}_x^2\rangle \le C/(t^2 V)$ while leaving unweighted Eq. (34) coherences $\tilde{j}_\pm$ unconstrained.

3. **Zero square-plaquette flux, opposite triangular fluxes, and exact toroidal moment.** For any $\mathbf{q}=0$ bond-current field, circulation around a square plaquette vanishes identically: $\Phi_\square = j_x + j_y - j_x - j_y \equiv 0$ (contrast DDW at $\mathbf{Q}=(\pi,\pi)$, which gives $\Phi_\square^{\mathrm{DDW}} = 4J_0$). Partitioning the unit cell along $\mathbf{d}_+$ gives opposite triangular circulations $\Phi_{T_1} = -3p$, $\Phi_{T_2} = +3p$ (and $\Phi_{T_3}=-3m, \Phi_{T_4}=+3m$ along $\mathbf{d}_-$). The uniform magnetic dipole cancels identically ($\mathbf{M}_{\mathrm{cell}} = 0$), while the pair of opposite-flux triangles carries an origin-independent **toroidal (anapole) dipole moment**
   $$\mathbf{T} = \frac{1}{2}\sum_{\triangle} \mathbf{r}_\triangle \times \mathbf{m}_\triangle = \left(\frac{p+m}{12},\; \frac{p-m}{12},\; 0\right) = \left(-\frac{j_x}{12},\; -\frac{j_y}{12},\; 0\right),$$
   transforming under $C_4: (p,m)\mapsto(m,-p)$ as $(-T_y, T_x)$, identically to Varma $\Theta_{\mathrm{II}}$ in a three-band $\mathrm{CuO}_2$ cell ($\mathbf{T}_{\Theta_{\mathrm{II}}} = (I_v/48, -I_v/48, 0)$, irrep $E_u^-$).

4. **Unique BZ-orthogonal $E_u^-$ form factor.** Under the flat BZ inner product $\langle f, g\rangle_{\mathrm{BZ}} = \int \frac{d^2k}{(2\pi)^2} f(\mathbf{k})g(\mathbf{k})$, $\tilde{j}_x = 2\sin k_x$ and $\tilde{j}_+ + \tilde{j}_- = 4\sin k_x\cos k_y$ are strictly orthogonal (norms $2$ and $4$). The unique partner orthogonal to $I_x = 2t\sin k_x + 4t'\sin k_x\cos k_y$ is
   $$O_x^\perp = 2t'\tilde{j}_x - t(\tilde{j}_+ + \tilde{j}_-) = 4(t'\sin k_x - t\sin k_x\cos k_y), \qquad \langle (O_x^\perp)^2\rangle_{\mathrm{BZ}} = 4(t^2 + 2t'^2).$$
   At $t'/t = -0.3$, $\langle I_x^2\rangle_{\mathrm{BZ}} = 2.36$ and $\langle (O_x^\perp)^2\rangle_{\mathrm{BZ}} = 4.72$. Small-$k_F$ expansion shows $\sin k_x\cos k_y$ carries an $l=3$ harmonic $+k_F^3/12$ of opposite sign and double magnitude relative to $\sin k_x$'s $-k_F^3/24$; thus $O_x^\perp$ retains nonzero $l=3$ content ($-k_F^3 t/3$) even at $t'=0$.

---

## Theorem 2 · Standard Fluctuation Inequalities vs `#8932`, Ward-Identity Mapping, Pure-$U$ RPA No-Go, and Nonlocal Fock Kernel

*(Verified symbolically in SymPy 1.14.0 and 80-dps Arb; `scripts/prove_theorem_2.py`, `data/results_t2.json`.)*

1. **Exact Falk–Bruch and $T=0$ Cauchy–Schwarz bounds.** Because $(1+x^2/3)\sinh x - x\cosh x = \sum_{n=2}^\infty \frac{4n(n-1)}{3(2n+1)!} x^{2n+1} > 0$ for all $x>0$, we have $x\coth x < 1 + x^2/3$ strictly everywhere on $(0,\infty)$ (tail certificate $6/(e^6-1) = 0.01491 < 0.25$ for $x\ge 3$). Applying this to the Lehmann representation of $I_x$ (including the degenerate $\omega=0$ Drude weight $D_0$) yields, for every $\beta > 0$,
   $$\langle I_x^2\rangle \le \frac{1}{\beta}\chi_{I_x I_x}^T + \frac{\beta}{12}\langle [I_x,[H,I_x]]\rangle.$$
   *(Note: an initial factor-of-2 error $\beta/24$ in the draft was caught directly by our exact `8A` canonical-trace verification in Theorem 4 and corrected to $\beta/12$.)* In the $T\to 0$ limit (when $D_0 = 0$), Cauchy–Schwarz gives $\langle I_x^2\rangle \le \frac{1}{2}\sqrt{\chi_{I_x I_x}^T\langle[I_x,[H,I_x]]\rangle}$. For the one-band $t$-$t'$-$U$ model, $[I_x, H_0] = 0$ and the exact double-commutator norm bound is
   $$\|[I_x,[H,I_x]]\| \le \frac{D_U}{V}, \qquad D_U = 64|U|(|t|+2|t'|)^2.$$
   From Peierls curvature $F''(0) = \langle -K_x^{\mathrm{kin}}\rangle - V^2\chi_{I_x I_x}^T$, whenever $F''(0)\ge 0$ (diamagnetic stability), $\chi_{I_x I_x}^T \le B/V$ with $B = 2(|t|+2|t'|)$, giving
   $$\langle I_x^2\rangle \le \frac{2\sqrt{|U|}\, B^{3/2}}{V}\quad (T=0).$$

2. **Direct comparison with `#8932`.** At $(t=1, t'=0.3, U=8)$ ($B=3.2$, $D_U=1310.72$, $A=B+1=4.2$):
   - `#8932` Gaussian-twist $T=0$ bound: $C_{8932}V = 872.475$;
   - Theorem 2 Cauchy–Schwarz $T=0$ bound (assuming $F''(0)\ge 0$): $C_{\mathrm{CS}}V = 32.382$ (**`26.94x` tighter**);
   - At $U=0$: $C_{\mathrm{CS}} = 0$ identically, whereas $C_{8932}V = 870.499$.
   - **Paramagnetic caveat:** On finite tori with $F''(0) < 0$ (explicitly observed in `8A` at $\beta=0.5, 1.0$), replacing $\chi^T$ by $B/V$ is invalid without an independent lower bound on $F''(0)$, whereas `#8932`'s twist bound uses global minimality $F(2\pi m/L)\ge F(0)$ and remains valid unconditionally.

3. **Comparison with Kiselev et al. (`1611.01442`) and Wu–Klein–Chubukov (`1801.06571`).** Directly addressing the gap flagged in `#8932`'s check report:
   - Kiselev et al.'s 3D spin-Pomeranchuk parameter maps to WKC's normalized 2D parameter as $F_{1a} = 3 F_{1s}$ (thresholds $-3$ vs $-1$).
   - With $m^*/m = 1 + F_1^c$, $Z\Lambda_1^c = 1$, $\chi_{1,\mathrm{inc}}^c = 0$, $Z\Lambda_1^s = (1+F_1^s)/(1+F_1^c)$, and $\chi_{1,\mathrm{inc}}^s = \chi_0(F_1^c-F_1^s)/(1+F_1^c)$, SymPy verifies that the Pomeranchuk pole $(1+F_1^s)^{-1}$ cancels identically: $\chi_{1,\mathrm{tot}}^s = \chi_{1,\mathrm{tot}}^c = \chi_0$.
   - On a lattice, Umklapp destroys momentum conservation; Bloch's theorem and `#8932` suppress only the transport current $\mathbf{I}$, **not** the orthogonal $E_u^-$ form factor $O_x^\perp$, whose high-energy vertex is exempt from the $l=1$ Ward identity.

4. **Pure-$U$ RPA vanishing theorem and nonlocal Fock kernel.** Because bare on-site $U$ gives a $\mathbf{k},\mathbf{p}$-independent vertex $\Gamma_0^{c,s} = \pm U/2$, every bubble chain in RPA remains $\mathbf{k},\mathbf{p}$-independent, so $\langle g_{E_u^-}|\Gamma_{\mathrm{RPA}}|g'_{E_u^-}\rangle \equiv 0$ to all orders in RPA (and Hartree–Fock cannot break $E_u^-$ at $V=0$). In contrast, repulsive $V_{nn}, V_{nnn}>0$ produce separable attractive Fock exchange $-V(\mathbf{k}-\mathbf{p})$ with projections $-2V_{nn}$ (axial $E_u^-$), $-4V_{nnn}$ (diagonal $E_u^-$), and $-V_{nn}$ ($B_{1g}$ nematic), yielding MF bond-current energy $-(V_{nn}/4)J^2 < 0$.

---

## Theorem 3 · Converged 2D BZ $\mathcal{O}(U^2)$ Couplings and Extended-Hubbard $V_{nn}/V_{nnn}$ Thresholds

*(Computed via composite Gauss–Legendre imaginary-time quadrature + 2D FFT convolutions; `scripts/prove_theorem_3.py`, `data/results_t3.json`.)*

1. **ED-verified $\mathcal{O}(U^2)$ vertex signs.** Finite-difference Rayleigh–Schrödinger Hessians $\delta^2 E^{(2)}/\delta n_{\mathbf{k}\sigma}\delta n_{\mathbf{p}\sigma'}$ (cross-checked against exact 4-site Hubbard momentum-space ED) establish:
   $$f_{\uparrow\uparrow}^{(2)} = +U^2\chi_{\mathrm{ph}}(\mathbf{k}-\mathbf{p}),\qquad f_{\uparrow\downarrow}^{(2)} = +U^2\big[\chi_{\mathrm{ph}}(\mathbf{k}-\mathbf{p}) - \chi_{\mathrm{pp}}(\mathbf{k}+\mathbf{p})\big],$$
   giving $\Gamma_c^{(2)} = +U^2[2\chi_{\mathrm{ph}}(\mathbf{k}-\mathbf{p}) - \chi_{\mathrm{pp}}(\mathbf{k}+\mathbf{p})]$ and $\Gamma_s^{(2)} = +U^2\chi_{\mathrm{pp}}(\mathbf{k}+\mathbf{p})$ (`uu_err = 1.25e-10`, `ud_err = 4.18e-11`). *(An initial sign error in $f_{\uparrow\uparrow}^{(2)}$ was caught immediately by this self-test.)*

2. **Mesh convergence ($t'=-0.25, p=0.15, T=0.05t$).**

| $N_k$ | $\chi_{\mathrm{AFM}}^{(0)}$ | $F_2^c(O_x^\perp)/U^2$ | $F_2^s(O_x^\perp)/U^2$ | $F_2^c(B_{1g})/U^2$ | $F_2^{\mathrm{sc}}(d)/U^2$ |
|---:|---:|---:|---:|---:|---:|
| 24 | 0.49327 | +0.01522 | -0.00815 | -0.05108 | -0.02898 |
| 36 | 0.49533 | +0.01505 | -0.00806 | -0.04662 | -0.02861 |
| 48 | 0.49398 | +0.01483 | -0.00801 | -0.04590 | -0.02845 |
| 64 | 0.49406 | +0.01488 | -0.00803 | -0.04594 | -0.02842 |

   Difference $48\to 64$: $\Delta\chi_{\mathrm{AFM}}/\chi_{\mathrm{AFM}} = 1.63\times 10^{-4}$, $|\Delta F_2^c| = 5.14\times 10^{-5}$, $|\Delta F_2^s| = 2.15\times 10^{-5}$.

3. **Cuprate sweep ($N_k=48, T=0.05t$, 20 points: $t'/t\in\{-0.35,-0.25,-0.15,0,0.15\}$, $p\in\{0.05,0.125,0.20,0.30\}$).**
   - **Charge $E_u^-$ ($O_x^\perp$, FS-orthogonalized to $v_x$) is strictly repulsive at all 20 points:** $F_2^c/U^2 \in [+0.00240, +0.02182]$ (min at $(0.15, 0.30)$, max at $(-0.35, 0.30)$).
   - **Spin $E_u^-$ is weakly attractive:** min $F_2^s/U^2 = -0.01377$ at $(-0.35, 0.30)$ (naive threshold $U/t \approx 8.5$, outside weak coupling), and far weaker than $B_{1g}$ nematic ($-0.05964$) and $d_{x^2-y^2}$ pairing ($-0.03576$), and $\mathcal{O}(U)$ AFM.
   - **Extended-Hubbard MF thresholds (representative $t'=-0.25, T=0.05t$):**

| $p$ | $N_F$ | $F_2^c(O_x^\perp)/U^2$ | $F_2^s(O_x^\perp)/U^2$ | $F_2^c(B_{1g})/U^2$ | $F_2^{\mathrm{sc}}(d)/U^2$ | $V_{nn}^{\mathrm{CDW}}$ | $V_{nn}^{B_{1g}}$ | $V_{nn}^{\mathrm{DDW}}$ | $V_{nn}^{E_u^-,\mathrm{ax}}$ | $V_{nnn}^{E_u^-,\mathrm{dg}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.050 | 0.2134 | +0.0078 | -0.0056 | -0.0277 | -0.0268 | 0.275 | 2.270 | 2.526 | 4.937 | 7.227 |
| 0.125 | 0.2662 | +0.0126 | -0.0074 | -0.0404 | -0.0286 | 0.257 | 1.602 | 2.948 | 4.681 | 6.309 |
| 0.200 | 0.3362 | +0.0190 | -0.0095 | -0.0525 | -0.0263 | 0.270 | 1.187 | 3.541 | 4.179 | 5.395 |
| 0.300 | 0.2865 | +0.0169 | -0.0105 | -0.0322 | -0.0177 | 0.491 | 1.567 | 4.770 | 4.234 | 4.573 |

   Across all 20 points, $V_{nn}^{E_u^-,\mathrm{ax}}/V_{nn}^{\mathrm{CDW}} \ge 7.731$; at heavy overdoping $p=0.30$, $V_{nn}^{E_u^-,\mathrm{ax}}$ dips slightly below $V_{nn}^{\mathrm{DDW}}$ (min ratio $0.739$ at $t'=-0.35$) and $V_{nn}^{B_{1g}}$ (min ratio $0.849$ at $t'=+0.15$), while remaining $\gg V_{nn}^{\mathrm{CDW}}$. At $T=0.10t$, $(t'=-0.25, p=0.125)$ gives $F_2^c = +0.01116$, $F_2^s = -0.00579$, $V_{nn}^{E_u^-,\mathrm{ax}} = 4.558t$.

---

## Theorem 4 · Exact Lanczos ED Atlas (`8A`, `10A`, `12B`, `Cu4O8`) and Finite-$T$ Verification

*(Zero-dependency ISO C++17 `src/hubbard_ed_xc.cpp` compiled with `-std=c++17 -O2 -Wall -Wextra -Werror`; cross-checked by independent SciPy sparse ED in `scripts/prove_theorem_4.py`; `max_lanczos_res = 9.23e-11` across `51` `8A`/`10A` runs + `11` `Cu4O8` runs + `3` `12B` runs.)*

1. **Cluster geometries.**
   - `8A` ($\mathbf{T}_1=(2,2), \mathbf{T}_2=(2,-2)$): $C_4$, bipartite, contains $(\pi,\pi)$; diagonal edges have multiplicity 2 so under PBC $\sin(k_x\pm k_y)\equiv 0$ identically (testing only the axial term, while APBC unlocks diagonals).
   - `10A` ($\mathbf{T}_1=(3,1), \mathbf{T}_2=(-1,3)$): $C_4$, bipartite, contains $(\pi,\pi)$, **simple graph** (multiplicity 1 for all NN and NNN bonds).
   - `12B` ($\mathbf{T}_1=(3,1), \mathbf{T}_2=(0,4)$): bipartite, contains $(\pi,\pi)$, **simple graph** ($C_2$ only; `dim = 627,264` at $p=1/6$, cold-start Slurm job `64203216`).
   - `Cu4O8` ($2\times 2$ unit cells, 12 orbitals, $C_4$, hole representation): lowest non-interacting hole band minimum verified at $(\pi,\pi)$ ($E(\pi,\pi)=-2.1545 < E(\pi,0)=-1.6986 < E(0,0)=0$).

2. **Independent SciPy vs C++17 cross-checks, degeneracy audit, and TRS symmetry check (all 9 cross-checks + 18 degeneracy-audit cases + 30-row cold-start audit pass).**
   - `8A (3,3) U=0 PBC` (`deg=1`), `8A (3,3) U=8 PBC` (`deg=1`), `8A (3,3) U=8 APBC` (`deg=3`, $S=1$ triplet), `10A (4,4) U=8 PBC` (`deg=4`), and `Cu4O8` (`nonint`, `std`, `Vpd=3` at $p=0.25$) match C++17 to $|\Delta E_0| \le 4.94\times 10^{-12}$ and $|\Delta\chi(0.02)| \le 1.15\times 10^{-10}$, with $VO_x^2$ bracketed inside $P_0 O_x^2 P_0$ on degenerate multiplets.
   - Two explicit cold-start `h=0.10` level-crossing cross-checks (`10A APBC_xy U=8`: `2.56711`; `10A APBC_x U=8 Vnn=3`: `1.58125`) plus `Cu4O8 kung_std_p25` `h=0.10` (`1.75003`) agree with independent SciPy `eigsh(k=4)` to $|\Delta\chi(0.10)| \le 7.51\times 10^{-12}$ (and a standalone 30-row cold-start SciPy audit `64203217` confirms all `8A`/`10A`/`Cu4O8` `h=0.02, 0.10` and `10A` triangular-flux energies to $|\Delta\chi| \le 8.34\times 10^{-10}$).
   - Additional `18`-case `audit_degeneracy_and_splitting` independently checks `gs_deg`, exact gap, and $\alpha = \lambda_{\max}(P_0 O P_0)$ across `10A PBC` (`U=0,4,8`, `Vnn=0..3`), `10A APBC_x` (`U=0,8`, `Vnn=0..3`), `10A APBC_xy` (`U=8`), and `6` `Cu4O8` cases. *(Note: in `src/hubbard_ed_xc.cpp`, `gap_E1` uses full reorthogonalization only for `dim <= 6000`; SciPy `eigsh(k=8)` supplies converged gaps for `10A` and `Cu4O8`.)*

3. **Exact finite-$T$ canonical-trace check of Theorem 2 on `8A` ($p=0.25, t'=-0.3$, 8 translation sectors).**

| $U$ | $\beta$ | $\langle I_x^2\rangle$ | $\chi_{I_x}^T$ | $\langle[I_x,[H,I_x]]\rangle$ | $F''(0)$ | FB RHS | FB/$\langle I_x^2\rangle$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.5 | $1.257\times 10^{-1}$ | 0.06283 | 0 | -0.7258 | $1.257\times 10^{-1}$ | 1.000 |
| 0 | 4.0 | $7.788\times 10^{-3}$ | 0.03115 | 0 | +4.2561 | $7.788\times 10^{-3}$ | 1.000 |
| 4 | 0.5 | $1.271\times 10^{-1}$ | 0.05624 | 0.3849 | -0.5240 | $1.285\times 10^{-1}$ | 1.011 |
| 4 | 1.0 | $1.132\times 10^{-1}$ | 0.08350 | 0.4548 | -1.6112 | $1.214\times 10^{-1}$ | 1.072 |
| 4 | 16.0 | $4.444\times 10^{-2}$ | 0.02600 | 0.3388 | +3.8291 | $4.533\times 10^{-1}$ | 10.201 |
| 8 | 0.5 | $1.289\times 10^{-1}$ | 0.04604 | 1.1079 | -0.2188 | $1.383\times 10^{-1}$ | 1.073 |
| 8 | 16.0 | $6.755\times 10^{-2}$ | 0.03098 | 0.7643 | +2.9094 | $1.021\times 10^{0}$ | 15.115 |

   All 18 `(U, beta)` points satisfy $\langle I_x^2\rangle \le \beta^{-1}\chi^T + \frac{\beta}{12}\langle[I_x,[H,I_x]]\rangle$, exact `D_U/V` commutator bounds (`81.92`, `163.84`), and the all-$T$ and $T\to 0$ CS bounds. Notice the real high-$T$ paramagnetic sign flip $F''(0) < 0$ at $\beta=0.5, 1.0$, validating our caveat comparing against `#8932`.

4. **One-band $t$-$t'$-$U$ and $t$-$t'$-$U$-$V$ finite-field diagnostics ($t=1, t'=-0.3$; cold-started after round-2 review).**
   - **Cold-start solver fix (round-2 review):** `src/hubbard_ed_xc.cpp` now cold-starts every finite-field (`field_chi`, `cu_field`) and triangular-flux (`flux_dE`) Lanczos solve from a **fresh independent random complex vector** (`nullptr`, distinct deterministic seeds for $+h$ and $-h$, `max_steps=90`, `tol=1e-10`), never warm-starting from `&res0.psi0`. This eliminates symmetry-sector trapping across finite-$h$ level crossings, correcting `10A APBC_xy U=8` ($\chi_{\mathrm{fd}}(0.10): 1.0181 \to 2.5671$, `ratio: 0.740 -> 0.294`), `10A APBC_x U=8 Vnn=3` ($\chi_{\mathrm{fd}}(0.10): 0.0689 \to 1.5812$, `ratio: 1.000 -> 0.044`), `Cu4O8 kung_std_p25` (`1.4464 -> 1.7500`, `ratio: 0.984 -> 0.813`), and `Cu4O8 kung_Up0_p25` (`1.2737 -> 1.3730`, `ratio: 0.999 -> 0.927`), plus small-gap `chi_ddw`/`chi_nem`/`chi_jp`/`dE_phi` entries on `8A (4,3) PBC tp=+0.2 U=8` and `10A PBC Vnn=3`.
   - **Time-reversal symmetry identity (replaces withdrawn order-parameter wording):** Because $H_0$ is real symmetric with real boundary conditions (PBC/APBC) and every current operator $O \in \{I_x, O_x^\perp, \tilde{j}_+, J_{\mathrm{DDW}}, \Theta_{\mathrm{II}}\}$ is purely imaginary Hermitian ($O^* = -O$), $H(-h) = H_0 + hVO = H(h)^*$ and therefore $E_0(-h) \equiv E_0(h)$ identically on every finite cluster regardless of whether spontaneous order exists in the thermodynamic limit. With independent random seeds on $+h$ and $-h$, `trs_asym(h) = -(E(+h)-E(-h))/(2Vh)` (formerly mislabeled `ord`) is strictly a **TRS & sector-crossing residual check** ($\max \le 1.78\times 10^{-11}$ on `8A`/`10A` at $h=0.02$; $\le 2.06\times 10^{-12}$ at $h=0.10$ except `1.31e-8` on `8A (4,3) PBC tp=+0.2 U=8`; $\le 5.67\times 10^{-11}$ on `12B`), **not** evidence for zero spontaneous or zero pinned-field order. We instead report the true Hellmann–Feynman finite-field expectation value $\langle O_x^\perp\rangle_h = \langle\psi_0(+h)|O_x^\perp|\psi_0(+h)\rangle$ (`hf_Ox_h002`, `hf_Ox_h010`), which jumps discontinuously across level crossings (`0.3647` on `10A APBC_xy U=8` and `0.3726` on `10A APBC_x U=8 Vnn=3` at $h=0.10$).
   - **Open-shell / degenerate first-order splitting vs closed-shell static susceptibility & level crossings:** The finite-difference second quotient $\chi_{\mathrm{fd}}(h) = -(E(+h)-2E(0)+E(-h))/(Vh^2)$ equals the static susceptibility $\chi^{(2)}$ only on a non-degenerate gapped state without a crossing ($\chi_{\mathrm{fd}}(0.02)/\chi_{\mathrm{fd}}(0.10) \approx 1$). When the GS manifold is degenerate with $\alpha = \lambda_{\max}(P_0 O_x^\perp P_0) > 0$, $\chi_{\mathrm{fd}}(h) = 2\alpha/|h| + \chi^{(2)} + \mathcal{O}(h)$ diverges as $1/h$; when a distinct symmetry sector crosses below before $h=0.10$, $\chi_{\mathrm{fd}}(0.10)$ jumps sharply (`ratio < 0.95`):

| Cluster / BC | $U$ | $V_{nn}$ | `deg` | gap above GS | $\alpha = \lambda_{\max}(P_0 O_x^\perp P_0)$ | $\chi_{\mathrm{fd}}(0.02)$ | $\chi_{\mathrm{fd}}(0.10)$ | ratio | $\langle O_x^\perp\rangle_{0.02}/0.02$ | Regime |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `10A PBC` | 0 | 0 | 16 (exact) | 1.500 | 0.8438 | 84.38 | 16.88 | 5.000 | 42.19 | degenerate split (`2a/h = 84.38`) |
| `10A PBC` | 4 | 0 | 4 | 0.128 | 0.2835 | 36.65 | 10.09 | 3.631 | 20.68 | degenerate split (`2a/h = 28.35`) |
| `10A PBC` | 8 | 0 | 4 | 0.020 | 0.1680 | 19.47 | 5.771 | 3.373 | 11.04 | degenerate split (`2a/h = 16.80`) |
| `10A PBC` | 8 | 1 | 4 | 0.122 | 0.1852 | 21.51 | 6.254 | 3.438 | 12.15 | degenerate split (`2a/h = 18.52`) |
| `10A PBC` | 8 | 2 | 3 | 0.132 | 0.0425 | 28.49 | 7.648 | 3.725 | 15.72 | degenerate split + low-gap mixing |
| `10A PBC` | 8 | 3 | 1 | 0.0059 | 0 | 42.68 | 9.845 | 4.336 | 23.46 | quasi-degenerate nonlinear |
| `10A APBC_x` | 0 | 0 | 1 | 1.397 | 0 | 0 | 0 | — | 0 | closed-shell non-deg |
| `10A APBC_x` | 8 | 0 | 1 | 0.620 | 0 | 0.4913 | 0.4951 | 0.992 | 0.4915 | closed-shell quadratic |
| `10A APBC_x` | 8 | 1 | 1 | 0.717 | 0 | 0.4553 | 0.4592 | 0.992 | 0.4555 | closed-shell quadratic |
| `10A APBC_x` | 8 | 2 | 1 | 0.849 | 0 | 0.3356 | 0.3395 | 0.988 | 0.3357 | closed-shell quadratic |
| `10A APBC_x` | 8 | 3 | 1 | 0.0089 | 0 | 0.0689 | **1.5812** | **0.044** | 0.0689 | **level crossing by `h=0.10`** (`hf010=0.3726`) |
| `10A APBC_xy` | 8 | 0 | 1 | 0.0371 | 0 | 0.7539 | **2.5671** | **0.294** | 0.7655 | **level crossing by `h=0.10`** (`hf010=0.3647`) |

   - **Closed-shell $U=0 \to U=8$ comparison (withdraws `'U suppresses'` claim):** Because $O_x^\perp$ commutes with $H_0$, on every non-degenerate closed-shell Fermi sea at $U=0$ we have $O_x^\perp|\psi_0\rangle = 0$ and $\chi_{O_x^\perp} \equiv 0$ identically. Turning on pure on-site $U=8$ **increases** $\chi_{O_x^\perp}(0.02)$ from $0$ to modest finite values: `0.0892` (`8A PBC`, `ratio=0.998`, $\chi_{\mathrm{DDW}}/\chi_{O_x^\perp} = 4.03$), `0.4913` (`10A APBC_x`, `ratio=0.992`, $\chi_{\mathrm{DDW}}/\chi_{O_x^\perp} = 5.36$), `0.7539` (`10A APBC_xy`, quadratic locally at `h=0.02` with crossing by `h=0.10`: `2.5671`, `ratio=0.294`; $\chi_{\mathrm{DDW}}/\chi_{O_x^\perp}(0.02) = 3.40$), and `0.3758` (`12B PBC`, `ratio=0.988`, $\chi_{\mathrm{DDW}}/\chi_{O_x^\perp} = 6.36$); open-shell-at-$U=0$ `12B APBC_xy` at $U=8$ gives `1.5743` (`ratio=0.990`, $\chi_{\mathrm{DDW}}/\chi_{O_x^\perp} = 1.36$).
   - **Closed-shell $V_{nn}$ scans (replaces degenerate `10A PBC` `Vnn` claim):** On the **degenerate/quasi-degenerate** `10A (4,4) PBC` cluster, `19.47 -> 42.68` (`ratio = 3.37 -> 4.34`) reflects level splitting and low-gap mixing. On the **non-degenerate, simple-graph** `10A (4,4) APBC_x` cluster ($U=8$), the local $h=0.02$ susceptibility $\chi_{O_x^\perp}(0.02)$ decreases monotonically (`0.4913 -> 0.4553 -> 0.3356 -> 0.0689`, while `Vnn=0,1,2` stay quadratic with `ratio = 0.988–0.992` and `Vnn=3` has a `gap=0.0089` level crossing by $h=0.10$ giving $\chi_{\mathrm{fd}}(0.10)=1.5812$, `ratio=0.044`) as CDW competition takes over ($S_{\mathrm{AFM}}: 1.129 \to 0.160$). Duplicate-diagonal-bond `8A (3,3) PBC` ($U=8$) shows a modest non-monotonic bump (`0.0892 -> 0.1013 -> 0.1370 -> 0.0886 -> 0.0517` for $V_{nn}=0\dots 4$, `ratio = 0.995–1.000`).
   - **Triangular flux response:** Open-shell `10A (4,4) PBC` exhibits linear-in-$|\Phi|$ splitting (`dE(0.1)/V = -0.0112, -0.0044, -0.0023` at $U=0,4,8$; `-0.00850` at `Vnn=3`). On closed-shell runs, `10A APBC_x` shows positive quadratic stiffness (`+6.00e-4` at $U=0$, `+4.27e-4` at $U=8$, `+4.29e-4`..`+4.69e-4` for $V_{nn}=1\dots 3$), `12B APBC_xy U=8` gives `+2.02e-4`, whereas closed-shell `10A APBC_xy U=0` (`-6.00e-4`) and `12B PBC` (`-5.00e-4` at $U=0$, `-3.06e-4` at $U=8$) already exhibit negative quadratic band-structure curvature without interactions.

5. **Three-band `Cu4O8` Emery comparison (Kung et al. `arXiv:1408.6231` parameters, eV).** Nine of the 11 runs remain quadratic through $h=0.10$ ($\chi_{\Theta_{\mathrm{II}}}(0.02)/\chi_{\Theta_{\mathrm{II}}}(0.10) \in [0.995, 1.039]$), while **`kung_std_p25`** (`gap=0.0125`, $\chi_{\mathrm{fd}}(0.10)=1.7500$, `ratio=0.813`, `hf010=0.2329`) and **`kung_Up0_p25`** ($\chi_{\mathrm{fd}}(0.10)=1.3730$, `ratio=0.927`, `hf010=0.2784`) undergo **symmetry-sector level crossings before $h=0.10$** (caught by cold-start!). All 6 SciPy-audited cases have exact $\alpha = \lambda_{\max}(P_0 \Theta_{\mathrm{II}} P_0) = 0$ (including the two `deg=2` doublets `kung_nonint_p25` and `kung_Vpd3_p25`), and true Hellmann–Feynman $\langle\Theta_{\mathrm{II}}\rangle_{0.02} = 0.0153\text{–}0.0508$ matches $\chi_{\Theta_{\mathrm{II}}}(0.02)\cdot 0.02$ to $< 0.2\%$.
   - Standard $p=0$ (`n_p=0.184, S_dd=1.878, deg=1`): $C_{OO}(0,0)=0.077$, $C_{OO}(1,1)=0.003$ (`26x` decay in 1 unit cell), $\chi_{\Theta_{\mathrm{II}}}=1.020$ (`ratio=1.000`, quadratic).
   - Standard $p=0.25$ (`n_p=0.449, S_dd=1.608, deg=1, gap=0.0125`): $C_{OO}(0,0)=0.169$, $C_{OO}(1,1)=0.003$ (`56x` decay), $\chi_{\Theta_{\mathrm{II}}}(0.02)=1.423$, $\chi_{\mathrm{fd}}(0.10)=1.750$ (`ratio=0.813`, **level crossing by `h=0.10`**, $\langle\Theta_{\mathrm{II}}\rangle_{0.02}=0.0285$).
   - $\Delta=0, p=0.25$ (`deg=1`): $\chi_{\Theta_{\mathrm{II}}}(0.02)$ rises to $2.543$ (`1.79x`, `ratio=1.039`, quadratic) and $C_{OO}(0,0)$ to $0.302$, but $S_{dd}$ collapses ($1.608\to 0.399$) and $C_{OO}(1,1)=0.002$ (`151x` decay).
   - $U_p=0, p=0.25$: local $C_{OO}(0,0)$ rises $+8.3\%$ ($0.169\to 0.183$), matching Kung et al.'s `5–10%` printed trend; $\chi_{\Theta_{\mathrm{II}}}(0.02)=1.272$, $\chi_{\mathrm{fd}}(0.10)=1.373$ (`ratio=0.927`, **level crossing by `h=0.10`**).
   - $t_{pp}=1.30, p=0.25$ (`deg=1`): local $C_{OO}(0,0)$ jumps `6.2x` to $1.055$, yet $C_{OO}(1,1)=0.009$ (`117x` decay; `ratio=1.006`, quadratic).
   - Across all 11 `Cu4O8` runs, the TRS residual check satisfies $\max|\mathrm{trs\_asym}_{\Theta_{\mathrm{II}}}(0.02)| = 4.33\times 10^{-13}$ ($\le 1.64\times 10^{-13}$ at $h=0.10$), verifying $H(-h)=H(h)^*$ solver symmetry (not an order-parameter test).

---

## Theorem 5 · Dynamic Primary-Source Audit (`data/audit_report.json`)

Strictly partitioned into `10` `checked_by_calculation` entries (`3` programmatically flagged, zero hardcoded verification booleans) and `17` `manual_reading_only` entries:
- **`AUD-01` (flagged, 15.3%):** Kung et al. (`1408.6231v2`, p. 5) exact Biot–Savart calculation $\langle j^2\rangle < 5\times 10^{-4}\,(\mathrm{eV}/\hbar)^2$, $d_{\mathrm{CuO}}=1.9\,\text{\AA}$ gives $2|\mu_\triangle| = 0.02119\,\mu_B$ (vs rounded `~0.025 mu_B`, i.e., `4.72x` below `0.1 mu_B`).
- **`AUD-03` (flagged, catalogue staleness +17 days):** `arXiv:2612.37778` (Z. Han & S. Sachdev, **22 Dec 2026**) appeared 17 days after PC-2029's `Last checked: 2026-12-05`. Its `FL*` saddle point in an $SU(2)\times SU(2)$ gauge–matter ancilla model develops uniform $T,I,C_4$-breaking bond currents (`161/408 = 39.46%` in Fig. 3(a), `97/327 = 29.66%` in Fig. 2(b), `48/124 = 38.71%` in Fig. 2(c), `0/116` in Fig. 2(a)) and `FL*+2-DW(j)` period-2 current density waves. Because the Hubbard-to-ancilla connection is explicitly uncontrolled, PC-2029 remains open.
- **`AUD-07` (flagged, 26.94x):** `#8932`'s $T=0$ twist constant vs Theorem 2's $C_{\mathrm{CS}}$ at $(t=1, t'=0.3, U=8)$ (when $F''(0)\ge 0$).
- Unflagged calculated checks verify Kung et al. Fig. 5 decay ratio (`9750x`), Kiselev Eq. (A6) cancellation, WKC Eqs. (7)–(9) pole cancellation, Arovas Eq. (34) norm `4.72`, Thomale & Greiter `5 meV/link` $\to 0.00474\,\mu_B$, and `#8932` Eq. (1) norm ratio $\sqrt{3}$.

---

## Honest Limitations

- Small periodic clusters (`8A`, `10A`, `12B`, `Cu4O8`) with real time-reversal-symmetric $H_0$ cannot prove the absence of spontaneous TRSB order in the thermodynamic limit (in particular, $-(E(+h)-E(-h))/(2Vh)\equiv 0$ identically for purely imaginary current operators), nor rule out a weak order parameter or small energy scale ($< 5\text{–}10\,\mathrm{meV}$) accessible only to converged 2D DMRG / iPEPS / QMC at $N\gg 16$.
- `8A` has duplicate diagonal bonds ($\sin(k_x\pm k_y)=0$ under PBC); `12B` lacks $C_4$ symmetry; `10A (4,4) PBC` (`U=0,4,8`, `Vnn=0..2`) and `8A (3,3) APBC` have exact ground-state degeneracies (and `10A (4,4) PBC U=8 Vnn=3` has a quasi-degenerate `0.0059` gap) so their finite-difference $\chi_{\mathrm{fd}}(h)$ reflects first-order splitting or low-gap mixing rather than linear-response susceptibility; `Cu4O8` has only $2\times 2$ unit cells.
- Theorem 3 is perturbative ($\mathcal{O}(U^2)$) and does not rule out non-perturbative strong-coupling ($U/t \gtrsim 8$) instabilities or emergent gauge-field mechanisms such as `arXiv:2612.37778`.
