# PC-11237 · Mathematical Proofs and Coupled Two-Phase Disk Analysis

**Problem:** Lunar accretion efficiency of a two-phase protolunar disk (`PC-011237`).
**Claim:** Strictly scoped **partial result**. We do **not** replace 3D giant-impact SPH, radiative 2D/3D two-phase hydrodynamics, multi-body collisional fragmentation, or long-term tidal/evection evolution (all remain strictly open). Instead, we establish five certified analytical/numerical theorems, an independent zero-dependency ISO C++17 conservative two-phase solver, a read-only forensic audit of the legacy synthetic archive, and a computed primary-source audit.

---

## 1. Theorem 1 — Conservation Ceilings, Appendix A ODE, and Lindblad Coefficients

Script: `src/prove_theorem_1.py` · Output: `data/theorem1_bounds.json` (`SymPy 1.14.0`, `mpmath 1.4.1`, `python-flint 0.9.0`, `80` dps; `8/8` exact symbolic checks with residual `0`).

### 1.1 Generalized Angular-Momentum Accretion Ceiling

For an initial disk of mass $M_d$ and angular momentum $L_d = \ell_0 M_d \sqrt{G M_\oplus a_R}$ (with $\alpha_R \equiv a_R/R_\oplus = 2.9$) producing a main Moon of mass $\eta M_d$ at $(a_M = X_M a_R, e_M)$, Earth-accreted mass $(1 - \eta - f_{\rm esc}) M_d$ at $R_\oplus$, escaping mass $f_{\rm esc} M_d$ with specific angular momentum $\chi \sqrt{2 G M_\oplus a_M}$, and net tidal angular-momentum transfer $\delta\ell_{\rm tide} M_d \sqrt{G M_\oplus R_\oplus}$ into the disk:

$$\eta(\ell_0, X_M, f_{\rm esc}, e_M, \chi, \delta\ell_{\rm tide}) = \frac{\sqrt{\alpha_R}\,\ell_0 - 1 - f_{\rm esc}\!\left(\chi\sqrt{2 X_M \alpha_R} - 1\right) + \delta\ell_{\rm tide}}{\sqrt{X_M (1 - e_M^2)\alpha_R} - 1}.$$

SymPy verifies exact conservation identically (`residual = 0`) and $\partial\eta/\partial s_1 = -\eta/(s_1 - 1) < 0$ at $f_{\rm esc} = 0$ (where $s_1 = \sqrt{a_M/R_\oplus}$). Setting $e_M = 0, \chi = 1, \delta\ell_{\rm tide} = 0$ yields the affine form $\eta = c_\ell \ell_0 - c_0 - c_{\rm esc} f_{\rm esc}$ and minimum lunar-mass disk threshold $M_{d,\min}/M_L = 1/\eta$ (for $\eta > 0$):

| Regime | $a_M/R_\oplus$ | $e_M$ | $c_\ell$ | $c_0$ | $c_{\rm esc}$ | $M_{d,\min}/M_L$ ($\ell_0=1, f_{\rm esc}=0$) | $M_{d,\min}/M_L$ ($\ell_0=1, f_{\rm esc}=0.05$) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ICS97 ($X_M = 1.20$) | 3.480 | 0 | 1.9676 | 1.1554 | 1.8928 | 1.2312 | 1.3936 |
| ICS97 ($X_M = 1.25$) | 3.625 | 0 | 1.8839 | 1.1063 | 1.8724 | 1.2859 | 1.4620 |
| ICS97 ($X_M = 1.30$) | 3.770 | 0 | 1.8085 | 1.0620 | 1.8541 | 1.3396 | 1.5295 |
| SC12 ($X_M = 2.15$, exact) | 6.235 | 0 | 1.1376 | 0.6680 | 1.6909 | 2.1296 | 2.5973 |
| SC12 (printed $\sqrt{\alpha_R}=1.7, a_1/R_\oplus=6.2$) | 6.200 | 0 | 1.1410 | 0.6711 | 1.6922 | 2.1285 | 2.5961 |
| Couturier+26 `500b075S` | 7.663 | 0.0269 | 0.9636 | 0.5659 | 1.6494 | 2.5140 | 3.1716 |
| Couturier+26 `half-Earth` | 8.623 | 0.0052 | 0.8794 | 0.5164 | 1.6281 | 2.7548 | 3.5512 |
| Couturier+26 `500b073S` | 9.516 | 0.5828 | 1.1302 | 0.6637 | 2.2317 | 2.1435 | 2.8174 |
| Couturier+26 `random` | 8.587 | 0.3675 | 0.9870 | 0.5796 | 1.8224 | 2.4544 | 3.1615 |

**Primary-source finding (`PS03`, diagnosis corrected in rev-1):** Salmon & Canup (2012, `arXiv:1210.0932`, p. 28) Eq. (22) is exact: solving it for $M_1/M_d$ yields the third-term coefficient $(\sqrt{2a_1/a_R} - \sqrt{R_\oplus/a_R})/(\sqrt{a_1/a_R} - \sqrt{R_\oplus/a_R}) = (\sqrt{2a_1/R_\oplus}-1)/(\sqrt{a_1/R_\oplus}-1)$. In Eq. (23), Salmon & Canup (2012) print $(\sqrt{2a_1/a_R}-1)/(\sqrt{a_1/a_R}-1)$, replacing $\sqrt{R_\oplus/a_R}$ with $1$ in both numerator and denominator of the third term (whereas the first two terms are properly multiplied through by $\sqrt{a_R/R_\oplus}$). Evaluated literally at $X_M = a_1/a_R = 2.15$, printed Eq. (23) gives $(\sqrt{4.3}-1)/(\sqrt{2.15}-1) = 2.302535$, matching the `2.3` in Eq. (24) to `0.11%` (verified symbolically by `T1_sc12_eq23_erratum_diagnosis`, residual `0`). The coefficient does **not** arise from dropping `-1` from Eq. (22) (which gives `2.363363`). The exact conservation value stands at **`1.692213`** for $a_1/R_\oplus = 6.2$ (**`1.690910`** for $a_1 = 2.15 a_R, a_R = 2.9 R_\oplus$; printed `2.3` is `35.9%` high vs exact), and propagates into the dashed cyan curve of LPSC 2025 `#2825` Fig. 1 (`0.127` vs exact `0.157` at $\ell_0 = 0.80, f_{\rm esc} = 0.05$).

### 1.2 Uniform-$\Sigma$ Inner-Disk ODE (Ward & Canup 2000; SC12 Appendix A)

For a uniform-surface-density annulus $[R, r_d]$ with $x = r_d / R > 1$, SymPy confirms $L_d/M_d = \frac{4}{5}\sqrt{G M_\oplus}(r_d^{5/2}-R^{5/2})/(r_d^2-R^2)$ (`residual = 0`) and zero-torque edge coupling $\dot{R} = f(x)\dot{r}_d$ matching SC12 Eq. (A5) identically (`res_vs_sc12_a5_alt = 0`), with $\lim_{x\to 1^+} f(x) = -1$, $\lim_{x\to\infty} f(x) = -\infty$, and exact angular-momentum flux balance (`res_Ldot_flux_minus_hd_Mdot = 0`).

### 1.3 Goldreich–Tremaine (1980) Inner Lindblad Resonance Coefficients

Evaluating $b_{1/2}^{(m)}(\alpha)$ and $db_{1/2}^{(m)}/d\alpha$ via 80-dps `mpmath` quadrature at $\alpha = ((m-1)/m)^{2/3}$ reveals that the large-$m$ asymptotic approximation $2.55 m^2(1-1/m)$ overestimates low-$m$ torques dramatically: `m=2` exact `2.834550` vs `5.1000` (`79.9%` high), `m=3` `10.937405` vs `15.3000` (`39.9%`), `m=4` `24.204159` vs `30.6000` (`26.4%`), and `m=5` `42.623083` vs `51.0000` (`19.7%`). Our C++17 solver computes exact Laplace coefficients via periodic trapezoidal quadrature (`max rel err = 2.10e-14` vs 80-dps `mpmath`).

---

## 2. Theorem 2 — Two-Phase Thermodynamics & Stratified Attractor Theorem

Script: `src/prove_theorem_2.py` · Output: `data/theorem2_two_phase.json` (`9/9` exact SymPy checks with residual `0`).

Balancing viscous dissipation $\dot{E}_\nu = \frac{9}{4}\sigma\nu\Omega^2$ against two-sided blackbody cooling $F_{\rm cool} = 2\sigma_{\rm SB}T_p^4$ yields the exact radiation-limited viscosity:

$$\nu_{\rm TS} = \frac{8}{9}\frac{\sigma_{\rm SB} T_p^4}{\sigma \Omega^2}$$

retaining the `8/9` prefactor omitted in SC12 Eq. (5). At $r_d = a_R, T_p = 2000\text{ K}, M_d = M_L$ ($\sigma = 7.770\times 10^6\text{ g cm}^{-2}$), this gives $\tau_{\rm TS} = 65.869\text{ yr}$ (`58.550 yr` omitting `8/9`, vs printed `~50 yr`), $\sigma_{\rm trans} = 1.6645\times 10^6\text{ g cm}^{-2}$ (vs `1.7e6`), and $M_{\rm trans} = 0.2142\,M_L$ (vs `~0.2 M_L`).

**Stratified Two-Phase Attractor Theorem.** In a vertically stratified inner disk where the midplane melt layer $\sigma_l$ carries instability viscosity $\nu_{\rm WC}(\sigma_l) = \pi^2 G^2 \sigma_l^2 / \Omega^3$ while vapor $\sigma_v = \sigma - \sigma_l > 0$ acts as a latent-heat buffer ($l_v \dot{\sigma}_l = F_{\rm cool} - \frac{9}{4}\sigma_l\nu_{\rm WC}(\sigma_l)\Omega^2$), setting $u = \sigma_l / \sigma_l^*$ with $\sigma_l^* = \left(\frac{8\sigma_{\rm SB}T_p^4\Omega}{9\pi^2 G^2}\right)^{1/3}$ gives:

$$\frac{du}{d\tau} = 1 - u^3, \qquad \tau = \frac{F_{\rm cool}}{l_v \sigma_l^*}\,t.$$

1. **Global asymptotic stability:** $V(u) = \frac{1}{2}(u - 1)^2$ satisfies $\dot{V} = -(u-1)^2(u^2+u+1) < 0$ for all $u > 0, u \neq 1$, with exact linear relaxation rate $\lambda = -6\sigma_{\rm SB}T_p^4/(l_v \sigma_l^*)$ ($\tau_{\rm eq} = 1.938\text{ yr}$ at $2000\text{ K}, l_v = 2\times 10^{11}\text{ erg g}^{-1}$). The closed-form antiderivative is verified on both $(0,1)$ and $(1,\infty)$ (`residual = 0`); dimensionless relaxation takes `1.8167` ($u: 0.2 \to 0.99$) and `1.2874` ($u: 2.0 \to 1.01$).
2. **Local viscous-couple parity vs. resonant-torque suppression (uniform plateau):** On the spatially uniform equilibrium plateau $\sigma_l = \sigma_l^* < \sigma$:
   $$\frac{\sigma_l^* \nu_{\rm WC}(\sigma_l^*)}{\sigma \nu_{\rm TS}(\sigma)} = 1, \qquad \frac{\nu_{\rm WC}(\sigma_l^*)}{\nu_{\rm TS}(\sigma)} = \frac{\sigma}{\sigma_l^*}, \qquad \frac{\Gamma_{\rm strat}}{\Gamma_{\rm mix}} = \frac{\sigma_l^*}{\sigma}.$$
   At $M_d = 2.0 M_L, T_p = 2000\text{ K}$, $\Gamma_{\rm strat}/\Gamma_{\rm mix} = 0.1071$ (`9.337x` viscosity boost). Note that this is a *local algebraic identity* at $\sigma_l = \sigma_l^*$; in the full dynamic solver (Section 5), unclipped Lindblad torques exceed $G_{\rm visc}$ by $10^2\text{–}10^4\times$ at the plateau density and carve a deep melt-layer gap ($\sigma_l \ll \sigma_l^*$) in the resonant zone while the interior remains near $\sigma_l^*$.

---

## 3. Theorem 3 — Lynden-Bell & Pringle PDE, Martingale Law, and Pile-Up

Script: `src/prove_theorem_3.py` · Output: `data/theorem3_pde_martingale.json` (`6/6` exact SymPy checks with residual `0`).

1. **Exact $x = \sqrt{r/R_\oplus}$ transform:** With $M_x(x,t) = 4\pi R_\oplus^2 x^3 \Sigma(x,t)$, the Lynden-Bell & Pringle (1974) equation transforms identically to:
   $$\frac{\partial M_x}{\partial t} = \frac{3}{4 R_\oplus^2}\frac{\partial^2}{\partial x^2}\!\left(\frac{\nu M_x}{x^2}\right) = \frac{\partial^2 F}{\partial x^2}.$$
2. **Exact Martingale exit-probability theorem:** Under absorbing walls $F(1) = F(x_R) = 0$ (zero external torque) and any positive viscosity law $\nu(x, \Sigma, t) > 0$, mass and angular-momentum conservation enforce identically:
   $$P_{\rm Roche}(x_0) = \frac{x_0 - 1 - \Delta\ell_{\rm res}}{x_R - 1}, \qquad P_{\rm Earth}(x_0) = \frac{x_R - x_0 + \Delta\ell_{\rm res}}{x_R - 1}.$$
   At zero torque, $P_{\rm Roche}$ equals `0.497910` ($x_0 = 1.35$), `0.739752` ($1.52$), and `0.981594` ($1.69$).
3. **Radiation-limited interior pile-up:** Substituting $\Sigma\nu_{\rm TS} = \frac{8}{9}\sigma_{\rm SB}T_p^4 r^3/(G M_\oplus)$ gives $\partial_t \Sigma = 28 \sigma_{\rm SB}T_p^4 r / (G M_\oplus) > 0$ identically — at $r = 2 R_\oplus, T_p = 2000\text{ K}$, $\partial_t \Sigma = 2.563\times 10^6\text{ g cm}^{-2}\text{ yr}^{-1}$ (piling up $10^6\text{ g cm}^{-2}$ in `0.390 yr`, integrated rate `0.347 M_L/yr`).
4. **Exact constant-$\nu$ Bessel $J_{\pm 1/4}$ modes:** $y(x) = \sqrt{x}[A J_{1/4}(kx^2/2) + B J_{-1/4}(kx^2/2)]$ satisfies $y'' + k^2 x^2 y = 0$ identically, with certified fundamental roots $k_1 = 3.27373949$, $k_2 = 6.59536918$, $k_3 = 9.90812703$ (`det residual < 1e-70`).
5. **Algebraic legacy audit:** For legacy `solve.cpp`'s discrete stencil with $f_{-1}=0$ and $f_N=f_{N-1}$, SymPy proves identically $\Delta M = -f_0$ and $\Delta L = -(1 - \Delta x/2) f_0 - \Delta x\, f_{N-1}$: the inner Earth boundary sits inside $R_\oplus$ at $1 - \Delta x/2$, and the outer Neumann ghost leaks $-\Delta x\,f_{N-1}$ angular momentum every step while conserving mass.

---

## 4. Theorem 4 — Gas-Drag Inspiral Barrier & Clump Survival Window

Script: `src/prove_theorem_4.py` · Output: `data/theorem4_gas_drag.json` (`8/8` exact SymPy checks with residual `0`).

From Nakajima et al. (2024, `arXiv:2404.18145`, Eqs. 1 and 5), $|v_r|$ peaks at $\tau_f = 1$ with $|v_r| = \eta v_K$, where $\tau_f = \frac{8}{3}\frac{\rho_p R_p}{C_D \eta \rho_g r}$. In the large-body Newton limit ($\tau_f \gg 1$), $t_{\rm drift} = \frac{4\rho_p R_p}{3 C_D \eta^2 \rho_g v_K}$, and the exact Keplerian inspiral ODE $dr/dt = -A r^{1/2}$ solves to $r(t) = (\sqrt{r_0} - A t/2)^2$.

At Nakajima et al. (2024) benchmark parameters ($r = 3 R_\oplus, \rho_{g,0} = 40\text{ kg m}^{-3}, \rho_p = 3000\text{ kg m}^{-3}, \eta = 0.04, C_D = 0.44, T = 5200\text{ K}, \mu = 30\text{ g mol}^{-1}$):
- $R_p(\tau_f=1) = 1.68194\text{ km}$ (vs printed `1.8 km`, `6.56%`), $t_{\rm drift}(\tau_f=1) = 1.2110\text{ d}$ (vs `1.21 d`), $t_{\rm cool} = 9.542\text{ yr}$ (vs `10 yr`), exact settling integral $2H/v_{\rm settle}(H) = 0.2278\text{ d}$ (vs `0.22 d`).
- A `100 km` streaming-instability clump has $\tau_f = 59.46$ and $t_{\rm drift} = 36.01\text{ d}$ (`0.099 yr`), surviving `t_cool` without rapid growth only for $f_{v,0} \lesssim 0.045$ (`f_v0 = 0.01 -> R_crit = 5.0 km`, `f_v0 = 0.05 -> R_crit = 124.8 km`, `f_v0 = 1.0 -> R_crit = 49,938 km`). Even with mass-doubling time $t_d = 1\text{ yr}$, `R_crit = 11,945 km` at $f_{v,0} = 1$; survival of `100 km` clumps in a fully vaporized disk requires $t_d \sim$ days (`t_d = 1 d -> R_crit = 42.95 km`).

---

## 5. Theorem 5 — Zero-Dependency ISO C++17 Two-Phase Continuum Solver (`pc-cpp-disk/3`)

Source: `src/disk_solver.cpp` (`-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`) · Analysis: `src/prove_theorem_5.py` · Outputs: `data/disk_solver_results.json`, `data/theorem5_synthesis.json`.

### 5.1 Inner-Disk Numerical Scheme & Outer-Disk Closure (`340` runs)

Revision-1 fixed three bugs (`0.25 * mass_avail` limiter, `f_inner` provenance, and SC12 Eq. 23 diagnosis); revision-2 adds explicit `t_acc_yr` logging, `54` `N = 128` outer-disk accretion-timescale sensitivity runs (`pc-cpp-disk/3`), withdraws overbroad upper-bound and reversal claims, and cites the readable Downey & Canup (2026) abstract:
1. **Unclipped implicit Goldreich–Tremaine torque (inner disk):** Viscous Lynden-Bell & Pringle diffusion and inward Lindblad resonant torque advection are coupled in a single strictly column-diagonally-dominant **M-matrix Backward-Euler tridiagonal Thomas solver** with **zero torque limiter** (`torque_limiter_present = false`, `torque_clip_count = 0` across all `340` runs). Resonances are deposited with a fixed physical Gaussian half-width `smooth_w = 0.04` in $x = \sqrt{r/R_\oplus}$ ($\Delta r / r \approx 0.05$, comparable to $H/r$ and $\mu_M^{1/2}$), with `smooth_w` ablation across `0.00, 0.02, 0.04, 0.06`. Viscosity in `mix` is continuous across $\sigma^*$ and vanishes continuously at $\sigma = 0$. In `stratified` mode, following Downey et al. (2025, 56th LPSC `#2825`), resonant torques act only on the midplane melt layer (`bv = 0`; vapor feels zero resonant torque) while vapor diffuses with background viscosity $\nu_v = \alpha_v c_s^2 / \Omega$ (default $\alpha_v = 10^{-4}$). Each step solves coupled diffusion, unclipped torque, and local phase exchange via damped Picard iteration (`max_picard = 25`, `tol = 1e-7`), with adaptive stepping (`0.005 yr` for $t < 15\text{ yr}$, `0.02 yr` for $15\text{–}60\text{ yr}$, `0.05 yr` for $t \ge 60\text{ yr}$) and exact analytic `erf`-integrated initial cell masses.
2. **Outer-disk closure (lumped reservoirs & `t_acc = 0.15 yr`):** The outer disk is **not** resolved as an N-body particle system or multi-zone radial grid. Solid/condensate material outside $a_R$ is represented as a **single lumped reservoir** (`M_sat = M_sat_in + M_sat_out`, angular momentum `L_sat`) that merges exponentially into a **single proto-Moon** (`M_M = M_M_in + M_M_out`, `L_M`) at rate $\dot{M}_{\rm acc} = M_{\rm sat}/t_{\rm acc}$ (exact step transfer `dm_all = M_sat * (1 - exp(-dt / t_acc))`). Once $M_M > 0.05\,M_L$, a fixed fraction `f_esc = 0.05` escapes with specific angular momentum $\sqrt{2}(L_M / M_M)$, conserving total angular momentum exactly. Outer vapor is likewise a **single lumped annulus** $[a_R, 5.5\,R_\oplus]$ (`M_vout = M_vout_in + M_vout_out`, `L_vout`) that condenses radiatively into `M_sat` at rate $F_{\rm cool} A_{\rm out} / l_v$ and exerts aerodynamic gas drag (Nakajima+24 Eqs. 1 & 5, default clump radius $R_p = 100\text{ km}$) on `M_sat`, returning dragged mass into the outermost inner-disk cell `Ml[N-1]` while transferring excess angular momentum to `L_vout`. The default value **`t_acc = 0.15 yr`** (`~54.8 d`, or `~185` orbital periods at $a_R$, where $P_{\rm orb}(a_R) = 2\pi/\Omega(a_R) \approx 0.296\text{ d}$) is a *phenomenological closure parameter* chosen to lie within the months-scale outer-disk assembly reported in classic accretion models (Ida, Canup & Stewart 1997; Salmon & Canup 2012) and the Downey & Canup (2026) abstract (days to months); it is **not** derived from collisional cross sections, so Section 5.2 quantifies its sensitivity across `0.05, 0.15, 0.50, 1.50 yr`.
3. **Exact provenance tracking for `f_inner`:** Passive inner-origin tracers (`Ml_in`, `Mv_in`) are propagated identically through the converged linear M-matrix operator, and outer-zone vapor is split strictly into `M_vout_in` (inner-origin vapor exiting across $a_R$) and `M_vout_out` (vapor born outside $a_R$ or from gas-drag-recycled outer-origin clumps). Outer-zone condensation splits proportionally, enforcing `0 <= f_inner <= min(M_init_in_frac, M_roche_orig_in_frac) / eta` (`max_f_inner_provenance_excess = -7.99e-4 < 0` across all physical runs).
4. **Convergence checks:**
   - **Conservation:** `max |Delta M|/M_0 = 8.868e-14`, `max |Delta L|/L_0 = 7.649e-14`.
   - **Goldreich–Tremaine cross-check:** `max rel err = 2.101e-14` vs 80-dps `mpmath` across $m = 2,\dots,12$.
   - **Smooth const-$\nu$ $O(\Delta x^2)$ convergence** (`N = 32, 64, 128, 256`): `0.49809151`, `0.49809123` ($\Delta = 2.79\times 10^{-7}$), `0.49809116` ($\Delta = 6.97\times 10^{-8}$, ratio `3.995x`), `0.49809114` ($\Delta = 1.74\times 10^{-8}$, ratio `3.999x`), vs legacy `solve.cpp` swinging $\eta$ from `0.2156 -> 0.1700 -> 0.1355` with `4.8%`–`6.2%` AM error.
   - **Martingale theorem:** Constant-$\nu$ (`x0 = 1.25, 1.35, 1.52, 1.62`) matches $(x_{\rm mean}-1)/(x_R-1)$ to `5.55e-16`–`3.89e-15`; nonlinear Ward–Cameron (`x0 = 1.35, 1.52`) agrees to `0.00265` (with inner-disk residual `~0.0055`, parked `M_sat_in` included in `rem_frac = 0.5007 / 0.7315`).
   - **Full-model grid convergence (`N = 32, 64, 128, 256, 512`, `M_d = 2.0 M_L`):**

| Case | $N=32$ | $N=64$ | $N=128$ | $N=256$ | $N=512$ | Span $N=128\text{–}512$ |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| `mix` (`x0=1.69, fv=0.50`) | 0.556681 | 0.556663 | 0.556613 | 0.556583 | 0.556557 | `5.67e-5` |
| `strat` (`x0=1.69, fv=0.50`) | 0.726822 | 0.726216 | 0.725849 | 0.725680 | 0.725607 | `2.42e-4` |
| `strat - mix` (`x0=1.69, fv=0.50`) | `+0.17014` | `+0.16955` | `+0.16924` | `+0.16910` | `+0.16905` | `1.85e-4` |
| `mix` (`x0=1.52, fv=0.85`) | 0.418195 | 0.418171 | 0.418138 | 0.418105 | 0.418057 | `8.08e-5` |
| `strat` (`x0=1.52, fv=0.85`) | 0.594305 | 0.594192 | 0.594202 | 0.594151 | 0.594125 | `7.78e-5` |
| `strat - mix` (`x0=1.52, fv=0.85`) | `+0.17611` | `+0.17602` | `+0.17606` | `+0.17605` | `+0.17607` | `2.26e-5` |

   - **Full-model timestep convergence (`N = 128`, `x0=1.69, fv=0.50, Md=2.0`):**

| Mode | `dt_scale=4.00` | `2.00` | `1.00` | `0.50` | `0.25` | Diff `1.00 -> 0.25` |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| `mix` $\eta$ (`dl_t`) | 0.556238 (`0.22026`) | 0.556574 (`0.21999`) | 0.556613 (`0.21991`) | 0.556378 (`0.21991`) | 0.556213 (`0.21991`) | `4.00e-4` |
| `strat` $\eta$ (`dl_t`) | 0.717634 (`0.10199`) | 0.724270 (`0.09708`) | 0.725849 (`0.09554`) | 0.726961 (`0.09472`) | 0.727810 (`0.09400`) | `1.96e-3` |

   - *(Note on cell-wise Picard residual: `max_picard_rel_err` reaches `O(1)`–`10` on isolated near-empty gap cells normalized by `1e-12 * M0`; as the `N`- and `dt`-refinement tables prove, global observables $\eta, f_{\rm inner}, a_M/a_R, \Delta\ell_{\rm tide}$ are converged to $10^{-4}\text{–}10^{-3}$.)*

### 5.2 Paired Well-Mixed vs. Stratified Sweep (`100` pairs, $N = 128$)

Within this fixed-$f_{\rm esc}$ (`0.05`), $\alpha_v = 10^{-4}$, 1D continuum closure, `stratified` exceeds `well-mixed` in **`97/100`** pairs (`mean delta eta = +0.0696`, `max = +0.2191`; the 3 non-positive cases are exact vapor-free ties at $x_0 = 1.98, f_{v,0} = 0$ with `min = -4.56e-9`), reaching $1.0\,M_L$ in `52/100` (`mix`) and `63/100` (`strat`) pairs (`20/60` `mix`, `26/60` `strat` for canonical $M_d \le 2.0\,M_L$).

Representative $M_d = 2.0\,M_L$ slice (`mix / strat`, with corrected origin-tracked `f_inner` and total Roche-crossed fraction `M_roche`):

| $x_0$ | $\ell_0$ | $f_{v,0}$ | $\eta$ (`mix`/`strat`) | $f_{\rm inner}$ (`mix`/`strat`) | `M_roche` (`mix`/`strat`) | $a_M/a_R$ (`mix`/`strat`) | $t_{95}$ [yr] (`mix`/`strat`) | $M_{d,\min}$ [$M_L$] |
| ---: | ---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1.35 | 0.793 | 0.00 | 0.2853 / 0.3070 | 0.9522 / 0.9566 | 0.2851 / 0.3078 | 1.588 / 1.480 | 35.3 / 4.0 | `>3` / `3.0` |
| 1.35 | 0.793 | 0.85 | 0.2855 / 0.3937 | 0.9528 / 0.9662 | 0.2855 / 0.4037 | 1.588 / 1.142 | 35.2 / 7.1 | `>3` / `2.5` |
| 1.52 | 0.893 | 0.20 | 0.4179 / 0.5040 | 0.7099 / 0.7613 | 0.3123 / 0.4047 | 1.588 / 1.304 | 29.7 / 3.4 | `2.5` / `2.0` |
| 1.52 | 0.893 | 0.85 | 0.4181 / 0.5942 | 0.7116 / 0.7999 | 0.3148 / 0.5089 | 1.588 / 1.107 | 29.6 / 10.5 | `2.5` / `2.0` |
| 1.69 | 0.992 | 0.20 | 0.5567 / 0.6966 | 0.2010 / 0.3650 | 0.1199 / 0.2694 | 1.588 / 1.251 | 22.4 / 3.3 | `2.0` / `1.5` |
| 1.69 | 0.992 | 0.50 | 0.5566 / 0.7258 | 0.2032 / 0.3963 | 0.1235 / 0.3079 | 1.588 / 1.199 | 22.4 / 7.8 | `2.0` / `1.5` |
| 1.86 | 1.092 | 0.20 | 0.8286 / 0.8632 | 0.0465 / 0.0852 | 0.0417 / 0.0789 | 1.313 / 1.259 | 5.2 / 3.3 | `1.5` / `1.5` |
| 1.98 | 1.163 | 0.00 | 0.9287 / 0.9287 | 0.0180 / 0.0180 | 0.0176 / 0.0176 | 1.330 / 1.330 | 0.5 / 0.5 | `1.5` / `1.5` |
| 1.98 | 1.163 | 0.85 | 0.9229 / 0.9316 | **0.0222 / 0.0289** | 0.0423 / 0.0520 | 1.338 / 1.325 | 14.9 / 15.0 | `1.5` / `1.5` |

*(For `M_d = 2.0, x0 = 1.98, f_v0 = 0.85`, the previous buggy `f_inner = 0.861` is completely eliminated: only `0.0417` of the disk starts inside $a_R$, `0.0222 / 0.0292` of initial-inner-origin mass crosses $a_R$, and gas drag recycles `0.061 / 0.062 M_L` of outer-origin mass back inside $a_R$, keeping strict `f_inner = 0.0222 / 0.0289` below `f_inner_upper_bound = 0.0240 / 0.0314`.)*

- **Key ablations ($N = 128$):**
  - *Goldreich–Tremaine torque scaling* (`Md=2.0, x0=1.69, fv=0.50`): `torque_scale = 0.0, 0.01, 0.1, 1.0, 10.0, 100.0` shifts `mix` monotonically across `0.8540 -> 0.5954 -> 0.5583 -> 0.5566 -> 0.5553 -> 0.5541` (`-0.2973` turning torque ON; `a_M/a_R: 1.0336 -> 1.5875`, right at the `2:1` ILR cutoff $2^{2/3} = 1.5874$; `dl_tide_frac = 0.2199`), and `strat` monotonically across `0.8538 -> 0.7490 -> 0.7367 -> 0.7258 -> 0.7181 -> 0.7003` (`-0.1280` turning torque ON; `a_M/a_R: 1.0342 -> 1.1988`; `dl_tide_frac = 0.0955`).
  - *Resonance kernel width* (`smooth_w = 0.00, 0.02, 0.04, 0.06`): `mix = 0.5583 -> 0.5573 -> 0.5566 -> 0.5561` (`span = 0.00225`); `strat = 0.7377 -> 0.7263 -> 0.7258 -> 0.7260` (smoothed widths agree to `0.00041`).
  - *Vapor viscosity* (`strat`, `Md=2.0, x0=1.52, fv=0.85`): `alpha_v = 0` **collapses `strat` back onto `mix`** (`eta = 0.4174, a_M/a_R = 1.5876, t_95 = 75.85 yr`, vs `mix 0.4181`), and similarly at `x0=1.69, fv=0.50` (`0.5590` vs `mix 0.5566`); `alpha_v = 1e-5 -> 0.4843`, `1e-4 -> 0.5942`, `1e-3 -> 0.6135`.
  - *Gas drag* (`Md=2.0, x0=1.52, fv=0.85`): `10 km` clumps recycle `0.2072 M_L` in `strat` (dropping $\eta$ from `0.6035 -> 0.5452` and raising `a_M/a_R` from `1.091 -> 1.202`) vs `0.0487 M_L` in `mix` (`0.4182 -> 0.4180`); `100 km` recycles `0.0226 / 0.0050 M_L`.
  - *Outer-disk accretion timescale `t_acc` sensitivity (`tacc_sensitivity` suite, `54` runs at `N = 128`, plus baseline `t_acc = 0.15 yr` in `main_sweep`):* Varying `t_acc` from `0.05` (`~18 d`) to `1.50 yr` changes individual `strat - mix` differences substantially — across the `9` representative cases at `N = 128`, `max |Δ(strat - mix)|` vs `t_acc = 0.15 yr` is **`0.0633`** (`0.05 yr`, at `Md = 2.5, x0 = 1.52, fv = 0.00`), **`0.0805`** (`0.50 yr`, at `Md = 1.5, x0 = 1.69, fv = 0.85`), and **`0.1642`** (`1.50 yr`, at `Md = 2.0, x0 = 1.69, fv = 0.85`). Specifically, at `Md = 2.0, x0 = 1.69, fv = 0.85`, `mix` rises from `0.5541` (`0.05 yr`) -> `0.5746` (`0.15 yr`) -> `0.6182` (`0.50 yr`) -> `0.6686` (`1.50 yr`), while `strat` shifts from `0.7800` -> `0.7718` -> `0.7414` -> `0.7016`, moving `strat - mix` from `+0.2259` -> `+0.1971` -> `+0.1233` (`-0.0739` vs `0.15 yr`) -> `+0.0329` (`-0.1642` vs `0.15 yr`), because slower Moon growth delays $\Gamma_m \propto \mu_M^2$ torques in `mix` ($a_M/a_R: 1.588 \to 1.299$) while prolonging outer condensation/gas-drag exposure in `strat` ($a_M/a_R: 1.119 \to 1.237$). Conversely, at `Md = 2.0, x0 = 1.52, fv = 0.00`, `strat - mix` increases from `+0.0257` (`0.05 yr`) -> `+0.0746` (`0.15 yr`) -> `+0.1187` (`0.50 yr`) -> `+0.1564` (`1.50 yr`). An auxiliary full `100`-pair sweep at `N = 64` confirms that the sweep-average gain stays near `+0.07` across the entire range: `t_acc = 0.05, 0.15, 0.50, 1.50 yr` yield `strat > mix` in `97, 97, 97, 96 / 100` pairs with `mean delta eta = +0.0631, +0.0698, +0.0722, +0.0677`.
  - *Escape fraction & AM ceiling check:* At `f_esc = 0`, both modes satisfy the exact Theorem 1 circular ceiling strictly (`mix_fesc_0.00`: `eta = 0.6007 < emax = 0.6023`; `strat_fesc_0.00`: `0.7668 < 0.7679`). With finite `f_esc`, comparing against the *final-orbit* $\chi = 1$ formula yields `max_am_ceiling_excess = +0.0163` (`mix_fesc_0.15`) solely because escaping parcels leave *earlier* when $a_M(t) < a_{M,\rm final}$ (effective $\chi < 1$).

### 5.3 Restated Claims & Unexplained Sign Difference vs. Downey & Canup (2026)

1. **Withdrawn earlier claims:** We explicitly **withdraw** (i) the rev-0 `95/100` (`mean +0.0108`) figure (obtained with the clipped `0.25 * mass_avail` limiter and unconverged $N = 64$ grid), (ii) the phrase *"dynamically confirming Theorem 2"* (Theorem 2 is an exact algebraic identity at the uniform equilibrium plateau; in the full unclipped solver, Lindblad torques carve a deep melt-layer gap $\sigma_l \ll \sigma_l^*$ near resonances while the interior stays near $\sigma_l^*$), (iii) the rev-1 statement that our 1D $\eta$ values are an **"upper bound"** (or **"upper envelope"**) on full hybrid N-body or 3D accretion models (no N-body run is computed here, and increasing `t_acc` from `0.15 yr` to `1.50 yr` *raises* `mix` $\eta$ from `0.5746` to `0.6686`; only Theorem 1's exact conservation formula is a certified upper bound for a given $(a_M, e_M, f_{\rm esc}, \chi, \delta\ell_{\rm tide})$), and (iv) the rev-1 statement that three mechanisms *"naturally reverse or erase"* the stratified gain (our own `10 km` gas-drag run still gives `strat = 0.5452` vs `mix = 0.4180`, i.e., `+0.1272`, reduced rather than reversed; `alpha_v = 0` eliminates the gain — `0.4174` vs `0.4181` at `x0 = 1.52, fv = 0.85` and `0.5590` vs `0.5566` at `x0 = 1.69, fv = 0.50` — without reversing it; and no N-body case is computed here).
2. **Comparison with Downey & Canup (2026) — sign difference is unexplained:** The readable abstract of **Downey & Canup (2026, *Icarus* `459`, `117208`)** (`https://cosmochemistry-papers.com/2026/06/29/rapidly-accreting-the-moon-from-an-extended-canonical-disk/`; ScienceDirect HTTP `403` paywall not bypassed) reports that *"treating the inner melt and vapor as vertically stratified layers lowers the final Moon mass by 20% on average compared to prior work that assumed they remained well-mixed, a relatively small effect,"* whereas the initial radial mass distribution has a substantial effect (with only 5% of the final Moon from the inner melt and vapor layers in almost all successful cases). In contrast, our 1D closure yields a higher final Moon mass in `stratified` mode (`97/100`, mean `+0.0696` at `t_acc = 0.15 yr`). This **sign difference is unexplained** by our model.
3. **Strict conditionality of the stratified gain:** The `+0.0696` mean stratified-minus-mixed gain reported here is **strictly conditional on our 1D closure**, specifically: (a) vapor experiences **zero resonant torque** (`bv = 0` in stratified mode, adopting the assumption stated in Downey et al. 2025, 56th LPSC `#2825`), (b) background vapor viscosity $\alpha_v = 10^{-4}$ (at $\alpha_v = 0$ the gain vanishes to `~0.001–0.002` without reversing), (c) fixed escape fraction `f_esc = 0.05` (enabled for $M_M > 0.05\,M_L$), (d) a single lumped outer solid reservoir merging into one Moon with phenomenological `t_acc = 0.15 yr` (changing `t_acc` to `0.50` or `1.50 yr` shifts individual `strat - mix` differences by up to `0.08` and `0.16`, while keeping the sweep-average near `+0.07`), and (e) omission of multi-body N-body scattering, fragmentation, tidal migration, and MMR/evection resonances.

---

## 6. Read-Only Legacy Archive Audit & Primary-Source Audit

- **Legacy audit (`data/legacy_audit.json`, `raw_rows_redistributed = 0`):** Across `16,384` legacy rows (`4` tasks), `case 0` leaves `57.53%` unaccreted at arbitrary stop `t = 30`, `corr(eta, init) = +0.9986` (driven by cell-mass nonlinearity & autocatalytic capture), and at `x0 = 1.35` raising vapor fraction from `20%` to `85%` *increases* $\eta$ by `+0.007164 ± 0.000100` (`corr(eta, cooling) = +0.066`), reversing the physical sign.
- **Primary-source audit (`data/primary_source_audit.json`):** `14` computed checks (`9` `MATCH`, `5` `FLAGGED_DISCREPANCY`, with corrected `PS03` SC12 Eq. (23)/(24) diagnosis) plus `12` `manual_reading_only` entries (including Downey & Canup 2026, `10.1016/j.icarus.2026.117208`, verified via Crossref metadata and the readable Cosmochemistry Papers abstract mirror; ScienceDirect HTTP `403` not bypassed).
