# PC-11237 · Mathematical Proofs and Coupled Two-Phase Disk Analysis

**Problem:** Lunar accretion efficiency of a two-phase protolunar disk (`PC-011237`).
**Claim:** Strictly scoped **partial result**. We do **not** replace 3D giant-impact SPH, radiative 2D/3D two-phase hydrodynamics, multi-body collisional fragmentation, or long-term tidal/evection evolution (all remain strictly open). Instead, we establish five certified analytical/numerical theorems, an independent zero-dependency ISO C++17 conservative two-phase solver, a read-only forensic audit of the legacy synthetic archive, and a computed primary-source audit.

---

## 1. Theorem 1 — Conservation Ceilings, Appendix A ODE, and Lindblad Coefficients

Script: `src/prove_theorem_1.py` · Output: `data/theorem1_bounds.json` (`SymPy 1.14.0`, `mpmath 1.4.1`, `python-flint 0.9.0`, `80` dps; `7/7` exact symbolic checks with residual `0`).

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

**Primary-source finding (`PS03`):** Salmon & Canup (2012, `arXiv:1210.0932`, p. 28) Eq. (22) is exact, but Eq. (23) prints $\sqrt{2a_1/a_R}-1$ instead of $\sqrt{2a_1/R_\oplus}-1$ (which would evaluate to `0.721`), while Eq. (24) prints `-2.3 M_inf / M_d` (consistent with omitting `-1` from exact Eq. (22), giving `2.363363`), versus the exact conservation value **`1.692213`** (`35.9%` relative error vs exact). This propagated into the dashed cyan line of LPSC 2025 #2825 Fig. 1 (`0.127` vs exact `0.157` at $\ell_0 = 0.80, f_{\rm esc} = 0.05$).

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
2. **Viscous-couple parity vs. resonant-torque suppression:** On the two-phase plateau ($\sigma_l = \sigma_l^* < \sigma$):
   $$\frac{\sigma_l^* \nu_{\rm WC}(\sigma_l^*)}{\sigma \nu_{\rm TS}(\sigma)} = 1, \qquad \frac{\nu_{\rm WC}(\sigma_l^*)}{\nu_{\rm TS}(\sigma)} = \frac{\sigma}{\sigma_l^*}, \qquad \frac{\Gamma_{\rm strat}}{\Gamma_{\rm mix}} = \frac{\sigma_l^*}{\sigma}.$$
   At $M_d = 2.0 M_L, T_p = 2000\text{ K}$, $\Gamma_{\rm strat}/\Gamma_{\rm mix} = 0.1071$ (`9.337x` viscosity boost): stratification weakens Lindblad shepherding by nearly an order of magnitude while maintaining full radiation-limited viscous mass transport.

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

## 5. Theorem 5 — Zero-Dependency ISO C++17 Two-Phase Continuum Solver

Source: `src/disk_solver.cpp` (`-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`) · Analysis: `src/prove_theorem_5.py` · Outputs: `data/disk_solver_results.json`, `data/theorem5_synthesis.json`.

### 5.1 Numerical Verification (`240` runs)

- **Conservation:** `max |Delta M|/M_0 = 1.460e-14`, `max |Delta L|/L_0 = 1.877e-14`.
- **Goldreich–Tremaine cross-check:** `max rel err = 2.101e-14` vs 80-dps `mpmath` across $m = 2,\dots,12$.
- **Exact $O(\Delta x^2)$ grid convergence** (`N = 32, 64, 128, 256`, smooth const-$\nu$ benchmark):
  `0.49809050`, `0.49809098` ($\Delta = 4.74\times 10^{-7}$), `0.49809110` ($\Delta = 1.18\times 10^{-7}$, ratio `4.01x`), `0.49809113` ($\Delta = 2.96\times 10^{-8}$, ratio `4.00x`).
  By contrast, the legacy `solve.cpp` stencil shifts $\eta$ from `0.2156` (`N=32`) to `0.1700` (`N=64`) to `0.1355` (`N=128`, `0.0801` / `37%` non-convergence!) with `4.8%`–`6.2%` angular-momentum error.
- **Martingale theorem:** Constant-$\nu$ tests (`x0 = 1.25, 1.35, 1.52, 1.62`) match $(x_{\rm mean}-1)/(x_R-1)$ to **`2.16e-15`–`3.28e-15`** (note: `rem_frac` in `const_nu` includes parked `M_sat_in`). Strongly nonlinear Ward–Cameron tests ($\nu \propto \Sigma^2$, `x0 = 1.35, 1.52`) agree within `0.0141` (`< rem_frac = 0.0282`) and `0.0116` (`< rem_frac = 0.0235`).
- **Ceiling compliance:** `max_am_ceiling_excess = -0.001225 < 0` across all physical runs.

### 5.2 Paired Well-Mixed vs. Stratified Sweep (`100` pairs, $N=64$)

- **Stratified beats well-mixed in `95/100` pairs** (`mean delta eta = +0.0108`, `max = +0.0388`, `min = -0.00075`), and reaches $1.0\,M_L$ in `68/100` pairs (`28/60` canonical pairs with $M_d \le 2.0\,M_L$).
- Representative $M_d = 2.0\,M_L$ slice (`mix / strat`):

| $x_0$ | $\ell_0$ | $f_{v,0}$ | $\eta$ (`mix`/`strat`) | $f_{\rm inner}$ (`mix`/`strat`) | $a_M/a_R$ (`mix`/`strat`) | $t_{95}$ [yr] (`mix`/`strat`) | $M_{d,\min}$ [$M_L$] |
| ---: | ---: | ---: | :---: | :---: | :---: | :---: | :---: |
| 1.35 | 0.793 | 0.00 | 0.4118 / 0.4342 | 0.967 / 0.969 | 1.08 / 1.04 | 186.0 / 48.2 | 2.5 / 2.5 |
| 1.35 | 0.793 | 0.85 | 0.4127 / 0.4373 | 0.995 / 0.995 | 1.08 / 1.03 | 176.2 / 59.0 | 2.5 / 2.5 |
| 1.52 | 0.893 | 0.20 | 0.6151 / 0.6443 | 0.842 / 0.851 | 1.07 / 1.03 | 135.2 / 55.2 | 2.0 / 2.0 |
| 1.52 | 0.893 | 0.85 | 0.6174 / 0.6451 | 0.970 / 0.972 | 1.06 / 1.02 | 130.2 / 73.2 | 2.0 / 2.0 |
| 1.69 | 0.992 | 0.20 | 0.8090 / 0.8200 | 0.562 / 0.569 | 1.08 / 1.07 | 73.0 / 41.2 | 1.5 / 1.5 |
| 1.69 | 0.992 | 0.85 | 0.8134 / 0.8200 | 0.919 / 0.921 | 1.07 / 1.06 | 72.2 / 63.2 | 1.5 / 1.5 |
| 1.86 | 1.092 | 0.20 | 0.9216 / 0.9225 | 0.316 / 0.316 | 1.18 / 1.18 | 3.8 / 3.8 | 1.5 / 1.5 |
| 1.98 | 1.163 | 0.00 | 0.9451 / 0.9451 | 0.033 / 0.033 | 1.31 / 1.31 | 0.5 / 0.5 | 1.5 / 1.5 |

- **Key ablations:**
  - *Lindblad torque* (`Md=2.0, x0=1.69, fv=0.50`): turning torque ON drops `mix` $\eta$ by `-0.0399` (`0.8509 -> 0.8110`, $t_{95}: 23.2 \to 66.0\text{ yr}$) vs `strat` `-0.0322` (`0.8521 -> 0.8199`, $t_{95}: 13.8 \to 56.0\text{ yr}$), dynamically confirming Theorem 2.
  - *Gas drag* (`Md=2.0, x0=1.52, fv=0.85`): `10 km` clumps lose `0.292 M_L` (`strat`) / `0.144 M_L` (`mix`) back across $a_R$, whereas `100 km` lose `0.029 / 0.014 M_L`.
  - *Vapor viscosity* (`strat`, `alpha_v = 0`): `57.6%` of mass remains stranded in the vapor reservoir at `300 yr` ($\eta = 0.3458, M_M = 0.6915\,M_L$), versus `3.3%` remaining at `alpha_v = 1e-3`.
  - *Radial extent* (`Md=1.8, x0=1.69, fv=0.20`): `extended` ($\sigma_x=0.28$) finishes faster (`47.0 yr` vs `108.8 yr` `compact` in `strat`) while shifting $a_M/a_R$ outward (`1.04 -> 1.13`), lowering $\eta$ from `0.8370 -> 0.7757` consistent with Theorem 1.

### 5.3 Honest Upper-Envelope Limitation

Because the 1D outer reservoir lacks multi-body gravitational scattering, tidal evolution, and high-order MMR ejections, $a_M/a_R$ remains in `1.02`–`1.31` rather than expanding to `~2.15` (Salmon & Canup 2012) or `7.66`–`9.52 R_E` (Couturier et al. 2026 Table 3). Consequently, our absolute $\eta$ values act as a **conservative dynamical upper envelope** (and $M_{d,\min}$ as a lower bound); Theorem 1 quantifies the shift directly ($\Delta\eta \approx -0.3$ to $-0.4$ when $a_M/a_R$ moves from `1.07` to `2.15`).

---

## 6. Read-Only Legacy Archive Audit & Primary-Source Audit

- **Legacy audit (`data/legacy_audit.json`, `raw_rows_redistributed = 0`):** Across `16,384` legacy rows (`4` tasks), `case 0` leaves `57.53%` unaccreted at arbitrary stop `t = 30`, `corr(eta, init) = +0.9986` (driven by cell-mass nonlinearity & autocatalytic capture), and at `x0 = 1.35` raising vapor fraction from `20%` to `85%` *increases* $\eta$ by `+0.007164 ± 0.000100` (`corr(eta, cooling) = +0.066`), reversing the physical sign.
- **Primary-source audit (`data/primary_source_audit.json`):** `14` computed checks (`9` `MATCH`, `5` `FLAGGED_DISCREPANCY`) plus `12` `manual_reading_only` entries (including paywalled Downey & Canup 2026, `10.1016/j.icarus.2026.117208`, verified via Crossref metadata without bypassing ScienceDirect HTTP `403`).
