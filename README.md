# PC-11237 · Lunar accretion efficiency of a two-phase protolunar disk

Strictly scoped **partial result** toward **PC-11237** (`PC-011237`).

## Scope

Full 3D smoothed-particle hydrodynamics coupled with multi-body collisional fragmentation, radiative two-phase hydrodynamics, long-term tidal migration, and mean-motion/evection resonance capture remains strictly **open**.

This repository delivers:

1. **Theorem 1** (`src/prove_theorem_1.py`, `data/theorem1_bounds.json`) — Generalized 3-reservoir angular-momentum accretion ceiling $\eta_{\max}(\ell_0, X_M, f_{\rm esc}, e_M, \delta\ell_{\rm tide})$, minimum lunar-mass disk thresholds $M_{d,\min}$, exact SymPy proof of the Ward & Canup (2000) / Salmon & Canup (2012) Appendix A uniform-$\Sigma$ ODE (verifying $f(x)$ identically and exact angular-momentum flux balance), and 80-dps `mpmath` Goldreich–Tremaine (1980) inner Lindblad resonance coefficients $c_m$ ($m=2,\dots,12$).
2. **Theorem 2** (`src/prove_theorem_2.py`, `data/theorem2_two_phase.json`) — Exact two-phase silicate thermodynamics retaining the $8/9$ prefactor in $\nu_{\rm TS} = \frac{8}{9}\frac{\sigma_{\rm SB}T_p^4}{\sigma\Omega^2}$, plus the **Vertically Stratified Two-Phase Attractor & Lindblad Torque Suppression Theorem**: global Lyapunov stability of $\sigma_l^* = \sigma_{\rm trans}(r, T_p)$, closed-form relaxation integral, viscous-couple parity with well-mixed disks, effective viscosity boost $\sigma/\sigma_l^*$, and resonant-shepherding torque suppression $\Gamma_{\rm strat}/\Gamma_{\rm mix} = \min(1, \sigma_l^*/\sigma)$.
3. **Theorem 3** (`src/prove_theorem_3.py`, `data/theorem3_pde_martingale.json`) — Exact coordinate transform of Lynden-Bell & Pringle (1974) to $x = \sqrt{r/R_\oplus}$, the **Exact Martingale Roche-vs-Earth Exit-Probability Theorem** (with and without Lindblad torque), exact radiation-limited interior pile-up rate $\partial_t \Sigma = 28 \sigma_{\rm SB} T_p^4 r / (G M_\oplus)$, exact finite-domain Bessel $J_{\pm 1/4}$ eigenmodes, and exact algebraic audit of the legacy `solve.cpp` discrete operator.
4. **Theorem 4** (`src/prove_theorem_4.py`, `data/theorem4_gas_drag.json`) — Aerodynamic gas-drag stopping time, exact Keplerian inspiral solution, clump survival boundary $R_{p,\rm crit}(f_{v,0}, t_{\rm cool}, t_d)$, and 80-dps verification of Nakajima et al. (2024, `arXiv:2404.18145`) and Canup et al. (2021, `arXiv:2103.02045`) Eq. (4.2).
5. **Theorem 5 & Zero-Dependency ISO C++17 Solver** (`src/disk_solver.cpp`, `src/prove_theorem_5.py`, `data/disk_solver_results.json`, `data/theorem5_synthesis.json`) — Unconditionally positive, symmetric-positive-definite Backward-Euler tridiagonal solver in $x = \sqrt{r/R_\oplus}$ conserving mass to `1.46e-14` and angular momentum to `1.88e-14` across all `240` runs, matching 80-dps `mpmath` $c_m$ to `2.10e-14`, confirming exact `4.00x` $O(\Delta x^2)$ convergence (`N = 32, 64, 128, 256`), machine-zero Martingale agreement (`2.16e-15`–`3.28e-15`), and paired `stratified` vs `well-mixed` phase diagrams (`stratified` beats `well-mixed` in `95/100` parameter pairs).
6. **Read-only legacy audit** (`src/audit_legacy.py`, `data/legacy_audit.json`) — Summary diagnostics only (`raw_rows_redistributed = 0`), documenting 6 concrete bugs/limitations in the legacy synthetic script.
7. **Dynamic primary-source audit** (`src/audit_primary_sources.py`, `data/primary_source_audit.json`) — `14` computed checks (`5` programmatically flagged discrepancies, zero hardcoded `verified`/`confirmed` booleans) strictly separated from `12` `manual_reading_only` entries.

## Quick Verification

Requires `g++` (ISO C++17), `python3`, `sympy`, `mpmath`, and `python-flint`:

```bash
bash verify.sh
```

`verify.sh` refuses `PYTHONOPTIMIZE` / `python3 -O`, verifies `manifest.json` SHA-256 digests and forbids `.pdf`/`.tex`/`.bib`/`.pyc`/`.pyo`, compiles `src/disk_solver.cpp` with `-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`, replays all `240` C++17 runs asserting byte-identical JSON output, re-runs all 5 theorem verifiers + legacy summary check + primary-source audit, executes `26` adversarial tamper and refusal tests, and confirms `PYC_COUNT=0`.

## Headline Results

- **Primary-source errata confirmed via rendered PDF pages (not redistributed):**
  - Salmon & Canup (2012, `arXiv:1210.0932`, p. 28): Eq. (23) prints $\sqrt{2a_1/a_R}-1$ instead of $\sqrt{2a_1/R_\oplus}-1$, and Eq. (24) prints escape coefficient `-2.3` vs exact conservation `-1.69221` (dropping `-1` gives `-2.36336`). Propagates into LPSC 2025 #2825 Fig. 1 dashed curve.
  - Couturier et al. (2026, A&A 708, A354, p. 3): Eq. (3) prints `(1 - x)` instead of `(x - 1)` in the denominator of $\dot{M}_{f,\mathrm{outer}}$, places negative $f(x)$ in its denominator, and drops $-f(x)$ from $\dot{M}_{f,\mathrm{inner}}$.
  - Salmon & Canup (2012) Eq. (5) omits factor `8/9` from Eq. (4) (`tau_TS = 65.87 yr` exact vs `58.55 yr` omitting `8/9` vs printed `~50 yr`).
  - Canup et al. (2021, `arXiv:2103.02045`, Eq. 4.2, p. 26): literal formula yields `32.74 hr` (`C_D = 1`) or `74.41 hr` (`C_D = 0.44`) vs printed `~10 hr`.
  - Nakajima et al. (2024, `arXiv:2404.18145`, Sec. 1.2, p. 3): exact `R_p(tau_f=1) = 1.6819 km` vs printed `1.8 km` (`6.56%`).
- **Coupled 1D C++17 upper-envelope dynamics (`N = 64`, `200` paired sweep runs + `40` verification/ablation runs):**
  - `stratified` beats `well-mixed` in `95/100` pairs (`mean delta eta = +0.0108`, `max = +0.0388`, cutting $t_{95}$ from `186.0 yr` to `48.2 yr` at $M_d = 2.0 M_L, x_0 = 1.35, f_{v,0} = 0$).
  - Because the 1D outer zone omits multi-body scattering and high-order MMR migration (`a_M/a_R` stays in `1.02`–`1.31` vs `2.15` in Salmon & Canup 2012), our absolute $\eta$ values represent a tight upper envelope; Theorem 1 accounts directly for the `a_M/a_R` shift.
  - Zero vapor viscosity (`alpha_v = 0`) strands `57.6%` of mass in the vapor reservoir at `300 yr`, highlighting the importance of residual vapor turbulence/mixing.

## Files

- `proof.md` — Complete mathematical proofs, tables, and honest scope limitations.
- `log.md` — Chronological development notes and caught bugs.
- `verify.sh` — Reproducible end-to-end verification gate.
- `manifest.json` — SHA-256 manifest (`pc-manifest/1`).
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log.
- `check_output.txt` — Captured stdout from the final double-run verification gate.

## Licensing

Code (`src/`, `verify.sh`): Apache-2.0. Documentation, data summaries, and redacted trace: CC BY 4.0. Zero third-party copyrighted PDFs, LaTeX sources, or raw legacy rows are redistributed.
