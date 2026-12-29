# PC-11237 · Lunar accretion efficiency of a two-phase protolunar disk

Strictly scoped **partial result** toward **PC-11237** (`PC-011237`).

## Scope

Full 3D smoothed-particle hydrodynamics coupled with multi-body collisional fragmentation, radiative two-phase hydrodynamics, long-term tidal migration, and mean-motion/evection resonance capture remains strictly **open**.

This repository delivers:

1. **Theorem 1** (`src/prove_theorem_1.py`, `data/theorem1_bounds.json`) — Generalized 3-reservoir angular-momentum accretion ceiling $\eta_{\max}(\ell_0, X_M, f_{\rm esc}, e_M, \delta\ell_{\rm tide})$, minimum lunar-mass disk thresholds $M_{d,\min}$, exact SymPy proof of the Ward & Canup (2000) / Salmon & Canup (2012) Appendix A uniform-$\Sigma$ ODE and Eq. (23)/(24) erratum diagnosis (`8/8` exact checks), and 80-dps `mpmath` Goldreich–Tremaine (1980) inner Lindblad resonance coefficients $c_m$ ($m=2,\dots,12$).
2. **Theorem 2** (`src/prove_theorem_2.py`, `data/theorem2_two_phase.json`) — Exact two-phase silicate thermodynamics retaining the $8/9$ prefactor in $\nu_{\rm TS} = \frac{8}{9}\frac{\sigma_{\rm SB}T_p^4}{\sigma\Omega^2}$, plus the **Vertically Stratified Two-Phase Attractor & Lindblad Torque Suppression Theorem** (local algebraic identity on the uniform plateau $\sigma_l = \sigma_l^*$).
3. **Theorem 3** (`src/prove_theorem_3.py`, `data/theorem3_pde_martingale.json`) — Exact coordinate transform of Lynden-Bell & Pringle (1974) to $x = \sqrt{r/R_\oplus}$, exact Martingale exit-probability law, radiation-limited interior pile-up rate $\partial_t \Sigma = 28 \sigma_{\rm SB} T_p^4 r / (G M_\oplus)$, exact finite-domain Bessel $J_{\pm 1/4}$ eigenmodes, and algebraic audit of legacy `solve.cpp`.
4. **Theorem 4** (`src/prove_theorem_4.py`, `data/theorem4_gas_drag.json`) — Aerodynamic gas-drag stopping time, exact Keplerian inspiral solution, clump survival boundary $R_{p,\rm crit}(f_{v,0}, t_{\rm cool}, t_d)$, and 80-dps verification of Nakajima et al. (2024, `arXiv:2404.18145`) and Canup et al. (2021, `arXiv:2103.02045`) Eq. (4.2).
5. **Theorem 5 & Zero-Dependency ISO C++17 Solver (`pc-cpp-disk/3`)** (`src/disk_solver.cpp`, `src/prove_theorem_5.py`, `data/disk_solver_results.json`, `data/theorem5_synthesis.json`) — Unconditionally positive, strictly column-diagonally-dominant **M-matrix Backward-Euler tridiagonal solver** coupling viscous LBP diffusion and **unclipped** Goldreich–Tremaine inner Lindblad resonant torques (`torque_limiter_present = false`, `torque_clip_count = 0` across all `340` runs) with coupled Picard phase exchange, exact `erf` initial cell masses, passive inner- vs outer-origin provenance tracers (`max_f_inner_provenance_excess = -7.99e-4 < 0`), lumped outer-disk solid/vapor closure (`t_acc = 0.15 yr`, explicitly logged and ablated across `0.05, 0.15, 0.50, 1.50 yr`), and vapor feeling zero resonant torque (`bv = 0` in stratified mode, per LPSC 2025 `#2825`). Conserves mass to `8.87e-14` and angular momentum to `7.65e-14`, matches 80-dps `mpmath` $c_m$ to `2.10e-14`, confirms `4.00x` $O(\Delta x^2)$ const-$\nu$ convergence, and demonstrates full-model convergence across `N = 32, 64, 128, 256, 512` (`5.7e-5`–`2.4e-4` span on `128–512`) and `dt_scale = 4.0, 2.0, 1.0, 0.5, 0.25`.
6. **Read-only legacy audit** (`src/audit_legacy.py`, `data/legacy_audit.json`) — Summary diagnostics only (`raw_rows_redistributed = 0`), documenting 6 concrete bugs/limitations in the legacy synthetic script.
7. **Dynamic primary-source audit** (`src/audit_primary_sources.py`, `data/primary_source_audit.json`) — `14` computed checks (`9` `MATCH`, `5` `FLAGGED_DISCREPANCY`, zero hardcoded booleans) strictly separated from `12` `manual_reading_only` entries.

## Quick Verification

Requires `g++` (ISO C++17), `python3`, `sympy`, `mpmath`, and `python-flint`:

```bash
bash verify.sh
```

`verify.sh` refuses `PYTHONOPTIMIZE` / `python3 -O`, verifies `manifest.json` SHA-256 digests and forbids `.pdf`/`.tex`/`.bib`/`.pyc`/`.pyo`, compiles `src/disk_solver.cpp` with `-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`, replays all `340` C++17 runs asserting byte-identical JSON output, re-runs all 5 theorem verifiers + legacy summary check + primary-source audit, executes `31` adversarial tamper and refusal tests, and confirms `PYC_COUNT=0`.

## Headline Results

- **Primary-source errata confirmed via rendered PDF pages (not redistributed):**
  - Salmon & Canup (2012, `arXiv:1210.0932`, p. 28): Eq. (23) prints $(\sqrt{2a_1/a_R}-1)/(\sqrt{a_1/a_R}-1)$ — placing `1` where $\sqrt{R_\oplus/a_R}$ belongs in both numerator and denominator of the third term. Literally evaluated at $a_1/a_R = 2.15$, Eq. (23) gives $(\sqrt{4.3}-1)/(\sqrt{2.15}-1) = 2.302535$, matching `2.3` in Eq. (24) directly (not from dropping `-1` from Eq. (22), which gives `2.363363`), whereas exact Eq. (22) conservation yields **`1.692213`** (`1.690910` at $a_R=2.9 R_\oplus, a_1=2.15 a_R$). Propagates into LPSC 2025 `#2825` Fig. 1 dashed curve.
  - Couturier et al. (2026, A&A 708, A354, p. 3): Eq. (3) prints `(1 - x)` instead of `(x - 1)` in the denominator of $\dot{M}_{f,\mathrm{outer}}$, places negative $f(x)$ in its denominator, and drops $-f(x)$ from $\dot{M}_{f,\mathrm{inner}}$.
  - Salmon & Canup (2012) Eq. (5) omits factor `8/9` from Eq. (4) (`tau_TS = 65.87 yr` exact vs `58.55 yr` omitting `8/9` vs printed `~50 yr`).
  - Canup et al. (2021, `arXiv:2103.02045`, Eq. 4.2, p. 26): literal formula yields `32.74 hr` (`C_D = 1`) or `74.41 hr` (`C_D = 0.44`) vs printed `~10 hr`.
  - Nakajima et al. (2024, `arXiv:2404.18145`, Sec. 1.2, p. 3): exact `R_p(tau_f=1) = 1.6819 km` vs printed `1.8 km` (`6.56%`).
- **Coupled 1D C++17 dynamics (rev-2, unclipped M-matrix GT torque, `N = 128`, `340` total runs):**
  - Turning unclipped GT torque ON shifts `mix` $\eta$ by `-0.2973` (`0.8540 -> 0.5566`, pushing $a_M/a_R$ to the exact `2:1` ILR cutoff `1.5875`) and `strat` by `-0.1280` (`0.8538 -> 0.7258`, `a_M/a_R: 1.0342 -> 1.1988`); `torque_scale = 0.01..100` varies `mix` across `0.5954..0.5541` (`0.0413` span) and `strat` across `0.7490..0.7003` (`0.0486` span).
  - Full-model convergence: at `x0=1.69, fv=0.50`, `strat - mix = +0.17014, +0.16955, +0.16924, +0.16910, +0.16905` across `N = 32, 64, 128, 256, 512` (at `x0=1.52, fv=0.85`: `+0.17611..+0.17607`).
  - Origin-tracked `f_inner` drops for `M_d = 2.0, x0 = 1.98, f_v0 = 0.85` from buggy `0.861` to **`0.0222` (`mix`) / `0.0289` (`strat`)**, strictly below `f_inner_upper_bound = 0.0240 / 0.0314`.
  - Earlier `95/100`, *"dynamically confirming Theorem 2"*, *"upper bound"*, and *"naturally reverse or erase"* claims are explicitly **withdrawn**. The stratified gain (`97/100`, mean `+0.0696` at `t_acc = 0.15 yr`) is strictly conditional on our 1D closure (vapor feels zero resonant torque per LPSC 2025 `#2825`, $\alpha_v = 10^{-4}$ where $\alpha_v = 0$ eliminates the gain without reversing it, fixed `f_esc = 0.05`, single lumped outer reservoir with phenomenological `t_acc = 0.15 yr`, and no N-body scattering). Varying `t_acc` across `0.05, 0.15, 0.50, 1.50 yr` moves individual `strat - mix` differences by up to `0.063` (`0.05 yr`), `0.080` (`0.50 yr`), and `0.164` (`1.50 yr`, raising `mix` $\eta$ from `0.5746` to `0.6686` at `Md=2.0, x0=1.69, fv=0.85`) while keeping the 100-pair average near `+0.07` (`+0.0631..+0.0722` at `N=64`). The sign difference from **Downey & Canup (2026, *Icarus* `459`, `117208`)** — whose readable abstract reports stratified inner layers lower the final Moon mass by `20%` on average — is reported as **unexplained**.

## Files

- `proof.md` — Complete mathematical proofs, tables, convergence data, and Downey & Canup (2026) comparison.
- `log.md` — Chronological development notes and caught bugs (including rev-1).
- `verify.sh` — Reproducible end-to-end verification gate.
- `manifest.json` — SHA-256 manifest (`pc-manifest/1`).
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log.
- `check_output.txt` — Captured stdout from the final double-run verification gate.

## Licensing

Code (`src/`, `verify.sh`): Apache-2.0. Documentation, data summaries, and redacted trace: CC BY 4.0. Zero third-party copyrighted PDFs, LaTeX sources, or raw legacy rows are redistributed.
