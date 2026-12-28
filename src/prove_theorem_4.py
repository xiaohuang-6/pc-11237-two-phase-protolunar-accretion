#!/usr/bin/env python3
"""Theorem 4: Aerodynamic gas-drag inspiral barrier, survival window for
streaming-instability clumps (~100 km), and Nakajima et al. (2024) primary-
source quantitative verification.

Uses SymPy exact algebra + 80-dps mpmath & python-flint Arb interval balls.
Refuses python3 -O.
"""

import json
import sys
from pathlib import Path

if not __debug__:
    raise SystemExit("ERROR: python3 -O is refused by prove_theorem_4.py")

import flint
import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import constants as C

mp.mp.dps = 80
flint.ctx.dps = 80

ROOT = Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "data" / "theorem4_gas_drag.json"


def arb_record(x, digits=30):
    b = flint.arb(x)
    return {
        "mid": b.str(digits, radius=False),
        "rad": f"{float(b.rad()):.3e}",
        "float": float(b.mid()),
    }


def symbolic_proofs():
    checks = []
    tau_f, eta, vK, r, rho_p, R_p, rho_g, C_D = sp.symbols(
        "tau_f eta v_K r rho_p R_p rho_g C_D", positive=True
    )
    # Nakajima+24 Eq. (1) with v_{r,g} = 0
    v_r = -2 * eta * vK / (tau_f + 1 / tau_f)
    # Maximum inward drift speed occurs at tau_f = 1 with |v_r| = eta * v_K
    dv_dtau = sp.simplify(sp.diff(-v_r, tau_f))
    crit = sp.solve(sp.Eq(dv_dtau, 0), tau_f)
    assert crit == [1], f"Unexpected critical tau_f: {crit}"
    vmax = sp.simplify((-v_r).subs(tau_f, 1))
    assert sp.simplify(vmax - eta * vK) == 0
    checks.append({"id": "T4_peak_drift_at_tau_f_eq_1", "residual": "0"})

    # Nakajima+24 Eq. (5): tau_f = Omega * (m v_rel / F_D), with m = (4/3)*pi*rho_p*R_p^3,
    # F_D = (C_D/2)*pi*rho_g*R_p^2*v_rel^2, v_rel = eta*v_K, Omega = v_K / r
    m_p = sp.Rational(4, 3) * sp.pi * rho_p * R_p**3
    v_rel = eta * vK
    F_D = C_D * sp.pi * rho_g * R_p**2 * v_rel**2 / 2
    Om = vK / r
    tau_derived = sp.simplify(Om * m_p * v_rel / F_D)
    tau_nak24_eq5 = sp.Rational(8, 3) * rho_p * R_p / (C_D * eta * rho_g * r)
    res_tau = sp.simplify(tau_derived - tau_nak24_eq5)
    assert res_tau == 0
    checks.append({"id": "T4_nak24_eq5_stopping_time", "residual": str(res_tau)})

    # Radius at tau_f = 1 in Newton regime
    R_tau1 = sp.solve(sp.Eq(tau_nak24_eq5, 1), R_p)[0]
    res_rt1 = sp.simplify(R_tau1 - sp.Rational(3, 8) * C_D * eta * rho_g * r / rho_p)
    assert res_rt1 == 0
    checks.append({"id": "T4_R_p_at_tau_f_eq_1", "residual": str(res_rt1)})

    # Exact radial-drift timescale t_drift = r / |v_r| = r*(tau_f + tau_f^-1)/(2*eta*v_K)
    t_drift = r * (tau_f + 1 / tau_f) / (2 * eta * vK)
    # In the large-body limit (tau_f >> 1), t_drift ~ (4 rho_p R_p) / (3 C_D eta^2 rho_g v_K)
    t_drift_large = sp.simplify(r * tau_nak24_eq5 / (2 * eta * vK))
    expected_large = sp.Rational(4, 3) * rho_p * R_p / (C_D * eta**2 * rho_g * vK)
    res_large = sp.simplify(t_drift_large - expected_large)
    assert res_large == 0
    checks.append({"id": "T4_large_body_drift_timescale", "residual": str(res_large)})

    # Exact critical clump survival radius when t_drift_large = t_cool
    t_cool = sp.Symbol("t_cool", positive=True)
    R_crit = sp.solve(sp.Eq(expected_large, t_cool), R_p)[0]
    res_rc = sp.simplify(R_crit - sp.Rational(3, 4) * C_D * eta**2 * rho_g * vK * t_cool / rho_p)
    assert res_rc == 0
    checks.append({"id": "T4_critical_clump_survival_radius", "residual": str(res_rc)})

    # Exact critical gas density (and hence vapor fraction f_v,crit) for a given clump radius R_p
    rho_g_crit = sp.solve(sp.Eq(expected_large, t_cool), rho_g)[0]
    res_rhogc = sp.simplify(rho_g_crit - sp.Rational(4, 3) * rho_p * R_p / (C_D * eta**2 * vK * t_cool))
    assert res_rhogc == 0
    checks.append({"id": "T4_critical_gas_density", "residual": str(res_rhogc)})

    # Exact mass-doubling competition: R_p(t) = R_0 * exp(t / (3 t_d)), rho_g(t) = rho_g0 * exp(-t / t_cool)
    # In tau_f >> 1 limit, r_0 - r(t) = int_0^t (C_D eta^2 rho_g0 v_K r / (4 rho_p R_0)) * exp(-t*(1/t_cool + 1/(3*t_d))) dt
    # Wait: effective decay timescale is t_eff = 1 / (1/t_cool + 1/(3*t_d))
    t_d, t = sp.symbols("t_d t", positive=True)
    rate_exp = 1 / t_cool + 1 / (3 * t_d)
    int_decay = sp.integrate(sp.exp(-rate_exp * t), (t, 0, sp.oo))
    res_eff = sp.simplify(int_decay - 1 / rate_exp)
    assert res_eff == 0
    checks.append({"id": "T4_exact_growth_cooling_effective_time", "residual": str(res_eff)})

    # Exact survival condition (no inspiral from r_0 to a_R before disk clears) for fixed r_0->v_K approx:
    # ln(r_0 / a_R) > (t_eff / t_drift_0) => R_{0,min} = (3/4) * C_D * eta^2 * rho_g0 * v_K * t_eff / (rho_p * ln(r_0 / a_R))
    r0, aR_s = sp.symbols("r_0 a_R", positive=True)
    lam_ln = sp.log(r0 / aR_s)
    # Test exact logarithmic integration for constant v_K? No, dr/r = -v_r/r dt; with v_K(r) = sqrt(GM/r),
    # v_r / r = -A * r^(-1/2) => d(r^(1/2))/dt = -(A/2) => r(t)^(1/2) = r_0^(1/2) - (A/2) t_eff
    GM = sp.Symbol("GM", positive=True)
    A = sp.Rational(3, 4) * C_D * eta**2 * rho_g * sp.sqrt(GM) / rho_p
    r_f = sp.Function("r_f")(t)
    # Verify exact solution of dr/dt = -A * r^(1/2)
    r_sol = (sp.sqrt(r0) - A * t / 2) ** 2
    res_rsol = sp.simplify(sp.diff(r_sol, t) + A * (sp.sqrt(r0) - A * t / 2))
    assert res_rsol == 0
    checks.append({"id": "T4_exact_keplerian_inspiral_trajectory", "residual": str(res_rsol)})

    return checks


def certify_numerical():
    G = flint.arb(C.G_CGS)
    sigSB = flint.arb(C.SIGMA_SB_CGS)
    ME = flint.arb(C.M_EARTH_G)
    ML = flint.arb(C.M_MOON_G)
    RE = flint.arb(C.R_EARTH_CM)
    kB = flint.arb(C.K_B_CGS)
    day = flint.arb(C.SEC_PER_DAY)
    yr = flint.arb(C.SEC_PER_YEAR)
    pi = flint.arb.pi()

    # Nakajima et al. (2024, arXiv:2404.18145) benchmark parameters at r = 3 R_E
    rho_g0 = flint.arb(C.NAK24_RHO_G0_CGS)
    rho_p = flint.arb(C.NAK24_RHO_P_CGS)
    r3 = flint.arb(C.NAK24_R_RATIO) * RE
    eta = flint.arb(C.NAK24_ETA)
    T = flint.arb(C.NAK24_T_K)
    d_mol = flint.arb(C.NAK24_D_MOL_CM)
    CD = flint.arb(C.NAK24_CD_NEWTON)
    mu_molar = flint.arb(C.MU_SILICATE_G_MOL)
    Rgas = flint.arb(C.R_GAS_CGS)
    Cp = flint.arb(C.C_P_SILICATE_CGS)
    L_mel = flint.arb(C.L_V_MELOSH07_CGS)
    Tp = flint.arb(C.T_PHOT_DEFAULT_K)

    vK = (G * ME / r3).sqrt()
    Om = vK / r3
    cs = (Rgas * T / mu_molar).sqrt()
    # Gas pressure & mean free path & Re at R_p(tau_f=1)
    R_tau1_cm = (flint.arb(3) / 8) * CD * eta * rho_g0 * r3 / rho_p
    R_tau1_km = R_tau1_cm / flint.arb("1e5")
    t_drift_tau1_day = (r3 / (eta * vK)) / day

    # Radiative cooling estimate of Nakajima+24 Sec. 1.2: M_disk*(L + Cp*dT) / (4*pi*r^2*sigma_SB*T_ph^4)
    M_disk_nak = flint.arb(C.NAK24_M_DISK_FRAC) * ME
    dT = flint.arb(C.NAK24_DT_K)
    t_cool_nak_yr = (M_disk_nak * (L_mel + Cp * dT) / (4 * pi * r3**2 * sigSB * Tp**4)) / yr

    # Vertical settling time (Nakajima+24 Sec. 1.2): v_settle(z) = sqrt(8/(3 C_D) * rho_p R_p / rho_g * Omega^2 z)
    # Exact ODE integral int_0^H dz / v_settle(z) = 2 H / v_settle(H) (also record H / v_settle(H)).
    H = cs / Om
    R_2km = flint.arb("2e5")
    v_settle_2km = ((flint.arb(8) / (3 * CD)) * (rho_p * R_2km / rho_g0) * Om**2 * H).sqrt()
    t_settle_2km_day = (flint.arb(2) * H / v_settle_2km) / day
    t_settle_2km_naive_day = (H / v_settle_2km) / day

    # Mean free path & Reynolds number at R_p = R_tau1
    p_g0 = rho_g0 * Rgas * T / mu_molar
    lam_mfp = kB * T / (flint.arb(2).sqrt() * pi * d_mol**2 * p_g0)
    nu_mol = cs * lam_mfp
    Re_tau1 = (eta * vK * R_tau1_cm) / nu_mol

    # Check 100 km SI clump drift time & critical survival radius & f_v,crit
    clump_table = []
    for rp_km_s in ["1.8", "10", "50", "100", "250", "500", "1000", "1737.4"]:
        rp_cm = flint.arb(rp_km_s) * flint.arb("1e5")
        tau_f = (flint.arb(8) / 3) * rho_p * rp_cm / (CD * eta * rho_g0 * r3)
        t_dr_day = (r3 * (tau_f + 1 / tau_f) / (2 * eta * vK)) / day
        t_dr_yr = t_dr_day / flint.arb("365.25")
        # Critical vapor fraction relative to rho_g0 = 0.04 g/cm^3 (which corresponds to ~100% vapor)
        # so that t_drift >= t_cool_nak_yr (and also vs 100 yr!)
        fv_crit_10yr = t_dr_yr / t_cool_nak_yr
        fv_crit_100yr = t_dr_yr / flint.arb(100)
        clump_table.append({
            "R_p_km": float(rp_km_s),
            "tau_f": arb_record(tau_f, 18),
            "t_drift_days": arb_record(t_dr_day, 18),
            "t_drift_yr": arb_record(t_dr_yr, 18),
            "survives_10yr_full_vapor": bool(float(t_dr_yr.mid()) >= float(t_cool_nak_yr.mid())),
            "survives_100yr_full_vapor": bool(float(t_dr_yr.mid()) >= 100.0),
            "f_v_crit_vs_tcool_nak": float(min(1.0, float(fv_crit_10yr.mid()))),
            "f_v_crit_vs_100yr": float(min(1.0, float(fv_crit_100yr.mid()))),
        })

    # Critical R_p for survival against t_cool_nak and 100 yr (with and without doubling t_d = 1 day, 100 yr)
    # Note: exact Keplerian inspiral from r_0 = 3.5 R_E to a_R = 2.9 R_E:
    r0_in = flint.arb("3.5") * RE
    aR_in = flint.arb(C.R_ROCHE_RATIO) * RE
    def r_crit_for_teff(t_eff_s, rho_g_val):
        # sqrt(r0) - sqrt(aR) = (A/2)*t_eff, A = (3/4)*CD*eta^2*rho_g*sqrt(GM)/(rho_p * R_p)
        return (flint.arb(3) / 8) * CD * eta**2 * rho_g_val * (G * ME).sqrt() * t_eff_s / (
            rho_p * (r0_in.sqrt() - aR_in.sqrt())
        )

    survival_boundaries = []
    for fv_s in ["0.01", "0.05", "0.10", "0.20", "0.50", "0.85", "1.00"]:
        rg = flint.arb(fv_s) * rho_g0
        # Pure cooling (no growth): t_eff = t_cool_nak * fv_s (scales linearly with vapor mass!)
        t_cool_fv = t_cool_nak_yr * yr * flint.arb(fv_s)
        rc_no_growth_km = r_crit_for_teff(t_cool_fv, rg) / flint.arb("1e5")
        # With growth t_d = 1 day (0.00274 yr)
        t_d_1d = day
        t_eff_1d = flint.arb(1) / (flint.arb(1) / t_cool_fv + flint.arb(1) / (3 * t_d_1d)) if float(fv_s) > 0 else flint.arb(0)
        rc_growth_1d_km = r_crit_for_teff(t_eff_1d, rg) / flint.arb("1e5")
        # With growth t_d = 1 yr
        t_eff_1yr = flint.arb(1) / (flint.arb(1) / t_cool_fv + flint.arb(1) / (3 * yr))
        rc_growth_1yr_km = r_crit_for_teff(t_eff_1yr, rg) / flint.arb("1e5")
        survival_boundaries.append({
            "f_v0": float(fv_s),
            "rho_g_g_cm3": float(rg.mid()),
            "t_cool_fv_yr": float((t_cool_fv / yr).mid()),
            "R_crit_no_growth_km": arb_record(rc_no_growth_km, 16),
            "R_crit_td_1day_km": arb_record(rc_growth_1d_km, 16),
            "R_crit_td_1yr_km": arb_record(rc_growth_1yr_km, 16),
            "clump_100km_survives_no_growth": bool(100.0 >= float(rc_no_growth_km.mid())),
        })

    # Literal Canup+21 (2103.02045 Sec. 4.4, Eq. 4.2) formula:
    # tau_GD = (8 / (3 C_D)) * (1 / Omega) * (rho * R / sigma_G) * (r / H)^3  with C_D ~ 1 (and also C_D = 0.44)
    sig_g_c21 = flint.arb("1e6")
    r_c21 = flint.arb(C.R_ROCHE_RATIO) * RE
    Om_c21 = (G * ME / r_c21**3).sqrt()
    R_1km = flint.arb("1e5")
    tau_gd_cd1_hr = ((flint.arb(8) / 3) * (flint.arb(1) / Om_c21) * (rho_p * R_1km / sig_g_c21) * (flint.arb(1) / flint.arb("0.3"))**3) / flint.arb("3600")
    tau_gd_cd044_hr = tau_gd_cd1_hr / CD

    return {
        "nakajima2024_audit": {
            "v_K_cm_s": arb_record(vK, 20),
            "H_km": arb_record(H / flint.arb("1e5"), 18),
            "R_tau1_km_printed_1.8": arb_record(R_tau1_km, 20),
            "t_drift_tau1_days_printed_1.21": arb_record(t_drift_tau1_day, 20),
            "t_cool_yr_printed_10": arb_record(t_cool_nak_yr, 20),
            "t_settle_2km_days_printed_0.22": arb_record(t_settle_2km_day, 20),
            "t_settle_2km_naive_H_over_v_days": arb_record(t_settle_2km_naive_day, 20),
            "Re_at_tau1": arb_record(Re_tau1, 18),
            "mfp_cm": arb_record(lam_mfp, 18),
        },
        "canup2021_1km_check": {
            "tau_gd_literal_CD1_hr": arb_record(tau_gd_cd1_hr, 16),
            "tau_gd_literal_CD044_hr": arb_record(tau_gd_cd044_hr, 16),
            "t_drift_1km_hr_printed_10": arb_record(tau_gd_cd1_hr, 16),
        },
        "clump_drift_table": clump_table,
        "survival_boundaries": survival_boundaries,
    }


def build():
    sym = symbolic_proofs()
    num = certify_numerical()
    out = {
        "schema": "pc-theorem/1",
        "problem": "PC-011237",
        "theorem": "T4_gas_drag_inspiral_barrier_and_survival_window",
        "dps": 80,
        "symbolic_checks": sym,
        "numerical": num,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    na = num["nakajima2024_audit"]
    c100 = [x for x in num["clump_drift_table"] if x["R_p_km"] == 100.0][0]
    print(
        f"T4_BUILT sym={len(sym)} R_tau1={na['R_tau1_km_printed_1.8']['float']:.4f}km "
        f"t_dr={na['t_drift_tau1_days_printed_1.21']['float']:.4f}d "
        f"t_cool={na['t_cool_yr_printed_10']['float']:.4f}yr "
        f"t_dr(100km)={c100['t_drift_days']['float']:.2f}d"
    )


def verify():
    saved = json.loads(OUT_PATH.read_text(encoding="utf-8"))
    sym = symbolic_proofs()
    num = certify_numerical()
    if saved["symbolic_checks"] != sym:
        raise SystemExit("ERROR: T4 symbolic checks mismatch")
    for k in num["nakajima2024_audit"]:
        if abs(float(saved["numerical"]["nakajima2024_audit"][k]["mid"]) - float(num["nakajima2024_audit"][k]["mid"])) > 1e-14:
            raise SystemExit(f"ERROR: T4 nakajima2024_audit.{k} mismatch")
    for a, b in zip(saved["numerical"]["clump_drift_table"], num["clump_drift_table"]):
        if abs(float(a["t_drift_days"]["mid"]) - float(b["t_drift_days"]["mid"])) > 1e-14:
            raise SystemExit("ERROR: T4 clump_drift_table mismatch")
    for a, b in zip(saved["numerical"]["survival_boundaries"], num["survival_boundaries"]):
        if abs(float(a["R_crit_no_growth_km"]["mid"]) - float(b["R_crit_no_growth_km"]["mid"])) > 1e-14:
            raise SystemExit("ERROR: T4 survival_boundaries mismatch")
    print(f"T4_VERIFY_OK sym={len(sym)} clumps={len(num['clump_drift_table'])}")


def main():
    if "--build" in sys.argv:
        build()
    elif "--verify" in sys.argv:
        verify()
    else:
        raise SystemExit("Usage: prove_theorem_4.py --build | --verify")


if __name__ == "__main__":
    main()
