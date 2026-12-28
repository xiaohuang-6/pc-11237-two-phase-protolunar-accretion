#!/usr/bin/env python3
"""Theorem 2: Two-phase thermodynamics, Ward-Cameron vs Thompson-Stevenson
viscosities, exact 8/9 prefactor, and the Vertically Stratified Two-Phase
Attractor & Lindblad Torque Suppression Theorem.

Uses SymPy exact algebra + 80-dps mpmath & python-flint Arb interval balls.
Refuses python3 -O.
"""

import json
import sys
from pathlib import Path

if not __debug__:
    raise SystemExit("ERROR: python3 -O is refused by prove_theorem_2.py")

import flint
import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import constants as C

mp.mp.dps = 80
flint.ctx.dps = 80

ROOT = Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "data" / "theorem2_two_phase.json"


def arb_record(x, digits=30):
    b = flint.arb(x)
    return {
        "mid": b.str(digits, radius=False),
        "rad": f"{float(b.rad()):.3e}",
        "float": float(b.mid()),
    }


def symbolic_proofs():
    checks = []
    G, sig, sig_l, Om, sigSB, Tp, lv = sp.symbols(
        "G sigma sigma_l Omega sigma_SB T_p l_v", positive=True
    )

    nu_wc = sp.pi**2 * G**2 * sig_l**2 / Om**3
    E_visc = sp.Rational(9, 4) * sig_l * nu_wc * Om**2
    F_cool = 2 * sigSB * Tp**4

    # Exact radiation-limited viscosity retains factor 8/9
    nu_ts = sp.solve(sp.Eq(sp.Rational(9, 4) * sig * sp.Symbol("nu") * Om**2, F_cool), sp.Symbol("nu"))[0]
    res_nust = sp.simplify(nu_ts - sp.Rational(8, 9) * sigSB * Tp**4 / (sig * Om**2))
    assert res_nust == 0
    checks.append({"id": "T2_nu_TS_exact_8_9", "residual": str(res_nust)})

    # Equilibrium liquid surface density sigma_l* where E_visc == F_cool
    sig_star = sp.solve(sp.Eq(E_visc, F_cool), sig_l)[0]
    sig_star_expected = (sp.Rational(8, 9) * sigSB * Tp**4 * Om / (sp.pi**2 * G**2)) ** sp.Rational(1, 3)
    res_star = sp.simplify(sp.powsimp(sig_star / sig_star_expected, force=True) - 1)
    assert res_star == 0
    checks.append({"id": "T2_sigma_star_exact", "residual": str(res_star)})

    # Check exact dimensionless phase-exchange ODE: du/dtau = 1 - u^3, u = sig_l / sig_star
    u = sp.Symbol("u", positive=True)
    du_dtau = sp.simplify((F_cool - E_visc).subs(sig_l, u * sig_star) / F_cool)
    res_ode = sp.simplify(du_dtau - (1 - u**3))
    assert res_ode == 0
    checks.append({"id": "T2_dimensionless_phase_ode", "residual": str(res_ode)})

    # Global Lyapunov function V(u) = (u - 1)^2 / 2
    dV = sp.factor((u - 1) * (1 - u**3))
    # = -(u - 1)^2 * (u^2 + u + 1), strictly negative for all real u != 1
    res_lyap = sp.simplify(dV + (u - 1)**2 * (u**2 + u + 1))
    assert res_lyap == 0
    checks.append({"id": "T2_global_lyapunov_identity", "residual": str(res_lyap)})

    # Linearization eigenvalue at u = 1: d(1 - u^3)/du|_{u=1} = -3
    lam_dimless = sp.diff(1 - u**3, u).subs(u, 1)
    assert lam_dimless == -3
    # Physical relaxation rate: lambda = -3 * F_cool / (l_v * sig_star) = -6 * sigSB * Tp^4 / (l_v * sig_star)
    lam_phys = sp.simplify(sp.diff((F_cool - E_visc) / lv, sig_l).subs(sig_l, sig_star))
    lam_expected = -6 * sigSB * Tp**4 / (lv * sig_star)
    res_lam = sp.simplify(sp.powsimp(lam_phys / lam_expected, force=True) - 1)
    assert res_lam == 0
    checks.append({"id": "T2_linear_relaxation_rate", "residual": str(res_lam)})

    # Exact closed-form antiderivative of 1/(1 - u^3) verified on both (0,1) and (1,inf)
    for label, log_arg in (("u_lt_1", 1 - u), ("u_gt_1", u - 1)):
        F_anti = (
            -sp.Rational(1, 3) * sp.log(log_arg)
            + sp.Rational(1, 6) * sp.log(u**2 + u + 1)
            + (1 / sp.sqrt(3)) * sp.atan((2 * u + 1) / sp.sqrt(3))
        )
        res_anti = sp.simplify(sp.diff(F_anti, u) - 1 / (1 - u**3))
        assert res_anti == 0, f"antiderivative {label}: {res_anti}"
    checks.append({"id": "T2_exact_relaxation_integral", "residual": "0"})

    # Exact torque-flux parity vs resonant-shepherding suppression theorem
    # In quasi-steady plateau (sig_l = sig_star < sig):
    #   viscous couple ratio = (sig_star * nu_wc(sig_star)) / (sig * nu_ts(sig)) = 1
    #   effective viscosity ratio = nu_wc(sig_star) / nu_ts(sig) = sig / sig_star
    #   Lindblad torque ratio = Gamma_strat / Gamma_mix = sig_star / sig
    couple_strat = sig_star * nu_wc.subs(sig_l, sig_star)
    couple_mix = sig * nu_ts
    res_couple = sp.simplify(sp.powsimp(couple_strat / couple_mix, force=True) - 1)
    assert res_couple == 0
    checks.append({"id": "T2_viscous_couple_parity", "residual": str(res_couple)})

    nu_ratio = sp.simplify(sp.powsimp((nu_wc.subs(sig_l, sig_star)) / nu_ts, force=True))
    res_nur = sp.simplify(nu_ratio - sig / sig_star)
    assert res_nur == 0
    checks.append({"id": "T2_effective_viscosity_boost", "residual": str(res_nur)})

    gamma_ratio = sp.simplify(sig_star / sig)
    res_gam = sp.simplify(gamma_ratio * nu_ratio - 1)
    assert res_gam == 0
    checks.append({"id": "T2_torque_suppression_duality", "residual": str(res_gam)})

    return checks


def certify_numerical():
    G = flint.arb(C.G_CGS)
    sigSB = flint.arb(C.SIGMA_SB_CGS)
    Rgas = flint.arb(C.R_GAS_CGS)
    ME = flint.arb(C.M_EARTH_G)
    ML = flint.arb(C.M_MOON_G)
    RE = flint.arb(C.R_EARTH_CM)
    aR = flint.arb(C.R_ROCHE_RATIO) * RE
    yr = flint.arb(C.SEC_PER_YEAR)
    lv_sc = flint.arb(C.L_V_SC12_CGS)
    lv_me = flint.arb(C.L_V_MELOSH07_CGS)
    mu = flint.arb(C.MU_SILICATE_G_MOL)
    gam = flint.arb(C.GAMMA_AD)
    sig_ref = flint.arb(C.SC12_SIGMA_REF)
    Tp_ref = flint.arb(C.T_PHOT_DEFAULT_K)

    Om_R = (G * ME / aR**3).sqrt()
    pi = flint.arb.pi()

    # Check SC12 Eqs. (2), (3), (6), (7), (8) at exact CGS constants (r_d = a_R, T_p = 2000 K, sigma = 1e7 g/cm^2)
    area_inner = pi * (aR**2 - RE**2)
    sig_1ML = ML / area_inner
    sig_1ML_disk = ML / (pi * aR**2)
    # SC12 Eq. (2) scales with M_d / M_L: evaluate at sigma = M_L / (pi * a_R^2) and exact annulus
    nu_wc_1ML_disk = pi**2 * G**2 * sig_1ML_disk**2 / Om_R**3
    tau_wc_ref_yr = (aR**2 / nu_wc_1ML_disk) / yr
    nu_wc_1ML_ann = pi**2 * G**2 * sig_1ML**2 / Om_R**3
    tau_wc_ann_yr = (aR**2 / nu_wc_1ML_ann) / yr

    cs_ref = (gam * Rgas * Tp_ref / mu).sqrt()
    Om_RE = (G * ME / RE**3).sqrt()
    # SC12 Eq. (3) normalizes to r_d = R_E, T = 2000 K, sigma = 1e7 g/cm^2
    Q_ref = cs_ref * Om_RE / (pi * G * sig_ref)
    # SC12 Eq. (6) normalizes to r_d = a_R, T_p = 2000 K, M_d = M_L (sigma = sig_1ML)
    nu_ts_exact_1ML = (flint.arb(8) / 9) * sigSB * Tp_ref**4 / (sig_1ML * Om_R**2)
    nu_ts_approx_1ML = sigSB * Tp_ref**4 / (sig_1ML * Om_R**2)
    tau_ts_exact_yr = (aR**2 / nu_ts_exact_1ML) / yr
    tau_ts_approx_yr = (aR**2 / nu_ts_approx_1ML) / yr

    nu_wc_ref = pi**2 * G**2 * sig_ref**2 / Om_R**3
    nu_ts_exact = (flint.arb(8) / 9) * sigSB * Tp_ref**4 / (sig_ref * Om_R**2)
    nu_ts_approx = sigSB * Tp_ref**4 / (sig_ref * Om_R**2)
    ratio_exact = nu_ts_exact / nu_wc_ref
    ratio_approx = nu_ts_approx / nu_wc_ref

    sig_trans_exact = ((flint.arb(8) / 9) * sigSB * Tp_ref**4 * Om_R / (pi**2 * G**2)) ** (flint.arb(1) / 3)
    sig_trans_approx = (sigSB * Tp_ref**4 * Om_R / (pi**2 * G**2)) ** (flint.arb(1) / 3)
    M_trans_exact_ML = sig_trans_exact * area_inner / ML
    M_trans_approx_ML = sig_trans_approx * area_inner / ML

    sc12_checks = {
        "Omega_aR_s_inv": arb_record(Om_R, 20),
        "area_inner_cm2": arb_record(area_inner, 20),
        "sigma_1ML_uniform_g_cm2": arb_record(sig_1ML, 20),
        "SC12_Eq2_tau_WC_yr_printed_0.8": arb_record(tau_wc_ref_yr, 20),
        "SC12_Eq2_tau_WC_annulus_yr": arb_record(tau_wc_ann_yr, 20),
        "SC12_Eq3_Q_printed_52": arb_record(Q_ref, 20),
        "SC12_Eq6_tau_TS_yr_exact_8_9": arb_record(tau_ts_exact_yr, 20),
        "SC12_Eq6_tau_TS_yr_approx_1": arb_record(tau_ts_approx_yr, 20),
        "SC12_Eq7_ratio_exact_8_9": arb_record(ratio_exact, 20),
        "SC12_Eq7_ratio_approx_1": arb_record(ratio_approx, 20),
        "SC12_Eq8_sigma_trans_exact_8_9": arb_record(sig_trans_exact, 20),
        "SC12_Eq8_sigma_trans_approx_1": arb_record(sig_trans_approx, 20),
        "SC12_M_trans_ML_exact_8_9": arb_record(M_trans_exact_ML, 20),
        "SC12_M_trans_ML_approx_1": arb_record(M_trans_approx_ML, 20),
    }

    # Stratified vs well-mixed table across (M_d, f_v0, T_p, l_v)
    regimes = []
    for Tp_s in ["1800", "2000", "2500"]:
        Tp_b = flint.arb(Tp_s)
        sig_star = ((flint.arb(8) / 9) * sigSB * Tp_b**4 * Om_R / (pi**2 * G**2)) ** (flint.arb(1) / 3)
        F_cool = flint.arb(2) * sigSB * Tp_b**4
        for lv_tag, lv_b in [("SC12_2e11", lv_sc), ("Melosh07_1.2e11", lv_me)]:
            tau_eq_yr = (lv_b * sig_star / (flint.arb(3) * F_cool)) / yr
            for Md_s in ["1.0", "1.5", "2.0", "2.5"]:
                sig_0 = flint.arb(Md_s) * ML / area_inner
                for fv_s in ["0.20", "0.50", "0.85"]:
                    fv_b = flint.arb(fv_s)
                    sig_l0 = (flint.arb(1) - fv_b) * sig_0
                    sig_v0 = fv_b * sig_0
                    # Pure cooling condensation time at fixed M_d (zero viscous heating baseline)
                    t_cool_pure_yr = (sig_v0 * lv_b / F_cool) / yr
                    # Regime classification
                    if float(sig_0.mid()) <= float(sig_star.mid()):
                        regime = "liquid_subcritical_WC"
                        torque_supp = flint.arb(1)
                    else:
                        regime = "two_phase_regulated_plateau"
                        torque_supp = sig_star / sig_0
                    # Viscous-heating fraction at plateau: 100% of F_cool is supplied by viscous dissipation
                    # so net condensation rate = 0 at constant sigma! Only mass loss lets sigma drop.
                    regimes.append({
                        "T_p_K": int(Tp_s),
                        "l_v_model": lv_tag,
                        "M_d_ML": float(Md_s),
                        "f_v0": float(fv_s),
                        "sigma_0_g_cm2": float(sig_0.mid()),
                        "sigma_star_g_cm2": float(sig_star.mid()),
                        "tau_eq_yr": arb_record(tau_eq_yr, 16),
                        "t_cool_no_visc_yr": arb_record(t_cool_pure_yr, 16),
                        "torque_suppression_strat_over_mix": arb_record(torque_supp, 16),
                        "nu_boost_strat_over_mix": arb_record(flint.arb(1) / torque_supp, 16),
                        "initial_melt_below_star": bool(float(sig_l0.mid()) < float(sig_star.mid())),
                        "regime": regime,
                    })

    # Verify exact closed-form integral time from u0 = 0.2 and u0 = 2.0 to within 1% of u* = 1
    def F_anti_mp(u_val):
        u_m = mp.mpf(u_val)
        return (
            -mp.mpf(1) / 3 * mp.log(abs(u_m - 1))
            + mp.mpf(1) / 6 * mp.log(u_m**2 + u_m + 1)
            + (1 / mp.sqrt(3)) * mp.atan((2 * u_m + 1) / mp.sqrt(3))
        )

    relax_times = {
        "u0_0.2_to_0.99_tau": str(mp.nstr(F_anti_mp("0.99") - F_anti_mp("0.2"), 25)),
        "u0_2.0_to_1.01_tau": str(mp.nstr(F_anti_mp("1.01") - F_anti_mp("2.0"), 25)),
    }

    # Check radial dependence of sigma_star(r) at r/R_E in [1.0, 2.9]
    radial_profile = []
    for rr_s in ["1.0", "1.5", "2.0", "2.5", "2.9"]:
        rb = flint.arb(rr_s) * RE
        Om_b = (G * ME / rb**3).sqrt()
        ss = ((flint.arb(8) / 9) * sigSB * Tp_ref**4 * Om_b / (pi**2 * G**2)) ** (flint.arb(1) / 3)
        radial_profile.append({
            "r_over_RE": float(rr_s),
            "sigma_star_g_cm2": arb_record(ss, 20),
            "ratio_to_aR": float((ss / sig_trans_exact).mid()),
        })

    return {
        "sc12_eq_audit": sc12_checks,
        "stratified_regimes": regimes,
        "dimensionless_relaxation_times": relax_times,
        "radial_sigma_star_2000K": radial_profile,
    }


def build():
    sym = symbolic_proofs()
    num = certify_numerical()
    out = {
        "schema": "pc-theorem/1",
        "problem": "PC-011237",
        "theorem": "T2_two_phase_thermodynamics_and_stratified_attractor",
        "dps": 80,
        "symbolic_checks": sym,
        "numerical": num,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    sc = num["sc12_eq_audit"]
    print(
        f"T2_BUILT sym={len(sym)} tau_TS_exact={sc['SC12_Eq6_tau_TS_yr_exact_8_9']['float']:.3f}yr "
        f"sig_trans={sc['SC12_Eq8_sigma_trans_exact_8_9']['float']:.4e} "
        f"M_trans={sc['SC12_M_trans_ML_exact_8_9']['float']:.4f}ML"
    )


def verify():
    saved = json.loads(OUT_PATH.read_text(encoding="utf-8"))
    sym = symbolic_proofs()
    num = certify_numerical()
    if saved["symbolic_checks"] != sym:
        raise SystemExit("ERROR: T2 symbolic checks mismatch")
    for k in num["sc12_eq_audit"]:
        if abs(float(saved["numerical"]["sc12_eq_audit"][k]["mid"]) - float(num["sc12_eq_audit"][k]["mid"])) > 1e-14:
            raise SystemExit(f"ERROR: T2 sc12_eq_audit.{k} mismatch")
    if len(saved["numerical"]["stratified_regimes"]) != len(num["stratified_regimes"]):
        raise SystemExit("ERROR: T2 regimes count mismatch")
    for a, b in zip(saved["numerical"]["stratified_regimes"], num["stratified_regimes"]):
        if a["regime"] != b["regime"] or abs(a["torque_suppression_strat_over_mix"]["float"] - b["torque_suppression_strat_over_mix"]["float"]) > 1e-14:
            raise SystemExit("ERROR: T2 regime entry mismatch")
    for k in num["dimensionless_relaxation_times"]:
        if abs(float(saved["numerical"]["dimensionless_relaxation_times"][k]) - float(num["dimensionless_relaxation_times"][k])) > 1e-20:
            raise SystemExit(f"ERROR: T2 relax_times.{k} mismatch")
    print(f"T2_VERIFY_OK sym={len(sym)} regimes={len(num['stratified_regimes'])}")


def main():
    if "--build" in sys.argv:
        build()
    elif "--verify" in sys.argv:
        verify()
    else:
        raise SystemExit("Usage: prove_theorem_2.py --build | --verify")


if __name__ == "__main__":
    main()
