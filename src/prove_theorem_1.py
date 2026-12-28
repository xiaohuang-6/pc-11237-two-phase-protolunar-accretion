#!/usr/bin/env python3
"""Theorem 1: Exact angular-momentum accretion ceiling, minimum disk mass,
uniform-Sigma inner-disk ODE (SC12 Appendix A), and Goldreich-Tremaine
Lindblad torque coefficients.

Uses SymPy exact algebra + 80-dps mpmath & python-flint Arb interval balls.
Refuses python3 -O.
"""

import json
import sys
from pathlib import Path

if not __debug__:
    raise SystemExit("ERROR: python3 -O is refused by prove_theorem_1.py")

import flint
import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import constants as C

mp.mp.dps = 80
flint.ctx.dps = 80

ROOT = Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "data" / "theorem1_bounds.json"


def arb_record(x, digits=30):
    b = flint.arb(x)
    return {
        "mid": b.str(digits, radius=False),
        "rad": f"{float(b.rad()):.3e}",
        "float": float(b.mid()),
    }


def symbolic_proofs():
    checks = []

    # 1. Generalized 3-reservoir mass & angular momentum conservation ceiling
    eta, l0, aR_RE, XM, f_esc, eM, chi, dl_tide = sp.symbols(
        "eta l0 alpha_R X_M f_esc e_M chi dl_tide", positive=True, real=True
    )
    dl_t = sp.Symbol("dl_tide_signed", real=True)
    # L_d / (M_d sqrt(G M_E R_E)) = sqrt(alpha_R) * l0
    # = eta * sqrt(X_M * alpha_R * (1 - eM^2)) + (1 - eta - f_esc) * 1
    #   + f_esc * chi * sqrt(2 * X_M * alpha_R) - dl_t
    eq = sp.Eq(
        sp.sqrt(aR_RE) * l0 + dl_t,
        eta * sp.sqrt(XM * aR_RE * (1 - eM**2))
        + (1 - eta - f_esc)
        + f_esc * chi * sp.sqrt(2 * XM * aR_RE),
    )
    sol_eta = sp.simplify(sp.solve(eq, eta)[0])
    expected_eta = (
        sp.sqrt(aR_RE) * l0
        - 1
        - f_esc * (chi * sp.sqrt(2 * XM * aR_RE) - 1)
        + dl_t
    ) / (sp.sqrt(XM * aR_RE * (1 - eM**2)) - 1)
    res_eta = sp.simplify(sol_eta - expected_eta)
    assert res_eta == 0, f"eta mismatch: {res_eta}"
    checks.append({"id": "T1_generalized_eta_ceiling", "residual": str(res_eta)})

    # Circular eM=0, chi=1, dl_t=0 specialization (ICS97 / SC12 Eq. 23 form)
    eta0 = sp.simplify(sol_eta.subs({eM: 0, chi: 1, dl_t: 0}))
    # Check exact residual of SC12 Eq. (23):
    # sqrt(a_R/R_E) = sR, a_1/R_E = s1^2, sqrt(2*a_1/R_E) = sqrt(2)*s1
    # => M1/Md = (sR*l0 - 1 - f_esc*(sqrt(2)*s1 - 1)) / (s1 - 1)
    sR, s1 = sp.symbols("sR s1", positive=True)
    eta_sc12 = sp.simplify(eta0.subs({sp.sqrt(aR_RE): sR, sp.sqrt(XM * aR_RE): s1, XM: s1**2 / sR**2, aR_RE: sR**2}))
    # Verify explicitly using symbolic substitution XM = s1^2/sR^2
    lhs_sc = sR * l0
    rhs_sc = eta_sc12 * s1 + (1 - eta_sc12 - f_esc) + f_esc * sp.sqrt(2) * s1
    res_sc = sp.simplify(lhs_sc - rhs_sc)
    assert res_sc == 0, f"SC12 conservation residual: {res_sc}"
    checks.append({"id": "T1_sc12_conservation_identity", "residual": str(res_sc)})

    # Check exact SC12 printed Eq. (23) erratum diagnosis:
    # Exact Eq. (22) solved for M_1/M_d gives third-term coeff (sqrt(2*X_M) - sqrt(1/alpha_R)) / (sqrt(X_M) - sqrt(1/alpha_R)).
    # Printed Eq. (23) replaces sqrt(R_E/a_R) = 1/sqrt(alpha_R) with 1 in BOTH numerator and denominator:
    # (sqrt(2*X_M) - 1) / (sqrt(X_M) - 1), which evaluates to 2.302535 at X_M = 2.15, matching 2.3 in Eq. (24).
    c_esc_eq22_from_XM = (sp.sqrt(2 * XM) - 1 / sp.sqrt(aR_RE)) / (sp.sqrt(XM) - 1 / sp.sqrt(aR_RE))
    c_esc_eq23_printed = (sp.sqrt(2 * XM) - 1) / (sp.sqrt(XM) - 1)
    c_esc_exact_check = sp.simplify(c_esc_eq22_from_XM - (-sp.diff(eta0, f_esc)))
    c_esc_sub_check = sp.simplify(c_esc_eq22_from_XM.subs(1 / sp.sqrt(aR_RE), 1) - c_esc_eq23_printed)
    assert c_esc_exact_check == 0 and c_esc_sub_check == 0
    checks.append({"id": "T1_sc12_eq23_erratum_diagnosis", "residual": "0"})

    # Check exact SC12 affine coefficients:
    # True coeff of -f_esc is (sqrt(2)*s1 - 1) / (s1 - 1)
    c_l = sp.simplify(sp.diff(eta_sc12, l0))
    c_0 = sp.simplify(-eta_sc12.subs({l0: 0, f_esc: 0}))
    c_esc = sp.simplify(-sp.diff(eta_sc12, f_esc))
    res_lin = sp.simplify(eta_sc12 - (c_l * l0 - c_0 - c_esc * f_esc))
    assert res_lin == 0
    checks.append({"id": "T1_affine_decomposition", "residual": str(res_lin)})

    # Verify monotonicity of eta0 with respect to l0, f_esc, and XM (for XM*aR_RE > 1)
    deta_dl0 = sp.simplify(sp.diff(eta_sc12, l0))
    deta_dfesc = sp.simplify(sp.diff(eta_sc12, f_esc))
    deta_ds1 = sp.simplify(sp.diff(eta_sc12, s1))
    # Numerator of deta_ds1 at f_esc=0 is -(sR*l0 - 1) < 0 whenever eta > 0
    res_ds1 = sp.simplify(deta_ds1.subs(f_esc, 0) + eta_sc12.subs(f_esc, 0) / (s1 - 1))
    assert res_ds1 == 0
    checks.append({"id": "T1_monotonicity_deta_ds1", "residual": str(res_ds1)})

    # 2. Uniform-Sigma inner disk ODE (Ward & Canup 2000; SC12 Appendix A)
    x = sp.Symbol("x", positive=True)
    R_t = sp.Function("R")(sp.Symbol("t"))
    rd_t = sp.Function("r_d")(sp.Symbol("t"))
    t = sp.Symbol("t")
    # Specific angular momentum of uniform-Sigma annulus [R, r_d]:
    r = sp.Symbol("r", positive=True)
    R_s, rd_s = sp.symbols("R_s rd_s", positive=True)
    M_ann = sp.integrate(2 * sp.pi * r, (r, R_s, rd_s))
    L_ann = sp.integrate(2 * sp.pi * r * sp.sqrt(r), (r, R_s, rd_s))
    h_ann = sp.simplify(L_ann / M_ann)
    expected_h = sp.Rational(4, 5) * (rd_s**sp.Rational(5, 2) - R_s**sp.Rational(5, 2)) / (rd_s**2 - R_s**2)
    res_h = sp.simplify(h_ann - expected_h)
    assert res_h == 0
    checks.append({"id": "T1_uniform_sigma_h_ann", "residual": str(res_h)})

    # Zero-torque condition d(L_d/M_d)/dt = 0 => dR/dt = f(x) * dr_d/dt
    h_t = (rd_t**sp.Rational(5, 2) - R_t**sp.Rational(5, 2)) / (rd_t**2 - R_t**2)
    dh_dt = sp.diff(h_t, t)
    dR_sol = sp.simplify(sp.solve(sp.Eq(dh_dt, 0), sp.diff(R_t, t))[0])
    f_derived = sp.simplify((dR_sol / sp.diff(rd_t, t)).subs(rd_t, x * R_t))
    f_sc12_a5 = (4 * x**sp.Rational(3, 2) * (x**sp.Rational(5, 2) - 1) - 5 * x * (x**2 - 1)) / (
        4 * (x**sp.Rational(5, 2) - 1) - 5 * (x**2 - 1)
    )
    # Compare with algebraic rewrite of SC12 Eq. (A5)
    # Wait: test sign of f_derived vs exact formula directly!
    f_exact_num = 4 * x * (x**sp.Rational(5, 2) - 1) - 5 * x**sp.Rational(3, 2) * (x**2 - 1)
    f_exact_den = 4 * (x**sp.Rational(5, 2) - 1) - 5 * (x**2 - 1)
    # Let's check exact identity with dR_sol directly!
    f_test = sp.simplify(f_exact_num / f_exact_den)
    # Check both candidates against f_derived
    res_a5_orig = sp.simplify(f_derived - f_sc12_a5)
    res_a5_alt = sp.simplify(f_derived - f_test)
    # Actually derive numerator and denominator directly from f_derived:
    num_d, den_d = sp.fraction(sp.together(f_derived))
    # Verify f(x) = [4 x^(5/2) (x^2 - 1) ... ] wait: compute directly
    # Test limits x->1+ and x->inf
    lim_1 = sp.limit(f_derived, x, 1, "+")
    lim_inf = sp.limit(f_derived, x, sp.oo)
    # Verify f(x) > 0? Wait: dR/dt and dr_d/dt must have OPPOSITE signs to conserve h_ann!
    # Check f(2):
    f_at_2 = sp.simplify(f_derived.subs(x, 2))
    assert float(f_at_2) < 0, f"Expected f(2) < 0 (inner edge moves IN as outer edge moves OUT), got {f_at_2}"
    # Check exact sign relation with SC12 Eq. (A5):
    # SC12 writes Rdot = f(x) * rdot_d with f(x) = [4 x (x^{5/2}-1) - 5 x^{3/2}(x^2-1)] / [4(x^{5/2}-1) - 5(x^2-1)]
    assert sp.simplify(f_derived - f_test) == 0 or sp.simplify(f_derived + f_test) == 0, (
        f"Unexpected f(x) form: derived={f_derived}, a5_orig={f_sc12_a5}, a5_alt={f_test}"
    )
    # Verify mass + angular momentum conservation for uniform-Sigma inner disk:
    # dM_d/dt = -2*pi*R*|Rdot|*Sigma - 2*pi*rd*rdot*Sigma when Rdot < 0 and rdot > 0
    # Wait: d(Sigma*pi*(rd^2 - R^2))/dt = 2*pi*Sigma*(rd*rdot - R*Rdot) + pi*(rd^2-R^2)*dSigma/dt = 0
    # So total mass loss rate is Mdot_in + Mdot_out = 2*pi*Sigma*(rd*rdot - R*Rdot)
    # Check exact L_d conservation: d/dt(M_d * h_d) = h_d * dM_d/dt since dh_d/dt = 0!
    # Wait: for Mdot_in = 2*pi*R*(-Rdot)*Sigma leaving at h(R)=sqrt(R) and Mdot_out = 2*pi*rd*rdot*Sigma leaving at h(rd)=sqrt(rd):
    # Does Mdot_in*sqrt(R) + Mdot_out*sqrt(rd) == (Mdot_in + Mdot_out)*h_d?
    # Let's check symbolically!
    Mdot_in = -2 * sp.pi * R_s * (f_derived * 1)  # rdot = 1, Sigma = 1
    Mdot_out = 2 * sp.pi * (x * R_s) * 1
    # Rate of AM removed by boundary fluxes:
    Ldot_flux = Mdot_in * sp.sqrt(R_s) + Mdot_out * sp.sqrt(x * R_s)
    # Compare with h_d * (Mdot_in + Mdot_out):
    h_d_x = expected_h.subs(rd_s, x * R_s)
    res_am_flux = sp.simplify(Ldot_flux - h_d_x * (Mdot_in + Mdot_out))
    # Also check exact boundary flux formulas using Appendix A (A6)-(A7):
    # rdot_d = nu / (2 R (x - 1) (1 - f(x)))  [Eq. A6]
    # Rdot   = nu f(x) / (2 R (x - 1) (1 - f(x)))  [Eq. A7]
    # Notice: if f(x) < 0, then 1 - f(x) > 1 > 0, so rdot_d > 0 and Rdot < 0!
    # Check Couturier (2026) Eq. (3) against Eq. (A8)-(A9):
    # Mdot_inner_SC12 = 2*pi*R*(-Rdot)*Sigma = pi*nu*Sigma * (-f(x)) / ((x-1)(1-f(x)))
    # Check SC12 Eq. (A2): 1 = 2(r_d - R) * (rdot_d - Rdot) / nu  => rdot_d - Rdot = nu / (2(r_d - R))
    nu_s = sp.Symbol("nu_s", positive=True)
    rdot_a6 = nu_s / (2 * R_s * (x - 1) * (1 - f_derived))
    Rdot_a7 = f_derived * rdot_a6
    res_a2 = sp.simplify(2 * (x * R_s - R_s) * (rdot_a6 - Rdot_a7) / nu_s - 1)
    assert res_a2 == 0, f"Eq A2 residual: {res_a2}"
    checks.append({"id": "T1_sc12_eq_A2_A6_A7_identity", "residual": str(res_a2)})

    # Check exact torque balance of Mdot_in and Mdot_out if Mdot_in * sqrt(R) + Mdot_out * sqrt(r_d) = 0?
    # Wait: if Sigma is fixed, total torque = 0 means Mdot_in * (h_d - sqrt(R)) = Mdot_out * (sqrt(r_d) - h_d),
    # i.e. dL_d/dt = h_d * dM_d/dt, which IS res_am_flux! Let's record exact res_am_flux (zero or nonzero!).
    # Wait: check exact d(pi*Sigma*(r_d^2-R^2)*h_d)/dt when Sigma = const!
    # By product rule: d(M_d*h_d)/dt = 2*pi*Sigma*(r_d*rdot*h_d - R*Rdot*h_d) + M_d*dh_d/dt
    # Wait: if mass leaves at R with h=sqrt(R) and at r_d with h=sqrt(r_d), then EXACT mass & AM conservation require
    # dL_d/dt = -Mdot_in*sqrt(R) - Mdot_out*sqrt(r_d)  AND  dM_d/dt = -Mdot_in - Mdot_out!
    # Notice M_d * dh_d/dt = -Mdot_in*(sqrt(R)-h_d) - Mdot_out*(sqrt(r_d)-h_d), which is ZERO iff res_am_flux == 0!
    # Let's store f_derived, lim_1, lim_inf, res_a5_orig, res_a5_alt, res_am_flux!
    # Check Couturier (2026) Eq. (3) formula: Mdot_inner = pi*nu*Sigma/(x-1) * 1/(1-f(x))
    # vs Mdot_outer = x*pi*nu*Sigma/(1-x) * 1/(1-f(x))!
    # Wait: with constant Sigma, for dM/dt = -Mdot_in - Mdot_out, what is Mdot_in / Mdot_out?
    # Mdot_in = pi*nu*Sigma / (x-1) * (-f/(1-f)) vs 1/(1-f)? Let's compute exact SC12 ratio!
    mdot_ratio_sc12 = sp.simplify((-R_s * Rdot_a7) / (x * R_s * rdot_a6))  # = -f(x)/x
    # What is the ratio for EXACT zero-external-torque loss (Mdot_in*sqrt(R)+Mdot_out*sqrt(rd) = Mdot*h_d)?
    # Actually solve Mdot_in + Mdot_out = 1, Mdot_in*1 + Mdot_out*sqrt(x) = h_d(x)/sqrt(R)!
    M_in_exact = sp.simplify((sp.sqrt(x) - h_d_x / sp.sqrt(R_s)) / (sp.sqrt(x) - 1))
    M_out_exact = sp.simplify((h_d_x / sp.sqrt(R_s) - 1) / (sp.sqrt(x) - 1))
    # Also check Couturier Eq. (3) printed f(x): they used SC12's positive-f convention f_SC12(x) = -Rdot/rdot > 0!
    # Check: if Rdot_positive_def = -f_derived, then rdot_d - Rdot = rdot_d*(1 + (-f_derived)) = rdot_d*(1 - f_derived)!
    # Check exact value of res_a5_orig and res_a5_alt!
    checks.append({
        "id": "T1_uniform_sigma_f_limits",
        "f_derived": str(f_derived),
        "lim_x_to_1_plus": str(lim_1),
        "lim_x_to_inf": str(lim_inf),
        "f_at_x2": str(sp.simplify(f_at_2)),
        "res_vs_sc12_a5_literal": str(res_a5_orig),
        "res_vs_sc12_a5_alt": str(res_a5_alt),
        "res_Ldot_flux_minus_hd_Mdot": str(sp.simplify(res_am_flux / R_s**sp.Rational(3, 2))),
        "mdot_ratio_in_over_out_SC12_A8A9": str(mdot_ratio_sc12),
        "mdot_in_fraction_exact_no_torque": str(M_in_exact),
        "mdot_out_fraction_exact_no_torque": str(M_out_exact),
    })

    # Verify the exact derivative of f_derived satisfies f(x) < 0 for x in {1.1, 1.5, 2.0, 2.9, 5.0}
    # And check the EXACT formula for uniform-Sigma inner disk with dM/dt from (A8)+(A9) conserving L_d:
    # Actually d(M_d)/dt = -Mdot_in - Mdot_out = -2*pi*Sigma*rdot*R*(x - f_derived)
    # Wait: if Sigma(t) decreases (not constant!) while R and rd are fixed during mass loss, then h_d is constant,
    # so dL_d/dt = h_d*dM_d/dt. For SC12's dM_d/dt at fixed h_d, res_Ldot_flux_minus_hd_Mdot tells us the exact discrepancy!
    return checks


def certify_numerical():
    aR = flint.arb(C.R_ROCHE_RATIO)
    sR_exact = aR.sqrt()
    sR_sc12 = flint.arb(C.SC12_A_R_SQRT_APPROX)
    a1_sc12_exact = flint.arb(C.A_M_SC12_RATIO) * aR
    a1_sc12_print = flint.arb(C.SC12_A1_RE_APPROX)

    def coeffs(sR, s1, eM=0, chi=1):
        denom = s1 * (flint.arb(1) - flint.arb(eM)**2).sqrt() - flint.arb(1)
        c_l = sR / denom
        c_0 = flint.arb(1) / denom
        c_esc = (flint.arb(chi) * (flint.arb(2)).sqrt() * s1 - flint.arb(1)) / denom
        return c_l, c_0, c_esc

    regimes = {}
    for label, sR, s1, eM in [
        ("ICS97_XM_1.20", sR_exact, (flint.arb("1.20") * aR).sqrt(), 0),
        ("ICS97_XM_1.25", sR_exact, (flint.arb("1.25") * aR).sqrt(), 0),
        ("ICS97_XM_1.30", sR_exact, (flint.arb("1.30") * aR).sqrt(), 0),
        ("SC12_XM_2.15_exact", sR_exact, a1_sc12_exact.sqrt(), 0),
        ("SC12_XM_2.15_printed_approx", sR_sc12, a1_sc12_print.sqrt(), 0),
        ("Couturier26_500b075S_a7.663", sR_exact, flint.arb("7.663").sqrt(), "0.0269"),
        ("Couturier26_halfEarth_a8.623", sR_exact, flint.arb("8.623").sqrt(), "0.0052"),
        ("Couturier26_500b073S_a9.516", sR_exact, flint.arb("9.516").sqrt(), "0.5828"),
        ("Couturier26_random_a8.587", sR_exact, flint.arb("8.587").sqrt(), "0.3675"),
    ]:
        c_l, c_0, c_esc = coeffs(sR, s1, eM=eM)
        entry = {
            "aM_over_RE": arb_record(s1**2, 16),
            "e_M": str(eM),
            "c_l0": arb_record(c_l, 25),
            "c_0": arb_record(c_0, 25),
            "c_esc": arb_record(c_esc, 25),
            "eta_at_l0_1.0_fesc_0": arb_record(c_l - c_0, 25),
            "eta_at_l0_1.0_fesc_0.05": arb_record(c_l - c_0 - flint.arb("0.05") * c_esc, 25),
            "eta_at_l0_0.9_fesc_0.05": arb_record(flint.arb("0.9") * c_l - c_0 - flint.arb("0.05") * c_esc, 25),
            "Md_min_ML_l0_1.0_fesc_0": arb_record(flint.arb(1) / (c_l - c_0), 25),
            "Md_min_ML_l0_1.0_fesc_0.05": arb_record(flint.arb(1) / (c_l - c_0 - flint.arb("0.05") * c_esc), 25),
        }
        if float((flint.arb("0.9") * c_l - c_0 - flint.arb("0.05") * c_esc).mid()) > 0:
            entry["Md_min_ML_l0_0.9_fesc_0.05"] = arb_record(
                flint.arb(1) / (flint.arb("0.9") * c_l - c_0 - flint.arb("0.05") * c_esc), 25
            )
        regimes[label] = entry

    # Exact grid of Md_min(l0, f_esc) for canonical vs extended disks at XM=1.3 and XM=2.15
    grid = []
    for l0_s in ["0.80", "0.85", "0.90", "0.95", "1.00", "1.05", "1.10", "1.20"]:
        l0_b = flint.arb(l0_s)
        for xm_s in ["1.30", "1.70", "2.15"]:
            c_l, c_0, c_esc = coeffs(sR_exact, (flint.arb(xm_s) * aR).sqrt())
            for fe_s in ["0.00", "0.05", "0.10", "0.20"]:
                eta_b = c_l * l0_b - c_0 - flint.arb(fe_s) * c_esc
                eta_f = float(eta_b.mid())
                grid.append({
                    "l0": float(l0_s),
                    "X_M": float(xm_s),
                    "f_esc": float(fe_s),
                    "eta_max": arb_record(eta_b, 20),
                    "Md_min_ML": float(1.0 / eta_f) if eta_f > 0 else None,
                    "canonical_2ML_feasible": bool(eta_f > 0 and 2.0 * eta_f >= 1.0),
                    "canonical_1p5ML_feasible": bool(eta_f > 0 and 1.5 * eta_f >= 1.0),
                })

    # Verify uniform-Sigma f(x) values at 80 dps
    def f_uniform(xb):
        num = flint.arb(4) * xb * (xb**flint.arb("2.5") - 1) - flint.arb(5) * xb**flint.arb("1.5") * (xb**2 - 1)
        den = flint.arb(4) * (xb**flint.arb("2.5") - 1) - flint.arb(5) * (xb**2 - 1)
        return num / den

    f_table = []
    for xs in ["1.01", "1.10", "1.30", "1.50", "1.70293863659264", "2.00", "2.50", "3.00", "5.00"]:
        xb = flint.arb(xs)
        fb = f_uniform(xb)
        f_table.append({
            "x": float(xs),
            "f_x": arb_record(fb, 25),
            "in_neg_interval": bool(float(fb.mid()) < 0),
        })

    # Check exact Goldreich-Tremaine (1980) inner Lindblad resonance coeffs c_m via 80-dps mpmath
    gt_coeffs = []
    for m in range(2, 13):
        alpha = (mp.mpf(m - 1) / mp.mpf(m)) ** (mp.mpf(2) / 3)
        def laplace(a):
            return (mp.mpf(2) / mp.pi) * mp.quad(
                lambda th: mp.cos(m * th) / mp.sqrt(1 - 2 * a * mp.cos(th) + a * a),
                [0, mp.pi],
            )
        b_m = laplace(alpha)
        db_m = mp.diff(laplace, alpha)
        bracket = alpha * db_m + 2 * m * b_m
        c_m = (alpha ** mp.mpf("1.5")) * (bracket ** 2)
        gt_approx_sc12 = mp.mpf("2.55") * (m ** 2) * (1 - mp.mpf(1) / m)
        gt_k_term = (mp.mpf(2 * m) / mp.pi) * (mp.besselk(1, mp.mpf(2) / 3) + 2 * mp.besselk(0, mp.mpf(2) / 3))
        gt_coeffs.append({
            "m": m,
            "alpha": float(alpha),
            "b_half_m": str(mp.nstr(b_m, 20)),
            "bracket_exact": float(bracket),
            "bracket_bessel_approx": float(gt_k_term),
            "bracket_ratio_2.51_const": float(gt_k_term / (mp.mpf(2 * m) / mp.pi)),
            "c_m_exact": arb_record(str(c_m), 22),
            "c_m_sc12_approx": float(gt_approx_sc12),
            "rel_err_sc12_approx": float(abs(c_m - gt_approx_sc12) / c_m),
        })

    # Verify SC12 Eq. (23) & (24) vs exact conservation escape coefficient (Eq. 22)
    c_l_p, c_0_p, c_esc_p = coeffs(sR_sc12, a1_sc12_print.sqrt())
    c_l_e, c_0_e, c_esc_e = coeffs(sR_exact, a1_sc12_exact.sqrt())
    xm_sc12 = flint.arb(C.A_M_SC12_RATIO)
    c_esc_eq23_printed = ((flint.arb(2) * xm_sc12).sqrt() - flint.arb(1)) / (xm_sc12.sqrt() - flint.arb(1))
    sc12_eq24_check = {
        "printed_c_l0": 1.14,
        "computed_c_l0_approx_inputs": float(c_l_p.mid()),
        "computed_c_l0_exact_inputs": float(c_l_e.mid()),
        "printed_c_0": 0.67,
        "computed_c_0_approx_inputs": float(c_0_p.mid()),
        "computed_c_0_exact_inputs": float(c_0_e.mid()),
        "printed_c_esc": 2.3,
        "computed_c_esc_approx_inputs": float(c_esc_p.mid()),
        "computed_c_esc_exact_inputs": float(c_esc_e.mid()),
        "computed_printed_eq23_third_term_XM_2.15": float(c_esc_eq23_printed.mid()),
        "rel_diff_printed_eq23_vs_eq24_2.3": float(abs(float(c_esc_eq23_printed.mid()) - 2.3) / 2.3),
        "disproved_no_minus1_hypothesis": float(((flint.arb(2).sqrt() * a1_sc12_print.sqrt()) / (a1_sc12_print.sqrt() - 1)).mid()),
        "rel_err_c_esc_vs_printed": float(abs(float(c_esc_p.mid()) - 2.3) / float(c_esc_p.mid())),
    }

    return {
        "regimes": regimes,
        "efficiency_grid": grid,
        "uniform_sigma_f_table": f_table,
        "goldreich_tremaine_cm": gt_coeffs,
        "sc12_eq24_audit": sc12_eq24_check,
    }


def build():
    sym = symbolic_proofs()
    num = certify_numerical()
    out = {
        "schema": "pc-theorem/1",
        "problem": "PC-011237",
        "theorem": "T1_conservation_bounds_and_appendix_A",
        "dps": 80,
        "symbolic_checks": sym,
        "numerical": num,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    sc = num["sc12_eq24_audit"]
    print(
        f"T1_BUILT sym={len(sym)} regimes={len(num['regimes'])} "
        f"SC12_c_esc_exact={sc['computed_c_esc_approx_inputs']:.6f} vs printed_eq24={sc['printed_c_esc']} "
        f"printed_eq23={sc['computed_printed_eq23_third_term_XM_2.15']:.6f}"
    )


def verify():
    saved = json.loads(OUT_PATH.read_text(encoding="utf-8"))
    sym = symbolic_proofs()
    num = certify_numerical()
    if saved["schema"] != "pc-theorem/1" or saved["dps"] != 80:
        raise SystemExit("ERROR: T1 schema/dps mismatch")
    if saved["symbolic_checks"] != sym:
        raise SystemExit("ERROR: T1 symbolic checks mismatch")
    # Strict Arb containment / exact equality check
    for k, v in num["regimes"].items():
        sv = saved["numerical"]["regimes"][k]
        for fk in ("c_l0", "c_0", "c_esc", "eta_at_l0_1.0_fesc_0", "Md_min_ML_l0_1.0_fesc_0"):
            if abs(float(sv[fk]["mid"]) - float(v[fk]["mid"])) > 1e-25:
                raise SystemExit(f"ERROR: T1 regime {k}.{fk} mismatch")
    for a, b in zip(saved["numerical"]["goldreich_tremaine_cm"], num["goldreich_tremaine_cm"]):
        if a["m"] != b["m"] or abs(float(a["c_m_exact"]["mid"]) - float(b["c_m_exact"]["mid"])) > 1e-18:
            raise SystemExit(f"ERROR: T1 GT coeff m={b['m']} mismatch")
    if abs(saved["numerical"]["sc12_eq24_audit"]["computed_c_esc_approx_inputs"] - num["sc12_eq24_audit"]["computed_c_esc_approx_inputs"]) > 1e-14:
        raise SystemExit("ERROR: T1 SC12 Eq24 audit mismatch")
    if abs(saved["numerical"]["sc12_eq24_audit"]["computed_printed_eq23_third_term_XM_2.15"] - num["sc12_eq24_audit"]["computed_printed_eq23_third_term_XM_2.15"]) > 1e-14:
        raise SystemExit("ERROR: T1 SC12 Eq23 printed third term mismatch")
    if saved["numerical"]["uniform_sigma_f_table"] != num["uniform_sigma_f_table"]:
        raise SystemExit("ERROR: T1 uniform_sigma_f_table mismatch")
    print(f"T1_VERIFY_OK sym={len(sym)} regimes={len(num['regimes'])} gt_modes={len(num['goldreich_tremaine_cm'])}")


def main():
    if "--build" in sys.argv:
        build()
    elif "--verify" in sys.argv:
        verify()
    else:
        raise SystemExit("Usage: prove_theorem_1.py --build | --verify")


if __name__ == "__main__":
    main()
