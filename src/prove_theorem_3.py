#!/usr/bin/env python3
"""Theorem 3: Continuum Lynden-Bell & Pringle (1974) PDE in x = sqrt(r/R_E),
exact Martingale Roche-vs-Earth exit-probability theorem (with & without
Lindblad resonant torque), radiation-limited pile-up sign proof, exact
Bessel J_{+-1/4} Sturm-Liouville modes, and algebraic audit of legacy solve.cpp.

Uses SymPy exact algebra + 80-dps mpmath & python-flint Arb interval balls.
Refuses python3 -O.
"""

import json
import sys
from pathlib import Path

if not __debug__:
    raise SystemExit("ERROR: python3 -O is refused by prove_theorem_3.py")

import flint
import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import constants as C

mp.mp.dps = 80
flint.ctx.dps = 80

ROOT = Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "data" / "theorem3_pde_martingale.json"


def arb_record(x, digits=30):
    b = flint.arb(x)
    return {
        "mid": b.str(digits, radius=False),
        "rad": f"{float(b.rad()):.3e}",
        "float": float(b.mid()),
    }


def symbolic_proofs():
    checks = []
    x, RE, G, ME, sigSB, Tp = sp.symbols("x R_E G M_E sigma_SB T_p", positive=True)
    r = RE * x**2
    # Linear mass density M_x = dM/dx = 2*pi*r*Sigma*(dr/dx) = 4*pi*RE^2*x^3*Sigma
    Sig = sp.Function("Sigma")(x)
    nu = sp.Function("nu")(x)
    # Chain rule: d/dr = (1 / (2*RE*x)) * d/dx
    def ddr(expr):
        return sp.diff(expr, x) / (2 * RE * x)

    # Lynden-Bell & Pringle (1974): dSigma/dt = (3/r) d/dr [ sqrt(r) d/dr (nu Sigma sqrt(r)) ]
    rhs_sigma = (3 / r) * ddr(sp.sqrt(r) * ddr(nu * Sig * sp.sqrt(r)))
    rhs_Mx = sp.simplify(4 * sp.pi * RE**2 * x**3 * rhs_sigma)
    Mx = 4 * sp.pi * RE**2 * x**3 * Sig
    rhs_Mx_expected = sp.simplify(sp.Rational(3, 4) / RE**2 * sp.diff(nu * Mx / x**2, x, 2))
    res_lbp = sp.simplify(rhs_Mx - rhs_Mx_expected)
    assert res_lbp == 0, f"LBP transform residual: {res_lbp}"
    checks.append({"id": "T3_LBP_x_coordinate_transform", "residual": str(res_lbp)})

    # Exact mass & angular momentum flux identities in x-coordinate
    F = sp.Function("F")(x)
    # dM_x/dt = d^2 F / dx^2  (with F = 3/(4 RE^2) * nu * M_x / x^2)
    x1, x2 = sp.symbols("x_1 x_2", positive=True)
    dM_dt = sp.integrate(sp.diff(F, x, 2), (x, x1, x2))
    dL_dt = sp.integrate(x * sp.diff(F, x, 2), (x, x1, x2))
    res_dM = sp.simplify(dM_dt - (sp.diff(F, x).subs(x, x2) - sp.diff(F, x).subs(x, x1)))
    res_dL = sp.simplify(
        dL_dt - ((x2 * sp.diff(F, x).subs(x, x2) - F.subs(x, x2)) - (x1 * sp.diff(F, x).subs(x, x1) - F.subs(x, x1)))
    )
    assert res_dM == 0 and res_dL == 0
    checks.append({"id": "T3_flux_mass_L_conservation", "residual": str(res_dM)})

    # Martingale exit probabilities with absorbing boundaries F(1)=F(x_R)=0 and torque loss dl_res
    x0, xR, M0, dl_res = sp.symbols("x_0 x_R M_0 dl_res", real=True)
    MEa, MRo = sp.symbols("M_Earth M_Roche", real=True)
    sol = sp.solve(
        [
            sp.Eq(MEa + MRo, M0),
            sp.Eq(1 * MEa + xR * MRo, (x0 - dl_res) * M0),
        ],
        [MEa, MRo],
    )
    res_roche = sp.simplify(sol[MRo] / M0 - (x0 - 1 - dl_res) / (xR - 1))
    res_earth = sp.simplify(sol[MEa] / M0 - (xR - x0 + dl_res) / (xR - 1))
    assert res_roche == 0 and res_earth == 0
    checks.append({"id": "T3_martingale_exit_with_torque", "residual": str(res_roche)})

    # Radiation-limited interior pile-up theorem:
    # Sigma * nu_TS = (8/9) * sigma_SB * T_p^4 / Omega^2 = (8/9) * sigma_SB * T_p^4 * r^3 / (G M_E)
    Om2 = G * ME / r**3
    sig_nu_ts = sp.Rational(8, 9) * sigSB * Tp**4 / Om2
    rhs_sig_ts = sp.simplify((3 / r) * ddr(sp.sqrt(r) * ddr(sig_nu_ts * sp.sqrt(r))))
    expected_sig_ts = sp.simplify(28 * sigSB * Tp**4 * r / (G * ME))
    res_pileup = sp.simplify(rhs_sig_ts - expected_sig_ts)
    assert res_pileup == 0, f"Radiation-limited pile-up residual: {res_pileup}"
    checks.append({"id": "T3_radiation_limited_pileup_exact", "residual": str(res_pileup)})

    # Constant-nu Bessel J_{+-1/4} Sturm-Liouville mode verification:
    # d_t M_x = D_0 d_xx (M_x / x^2); let w = M_x/x^2 => x^2 d_t w = D_0 w''
    # Separating w(x,t) = exp(-D_0 k^2 t) * y(x) gives y'' + k^2 x^2 y = 0
    k = sp.Symbol("k", positive=True)
    for order in (sp.Rational(1, 4), -sp.Rational(1, 4)):
        y = sp.sqrt(x) * sp.besselj(order, k * x**2 / 2)
        ode_res = sp.simplify(sp.diff(y, x, 2) + k**2 * x**2 * y)
        # Note: SymPy needs besselsimp for exact zero
        ode_res = sp.simplify(sp.besselsimp(ode_res))
        assert ode_res == 0, f"Bessel mode order={order} residual={ode_res}"
    checks.append({"id": "T3_bessel_quarter_eigenmode_ode", "residual": "0"})

    # Exact algebraic audit of legacy solve.cpp discrete operator:
    # sum_{i=0}^{N-1} x_i * (f_{i-1} - 2 f_i + f_{i+1}) with f_{-1}=0, f_N=f_{N-1}
    # For general symbolic N=5 (exact telescoping check):
    N_test = 5
    dx = sp.Symbol("dx", positive=True)
    f = sp.symbols(f"f0:{N_test}")
    xs = [1 + (i + sp.Rational(1, 2)) * dx for i in range(N_test)]
    def flux(j):
        if j < 0:
            return sp.Integer(0)
        if j >= N_test:
            return f[N_test - 1]
        return f[j]

    dM_leg = sp.simplify(sum(flux(i - 1) + flux(i + 1) - 2 * flux(i) for i in range(N_test)))
    dL_leg = sp.simplify(sum(xs[i] * (flux(i - 1) + flux(i + 1) - 2 * flux(i)) for i in range(N_test)))
    # Expected pure inner-wall loss with zero outer torque leak would be -xs[-1_ghost]*f0 = -(1 - dx/2)*f0
    # Compute exact outer-boundary leak coefficient multiplying f_{N-1}:
    res_dM_leg = sp.simplify(dM_leg + f[0])
    assert res_dM_leg == 0
    # dL_leg = -(1 - dx/2)*f0 - dx * f_{N-1}: inner ghost is at x = 1 - dx/2 < 1,
    # AND outer Neumann ghost f_N = f_{N-1} leaks angular momentum -dx * f_{N-1} per step!
    dL_expected = -(1 - sp.Rational(1, 2) * dx) * f[0] - dx * f[N_test - 1]
    res_dL_leg = sp.simplify(dL_leg - dL_expected)
    assert res_dL_leg == 0, f"Legacy dL mismatch: {dL_leg} vs {dL_expected}"
    checks.append({
        "id": "T3_legacy_outer_torque_leak_and_ghost_inner_radius",
        "residual": str(res_dL_leg),
        "dM_legacy": str(dM_leg),
        "dL_legacy": str(dL_leg),
        "inner_ghost_radius_x": "1 - dx/2",
        "outer_torque_leak_term": "-dx * f_{N-1}",
    })

    return checks


def certify_numerical():
    RE = flint.arb(C.R_EARTH_CM)
    G = flint.arb(C.G_CGS)
    ME = flint.arb(C.M_EARTH_G)
    ML = flint.arb(C.M_MOON_G)
    sigSB = flint.arb(C.SIGMA_SB_CGS)
    aR_ratio = flint.arb(C.R_ROCHE_RATIO)
    xR = aR_ratio.sqrt()
    yr = flint.arb(C.SEC_PER_YEAR)

    # Exact martingale exit fractions for legacy x0 centers (zero external torque)
    martingale_table = []
    for a, x0_s in [(0, "1.35"), (1, "1.52"), (2, "1.69"), (3, "1.86")]:
        x0 = flint.arb(x0_s)
        if float(x0.mid()) < float(xR.mid()):
            p_roche = (x0 - 1) / (xR - 1)
            p_earth = (xR - x0) / (xR - 1)
            dl_zero = x0 - 1
        else:
            p_roche = flint.arb(1)
            p_earth = flint.arb(0)
            dl_zero = xR - 1
        martingale_table.append({
            "a": a,
            "x0": float(x0_s),
            "r0_over_RE": float((x0**2).mid()),
            "inside_Roche": bool(float(x0.mid()) < float(xR.mid())),
            "P_Roche_zero_torque": arb_record(p_roche, 25),
            "P_Earth_zero_torque": arb_record(p_earth, 25),
            "dl_res_for_zero_supply": arb_record(dl_zero, 25),
        })

    # Exact fundamental Sturm-Liouville eigenvalue k_1 for constant-nu LBP PDE on [1, sqrt(2.9)]
    # Boundary conditions: y(1) = 0, y(xR) = 0 for y(x) = sqrt(x) [A J_{1/4}(k x^2 / 2) + B J_{-1/4}(k x^2 / 2)]
    xR_mp = mp.sqrt(mp.mpf(C.R_ROCHE_RATIO))
    def det_mode(k_val):
        z1 = k_val / 2
        z2 = k_val * xR_mp**2 / 2
        return (
            mp.besselj(mp.mpf("0.25"), z1) * mp.besselj(mp.mpf("-0.25"), z2)
            - mp.besselj(mp.mpf("-0.25"), z1) * mp.besselj(mp.mpf("0.25"), z2)
        )

    # Scan for first 3 positive zeros
    zeros = []
    # Asymptotic spacing: z2 - z1 = k*(xR^2 - 1)/2 = k*1.9/2 = 0.95*k ~ n*pi => k_n ~ n*pi/0.95
    for n in range(1, 4):
        k_guess = n * mp.pi / ((xR_mp**2 - 1) / 2)
        kn = mp.findroot(det_mode, k_guess)
        # Verify residual < 1e-70
        res_k = abs(det_mode(kn))
        assert res_k < mp.mpf("1e-70"), f"Bessel mode {n} residual {res_k}"
        # Decay rate lambda_n = 3*nu_0/(4 RE^2) * k_n^2; report dimensionless Lambda_n = (3/4)*k_n^2
        zeros.append({
            "mode": n,
            "k_n": str(mp.nstr(kn, 30)),
            "k_n_float": float(kn),
            "det_residual": float(res_k),
            "Lambda_n_dimless": str(mp.nstr(mp.mpf("0.75") * kn**2, 30)),
        })

    # Radiation-limited local pile-up rate dSigma/dt = 28 sigma_SB T_p^4 r / (G M_E) at r = 2 R_E, T_p = 2000 K
    Tp = flint.arb("2000")
    r2 = flint.arb("2.0") * RE
    dsig_dt = flint.arb(28) * sigSB * Tp**4 * r2 / (G * ME)
    dsig_dt_yr = dsig_dt * yr
    # Characteristic time to pile up 1e6 g/cm^2 (compare against ~10-100 yr lifetime!)
    tau_pileup_1e6_yr = flint.arb("1e6") / dsig_dt_yr

    # Check exact pile-up mass rate integrated over [R_E, a_R]:
    # int_{R_E}^{a_R} 2*pi*r * (28 sigSB Tp^4 r / (G M_E)) dr = 56*pi/3 * sigSB Tp^4 (a_R^3 - R_E^3) / (G M_E)
    aR = xR * xR * RE
    Mdot_pileup_ML_yr = (
        (flint.arb(56) * flint.arb.pi() / 3) * sigSB * Tp**4 * (aR**3 - RE**3) / (G * ME)
    ) * yr / ML

    return {
        "x_R": arb_record(xR, 25),
        "martingale_legacy_centers": martingale_table,
        "bessel_modes_const_nu": zeros,
        "radiation_limited_pileup_2000K": {
            "dSigma_dt_at_2RE_g_cm2_yr": arb_record(dsig_dt_yr, 20),
            "tau_pileup_1e6_g_cm2_yr": arb_record(tau_pileup_1e6_yr, 20),
            "integrated_pileup_ML_yr": arb_record(Mdot_pileup_ML_yr, 20),
        },
    }


def build():
    sym = symbolic_proofs()
    num = certify_numerical()
    out = {
        "schema": "pc-theorem/1",
        "problem": "PC-011237",
        "theorem": "T3_continuum_LBP_PDE_and_martingale_theorem",
        "dps": 80,
        "symbolic_checks": sym,
        "numerical": num,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    p0 = num["martingale_legacy_centers"][0]["P_Roche_zero_torque"]["float"]
    k1 = num["bessel_modes_const_nu"][0]["k_n_float"]
    pu = num["radiation_limited_pileup_2000K"]["tau_pileup_1e6_g_cm2_yr"]["float"]
    print(f"T3_BUILT sym={len(sym)} P_Roche(1.35)={p0:.6f} k1={k1:.6f} tau_pileup_1e6={pu:.3f}yr")


def verify():
    saved = json.loads(OUT_PATH.read_text(encoding="utf-8"))
    sym = symbolic_proofs()
    num = certify_numerical()
    if saved["symbolic_checks"] != sym:
        raise SystemExit("ERROR: T3 symbolic checks mismatch")
    for a, b in zip(saved["numerical"]["martingale_legacy_centers"], num["martingale_legacy_centers"]):
        if abs(float(a["P_Roche_zero_torque"]["mid"]) - float(b["P_Roche_zero_torque"]["mid"])) > 1e-22:
            raise SystemExit("ERROR: T3 martingale mismatch")
    for a, b in zip(saved["numerical"]["bessel_modes_const_nu"], num["bessel_modes_const_nu"]):
        if abs(float(a["k_n"]) - float(b["k_n"])) > 1e-25:
            raise SystemExit("ERROR: T3 bessel mode mismatch")
    pu_s = float(saved["numerical"]["radiation_limited_pileup_2000K"]["tau_pileup_1e6_g_cm2_yr"]["mid"])
    pu_n = float(num["radiation_limited_pileup_2000K"]["tau_pileup_1e6_g_cm2_yr"]["mid"])
    if abs(pu_s - pu_n) > 1e-14:
        raise SystemExit("ERROR: T3 pileup mismatch")
    print(f"T3_VERIFY_OK sym={len(sym)} bessel_modes={len(num['bessel_modes_const_nu'])}")


def main():
    if "--build" in sys.argv:
        build()
    elif "--verify" in sys.argv:
        verify()
    else:
        raise SystemExit("Usage: prove_theorem_3.py --build | --verify")


if __name__ == "__main__":
    main()
