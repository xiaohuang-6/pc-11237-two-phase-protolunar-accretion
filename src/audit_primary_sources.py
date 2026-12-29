#!/usr/bin/env python3
"""Dynamic primary-source audit for PC-11237 (ZERO hardcoded verified/confirmed booleans).

Every status ("MATCH" or "FLAGGED_DISCREPANCY") in checked_by_calculation is computed
live from theorem outputs and exact 80-dps CGS formulas. Non-computable metadata/text
entries are strictly separated into manual_reading_only.
Refuses python3 -O.
"""

import json
import sys
from pathlib import Path

if not __debug__:
    raise SystemExit("ERROR: python3 -O is refused by audit_primary_sources.py")

import flint

sys.path.insert(0, str(Path(__file__).resolve().parent))
import constants as C

flint.ctx.dps = 80

ROOT = Path(__file__).resolve().parent.parent
T1_PATH = ROOT / "data" / "theorem1_bounds.json"
T2_PATH = ROOT / "data" / "theorem2_two_phase.json"
T4_PATH = ROOT / "data" / "theorem4_gas_drag.json"
OUT_PATH = ROOT / "data" / "primary_source_audit.json"


def compute_audit():
    t1 = json.loads(T1_PATH.read_text(encoding="utf-8"))
    t2 = json.loads(T2_PATH.read_text(encoding="utf-8"))
    t4 = json.loads(T4_PATH.read_text(encoding="utf-8"))

    checked = []

    def add_check(cid, source, locator, quantity, printed, computed, tol_rel, note):
        rel = abs(computed - printed) / abs(printed) if printed != 0 else abs(computed)
        status = "MATCH" if rel <= tol_rel else "FLAGGED_DISCREPANCY"
        checked.append({
            "id": cid,
            "source": source,
            "locator": locator,
            "quantity": quantity,
            "printed_value": printed,
            "computed_value": computed,
            "rel_diff": rel,
            "tol_rel": tol_rel,
            "status": status,
            "note": note,
        })

    # 1. Salmon & Canup (2012, arXiv:1210.0932) Eq. (24) coefficients
    sc24 = t1["numerical"]["sc12_eq24_audit"]
    add_check(
        "PS01_SC12_Eq24_c_l0",
        "arXiv:1210.0932 (Salmon & Canup 2012)",
        "Eq. (24), p. 28",
        "coefficient of L_d/(M_d sqrt(G M_E a_R))",
        sc24["printed_c_l0"],
        sc24["computed_c_l0_approx_inputs"],
        0.01,
        "Using printed sqrt(a_R/R_E)=1.7, a_1/R_E=6.2",
    )
    add_check(
        "PS02_SC12_Eq24_c_0",
        "arXiv:1210.0932 (Salmon & Canup 2012)",
        "Eq. (24), p. 28",
        "constant intercept magnitude",
        sc24["printed_c_0"],
        sc24["computed_c_0_approx_inputs"],
        0.01,
        "Using printed a_1/R_E=6.2",
    )
    add_check(
        "PS03_SC12_Eq24_c_esc",
        "arXiv:1210.0932 (Salmon & Canup 2012)",
        "Eq. (24), p. 28",
        "coefficient of -M_inf/M_d",
        sc24["printed_c_esc"],
        sc24["computed_c_esc_approx_inputs"],
        0.05,
        "Printed Eq. (23) prints (sqrt(2*a1/a_R)-1)/(sqrt(a1/a_R)-1) = (sqrt(4.3)-1)/(sqrt(2.15)-1) = 2.303, matching 2.3 in Eq. (24); it has 1 where sqrt(R_E/a_R) belongs in both numerator and denominator. Exact Eq. (22) conservation yields (sqrt(2*a1/R_E)-1)/(sqrt(a1/R_E)-1) = 1.692 (1.691 at a_R=2.9 R_E, a1=2.15 a_R). Dropping '-1' from Eq. (22) gives 2.363 and is NOT the origin of 2.3.",
    )

    # 2. Salmon & Canup (2012) Eqs. (2), (3), (6), (7), (8)
    sc2 = t2["numerical"]["sc12_eq_audit"]
    add_check(
        "PS04_SC12_Eq2_tau_WC",
        "arXiv:1210.0932 (Salmon & Canup 2012)",
        "Eq. (2), p. 4",
        "tau_WC at r_d=a_R, M_d=M_L (sigma=M_L/(pi*a_R^2)) [yr]",
        0.8,
        sc2["SC12_Eq2_tau_WC_yr_printed_0.8"]["float"],
        0.10,
        "Evaluated at sigma = M_L / (pi*a_R^2); using exact annulus pi*(a_R^2-R_E^2) gives 0.647 yr.",
    )
    add_check(
        "PS05_SC12_Eq3_Toomre_Q",
        "arXiv:1210.0932 (Salmon & Canup 2012)",
        "Eq. (3), p. 5",
        "Toomre Q for silicate vapor at 2000 K, sigma=1e7, r=R_E",
        52.0,
        sc2["SC12_Eq3_Q_printed_52"]["float"],
        0.10,
        "Evaluated at r_d = R_E, T = 2000 K, gamma = 1.4, mu = 30 g/mol, sigma = 1e7 g/cm^2 (verified on p. 5 PNG).",
    )
    add_check(
        "PS06_SC12_Eq6_tau_TS",
        "arXiv:1210.0932 (Salmon & Canup 2012)",
        "Eq. (6), p. 5",
        "tau_TS [yr] at r_d=a_R, M_d=M_L retaining exact 8/9 factor from Eq. (4)",
        50.0,
        sc2["SC12_Eq6_tau_TS_yr_exact_8_9"]["float"],
        0.15,
        "Evaluated at sigma = M_L / (pi*(a_R^2 - R_E^2)); Eq. (5) omits factor 8/9 from Eq. (4).",
    )
    add_check(
        "PS07_SC12_Eq8_sigma_trans",
        "arXiv:1210.0932 (Salmon & Canup 2012)",
        "Eq. (8), p. 6",
        "sigma_trans [g/cm^2] at r_d=a_R, T_p=2000 K (exact 8/9)",
        1.7e6,
        sc2["SC12_Eq8_sigma_trans_exact_8_9"]["float"],
        0.10,
        "SC12 Eq. (8) drops 8/9 factor; exact (8/9)^(1/3) = 0.9615 shift.",
    )

    # 3. Nakajima et al. (2024, arXiv:2404.18145, PSJ 5, 145) Sec. 1.2
    na = t4["numerical"]["nakajima2024_audit"]
    add_check(
        "PS08_Nak24_R_tau1",
        "arXiv:2404.18145 (Nakajima et al. 2024)",
        "Sec. 1.2, p. 3",
        "R_p at tau_f = 1 [km]",
        1.8,
        na["R_tau1_km_printed_1.8"]["float"],
        0.05,
        "Newton regime C_D=0.44, rho_g=40 kg/m^3, rho_p=3000 kg/m^3, r=3 R_E, eta=0.04",
    )
    add_check(
        "PS09_Nak24_t_drift_tau1",
        "arXiv:2404.18145 (Nakajima et al. 2024)",
        "Sec. 1.2, p. 3",
        "residence time r/v_r at tau_f = 1 [days]",
        1.21,
        na["t_drift_tau1_days_printed_1.21"]["float"],
        0.05,
        "Maximum radial drift speed |v_r| = eta * v_K at tau_f = 1",
    )
    add_check(
        "PS10_Nak24_t_cool",
        "arXiv:2404.18145 (Nakajima et al. 2024)",
        "Sec. 1.2, p. 3",
        "radiative cooling timescale [yr]",
        10.0,
        na["t_cool_yr_printed_10"]["float"],
        0.15,
        "M_disk=0.015 M_E, L=1.2e7 J/kg, C_p=1e3 J/kg/K, dT=2000 K, T_ph=2000 K, r=3 R_E",
    )
    add_check(
        "PS11_Nak24_t_settle_2km",
        "arXiv:2404.18145 (Nakajima et al. 2024)",
        "Sec. 1.2, p. 3-4",
        "vertical settling time int_0^H dz/v_settle = 2H/v_settle(H) for R_p=2 km [days]",
        0.22,
        na["t_settle_2km_days_printed_0.22"]["float"],
        0.10,
        "Exact integral of dz/dt = -sqrt(k*z) from z=H to 0 with mu=30 g/mol, T=5200 K, C_D=0.44 gives 0.2278 d (naive H/v_settle(H) = 0.1139 d).",
    )

    # 4. Canup et al. (2021, arXiv:2103.02045) Sec. 4.4 Eq. (4.2) literal evaluation
    c21 = t4["numerical"]["canup2021_1km_check"]
    add_check(
        "PS12_Canup21_1km_drag_hr",
        "arXiv:2103.02045 (Canup et al. 2021)",
        "Sec. 4.4, Eq. (4.2), p. 26",
        "literal Eq. (4.2) tau_GD with C_D=1, rho=3, R=1 km, sigma_G=1e6, H/r=0.3 [hr]",
        10.0,
        c21["t_drift_1km_hr_printed_10"]["float"],
        0.35,
        "Literal Eq. (4.2) evaluates to 32.74 hr for C_D=1 (74.41 hr for C_D=0.44) vs printed ~10 hr (factor ~3.3x).",
    )

    # 5. Couturier et al. (2026, A&A 708, A354) Eq. (3) sign check at x = 2.0
    # Printed Mdot_f,outer has denominator (1 - x) < 0 for x = R_out/R_E > 1!
    x_test = 2.0
    printed_denom_sign = 1.0 - x_test  # negative for R_out > R_E!
    physical_denom_sign = x_test - 1.0
    add_check(
        "PS13_Couturier26_Eq3_denom_sign",
        "Couturier et al. (2026, A&A 708, A354)",
        "Eq. (3), p. 3",
        "sign of (x - 1) denominator in Mdot_{f,outer} at x=2",
        printed_denom_sign,
        physical_denom_sign,
        0.01,
        "Printed Eq. (3) writes (1 - x) instead of (x - 1) in Mdot_{f,outer} denominator, giving opposite sign when R_out > R_E (text uses positive outflow).",
    )

    # 6. Check SC12 Eq. (C6) Goldreich-Tremaine constant (2.51 printed vs exact Bessel combo)
    gt2 = t1["numerical"]["goldreich_tremaine_cm"][0]
    add_check(
        "PS14_SC12_EqC6_bessel_const",
        "arXiv:1210.0932 (Salmon & Canup 2012)",
        "Eq. (C6), p. 38",
        "K_1(2/3) + 2 K_0(2/3) constant",
        2.51,
        gt2["bracket_ratio_2.51_const"],
        0.02,
        "80-dps mpmath evaluation of K_1(2/3) + 2 K_0(2/3)",
    )

    manual_only = [
        {
            "id": "MR01",
            "source": "Downey & Canup (2026), Icarus 459, 117208",
            "doi": "10.1016/j.icarus.2026.117208",
            "abstract_url": "https://cosmochemistry-papers.com/2026/06/29/rapidly-accreting-the-moon-from-an-extended-canonical-disk/",
            "access": "Crossref metadata verified; readable abstract checked via Cosmochemistry Papers mirror (reports vertically stratified inner melt and vapor lowers final Moon mass by 20% on average vs well-mixed); ScienceDirect HTTP 403 paywall not bypassed",
            "role": "card source 2 (progress)",
        },
        {
            "id": "MR02",
            "source": "Downey, Canup, Salmon & Rufu (2025), 56th LPSC #2825",
            "url": "https://www.hou.usra.edu/meetings/lpsc2025/pdf/2825.pdf",
            "access": "Full 2-page PDF read directly via Ghostscript txtwrite",
            "role": "settled item 2 (stratified vs well-mixed motivation)",
        },
        {
            "id": "MR03",
            "source": "Salmon & Canup (2014), Phil. Trans. R. Soc. A 372, 20130256 (arXiv:1412.8080)",
            "url": "https://arxiv.org/abs/1412.8080",
            "access": "PDF downloaded and text extracted",
            "role": "non-canonical disk accretion efficiencies",
        },
        {
            "id": "MR04",
            "source": "Ward (2012), ApJ 744, 140",
            "doi": "10.1088/0004-637x/744/2/140",
            "access": "Crossref metadata verified",
            "role": "vertical stratification of protolunar disk",
        },
        {
            "id": "MR05",
            "source": "Ward (2014), Phil. Trans. R. Soc. A 372, 20130250",
            "doi": "10.1098/rsta.2013.0250",
            "access": "Crossref & PMC4128268 header XML verified (full XML disallowed by publisher)",
            "role": "evolution of stratified protolunar disk",
        },
        {
            "id": "MR06",
            "source": "Charnoz & Michaut (2015), Icarus 260, 440-463",
            "doi": "10.1016/j.icarus.2015.07.018",
            "access": "Crossref metadata verified",
            "role": "1D viscous & thermodynamic evolution",
        },
        {
            "id": "MR07",
            "source": "Nakajima & Stevenson (2014), Icarus 233, 259-267 (arXiv:1401.3036)",
            "url": "https://arxiv.org/abs/1401.3036",
            "access": "PDF downloaded (initial entropy & vapor fractions ~20% vs 80-90%)",
            "role": "initial thermal state of Moon-forming disk",
        },
        {
            "id": "MR08",
            "source": "Lock et al. (2018), JGR Planets 123, 910-951 (arXiv:1802.10223)",
            "url": "https://arxiv.org/abs/1802.10223",
            "access": "PDF downloaded and text extracted",
            "role": "synestia & pressure-supported vapor context",
        },
        {
            "id": "MR09",
            "source": "Mullen & Gammie (2020), ApJL 903, L15 (arXiv:2010.04798)",
            "url": "https://arxiv.org/abs/2010.04798",
            "access": "PDF downloaded and text extracted",
            "role": "magnetized protolunar disk / MRI viscosity context",
        },
        {
            "id": "MR10",
            "source": "Thompson & Stevenson (1988), ApJ 333, 452-481",
            "doi": "10.1086/166760",
            "access": "Referenced via SC12 Eqs. (4)-(8) & Canup+21 Sec. 4.3.2 (paywalled journal scan)",
            "role": "foundational two-phase disk model",
        },
        {
            "id": "MR11",
            "source": "Ida, Canup & Stewart (1997), Nature 389, 353-357",
            "doi": "10.1038/389353a0",
            "access": "Referenced via SC12 Sec. 4.3.2 & Canup+21 Eq. (3.2) (Crossref 404 on old Nature DOI)",
            "role": "foundational N-body lunar accretion scaling",
        },
        {
            "id": "MR12",
            "source": "Couturier et al. (2026), A&A 708, A354 Table 3",
            "url": "https://www.ncorpion.com/PDF/Couturier_etal_2026.pdf",
            "access": "Full 14-page PDF read directly via Ghostscript txtwrite",
            "role": "settled item 3 (long-term fragmentation & MMR losses favoring M_d >= ~2 M_L)",
        },
    ]

    flagged = sum(1 for c in checked if c["status"] == "FLAGGED_DISCREPANCY")
    return {
        "schema": "pc-primary-audit/1",
        "problem": "PC-011237",
        "checked_count": len(checked),
        "flagged_count": flagged,
        "manual_only_count": len(manual_only),
        "checked_by_calculation": checked,
        "manual_reading_only": manual_only,
    }


def build():
    out = compute_audit()
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(
        f"PRIMARY_AUDIT_BUILT checked={out['checked_count']} "
        f"flagged={out['flagged_count']} manual_only={out['manual_only_count']}"
    )
    for c in out["checked_by_calculation"]:
        print(f"  {c['id']}: {c['status']} printed={c['printed_value']} computed={c['computed_value']:.6g} rel={c['rel_diff']:.3e}")


def verify():
    saved = json.loads(OUT_PATH.read_text(encoding="utf-8"))
    cur = compute_audit()
    if saved["checked_count"] != cur["checked_count"] or saved["flagged_count"] != cur["flagged_count"]:
        raise SystemExit("ERROR: primary audit counts mismatch")
    if saved["manual_only_count"] != cur["manual_only_count"]:
        raise SystemExit("ERROR: primary audit manual_only_count mismatch")
    for a, b in zip(saved["checked_by_calculation"], cur["checked_by_calculation"]):
        if a["id"] != b["id"] or a["status"] != b["status"] or abs(a["computed_value"] - b["computed_value"]) > 1e-12:
            raise SystemExit(f"ERROR: primary audit entry mismatch for {b['id']}")
    print(
        f"PRIMARY_AUDIT_OK checked={cur['checked_count']} "
        f"flagged={cur['flagged_count']} manual_only={cur['manual_only_count']}"
    )


def main():
    if "--build" in sys.argv:
        build()
    elif "--verify" in sys.argv:
        verify()
    else:
        raise SystemExit("Usage: audit_primary_sources.py --build | --verify")


if __name__ == "__main__":
    main()
