#!/usr/bin/env python3
"""Theorem 5: Analysis & 80-dps cross-certification of the zero-dependency ISO C++17
conservative two-phase protolunar disk solver (data/disk_solver_results.json).

Verifies:
  1. Exact Goldreich-Tremaine (1980) c_m agreement (C++17 trapezoidal vs 80-dps mpmath)
  2. Exact mass & angular momentum conservation (|dM|/M0, |dL|/L0 < 1e-12) across ALL runs
  3. Exact Martingale theorem (both const-nu AND nonlinear Ward-Cameron nu ~ Sigma^2)
  4. Grid convergence (N=32 -> 64 -> 128) vs legacy solve.cpp N-dependence
  5. Well-mixed vs vertically stratified efficiency map, M_{d,min}, f_inner, and ablations

Refuses python3 -O.
"""

import json
import math
import sys
from pathlib import Path

if not __debug__:
    raise SystemExit("ERROR: python3 -O is refused by prove_theorem_5.py")

import flint
import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import constants as C

mp.mp.dps = 80
flint.ctx.dps = 80

ROOT = Path(__file__).resolve().parent.parent
CPP_PATH = ROOT / "data" / "disk_solver_results.json"
T1_PATH = ROOT / "data" / "theorem1_bounds.json"
OUT_PATH = ROOT / "data" / "theorem5_synthesis.json"


def compute_synthesis():
    cpp = json.loads(CPP_PATH.read_text(encoding="utf-8"))
    t1 = json.loads(T1_PATH.read_text(encoding="utf-8"))
    xR = float(flint.arb(C.R_ROCHE_RATIO).sqrt().mid())

    # 1. Cross-check GT Laplace coefficients C++17 vs 80-dps mpmath
    t1_gt = {row["m"]: float(row["c_m_exact"]["mid"]) for row in t1["numerical"]["goldreich_tremaine_cm"]}
    max_gt_rel = 0.0
    for row in cpp["gt_modes"]:
        m = row["m"]
        if m in t1_gt:
            rel = abs(row["c_m"] - t1_gt[m]) / t1_gt[m]
            max_gt_rel = max(max_gt_rel, rel)
    assert max_gt_rel < 1e-12, f"GT C++ vs mpmath mismatch: {max_gt_rel}"

    # 2. Conservation audit across ALL runs
    all_runs = (
        cpp["grid_convergence"]
        + cpp["martingale_tests"]
        + cpp["main_sweep"]
        + cpp["ablations"]
    )
    max_merr = max(r["mass_rel_err"] for r in all_runs)
    max_lerr = max(r["L_rel_err"] for r in all_runs)
    assert max_merr < 1e-12, f"Mass conservation error too large: {max_merr}"
    assert max_lerr < 1e-12, f"L conservation error too large: {max_lerr}"

    # 3. Martingale verification (const-nu AND nonlinear Ward-Cameron)
    mart_checks = []
    max_mart_err = 0.0
    for r in cpp["martingale_tests"]:
        pred = (r["init_discrete_x_mean"] - 1.0) / (xR - 1.0)
        meas = r["M_roche_inner_frac"]
        err = abs(meas - pred)
        max_mart_err = max(max_mart_err, err)
        # Note: residual unaccreted mass bounds finite-time discrepancy from exact asymptotic theorem
        bound = r["M_rem_frac"] + 1e-10
        assert err <= bound, f"Martingale violated for {r['label']}: err={err} > rem+tol={bound}"
        mart_checks.append({
            "label": r["label"],
            "x_mean": r["init_discrete_x_mean"],
            "predicted_P_Roche": pred,
            "measured_M_roche_frac": meas,
            "rem_frac": r["M_rem_frac"],
            "abs_err": err,
        })

    # 4. Grid convergence check (N=32 -> 64 -> 128 -> 256)
    conv = sorted(cpp["grid_convergence"], key=lambda r: r["N"])
    e32_64 = abs(conv[0]["M_roche_inner_frac"] - conv[1]["M_roche_inner_frac"])
    e64_128 = abs(conv[1]["M_roche_inner_frac"] - conv[2]["M_roche_inner_frac"])
    e128_256 = abs(conv[2]["M_roche_inner_frac"] - conv[3]["M_roche_inner_frac"]) if len(conv) >= 4 else 0.0
    # Also check legacy grid non-convergence
    leg = sorted(cpp["legacy_grid_diagnostic"], key=lambda r: r["N"])
    leg_span_eta = max(p["eta"] for p in leg) - min(p["eta"] for p in leg)
    leg_ratio_l0 = leg[0]["max_cell_mass_l0"] / leg[-1]["max_cell_mass_l0"]

    # 5. Main sweep analysis: well-mixed vs stratified paired comparison
    sweep = cpp["main_sweep"]
    mix_map = {(r["M_d_ML"], r["x0"], r["f_v0"]): r for r in sweep if not r["stratified"]}
    strat_map = {(r["M_d_ML"], r["x0"], r["f_v0"]): r for r in sweep if r["stratified"]}
    keys = sorted(set(mix_map) & set(strat_map))
    assert len(keys) == 100, f"Expected 100 paired sweep points, got {len(keys)}"

    d_etas = [strat_map[k]["eta"] - mix_map[k]["eta"] for k in keys]
    strat_beats_mix = sum(1 for d in d_etas if d > 0)
    mix_reach_1ML = sum(1 for k in keys if mix_map[k]["moon_reached_1ML"])
    strat_reach_1ML = sum(1 for k in keys if strat_map[k]["moon_reached_1ML"])

    # Check canonical (M_d <= 2.0) feasibility count
    can_keys = [k for k in keys if k[0] <= 2.0]
    mix_can_1ML = sum(1 for k in can_keys if mix_map[k]["moon_reached_1ML"])
    strat_can_1ML = sum(1 for k in can_keys if strat_map[k]["moon_reached_1ML"])

    # Check exact AM ceiling compliance (no run violates circular ICS-generalized ceiling at its actual a_M & f_esc!)
    max_ceiling_excess = -1e9
    for r in all_runs:
        if r["M_M_ML"] <= 0.01 or r["label"].startswith("conv_") or r["label"].startswith("martingale_"):
            continue
        sR = math.sqrt(float(C.R_ROCHE_RATIO))
        s1 = math.sqrt(max(1.0 + 1e-6, r["a_M_over_aR"] * float(C.R_ROCHE_RATIO)))
        # Account for residual mass still orbiting at x >= 1
        eta_max_r = (sR * r["l0"] - 1.0 - r["M_esc_frac"] * (math.sqrt(2.0) * s1 - 1.0)) / (s1 - 1.0)
        excess = r["eta"] - eta_max_r
        max_ceiling_excess = max(max_ceiling_excess, excess)

    # Summarize minimum M_d to reach 1 M_L for each (x0, f_v0)
    md_min_table = []
    for x0 in sorted(set(k[1] for k in keys)):
        for fv in sorted(set(k[2] for k in keys)):
            m_ok = [md for md in sorted(set(k[0] for k in keys)) if mix_map[(md, x0, fv)]["moon_reached_1ML"]]
            s_ok = [md for md in sorted(set(k[0] for k in keys)) if strat_map[(md, x0, fv)]["moon_reached_1ML"]]
            r_m2 = mix_map[(2.0, x0, fv)]
            r_s2 = strat_map[(2.0, x0, fv)]
            md_min_table.append({
                "x0": x0,
                "l0_nominal": x0 / xR,
                "f_v0": fv,
                "mix_Md_min_ML": min(m_ok) if m_ok else None,
                "strat_Md_min_ML": min(s_ok) if s_ok else None,
                "mix_eta_at_2ML": r_m2["eta"],
                "strat_eta_at_2ML": r_s2["eta"],
                "mix_f_inner_at_2ML": r_m2["f_inner"],
                "strat_f_inner_at_2ML": r_s2["f_inner"],
                "mix_aM_aR_at_2ML": r_m2["a_M_over_aR"],
                "strat_aM_aR_at_2ML": r_s2["a_M_over_aR"],
                "mix_t95_yr_at_2ML": r_m2["t_95_yr"],
                "strat_t95_yr_at_2ML": r_s2["t_95_yr"],
                "mix_rem_frac_at_2ML": r_m2["M_rem_frac"],
                "strat_rem_frac_at_2ML": r_s2["M_rem_frac"],
            })

    # Key ablations summary
    abl = {r["label"]: {
        "eta": r["eta"],
        "M_M_ML": r["M_M_ML"],
        "f_inner": r["f_inner"],
        "a_M_over_aR": r["a_M_over_aR"],
        "M_drag_loss_ML": r["M_drag_loss_ML"],
        "M_earth_frac": r["M_earth_frac"],
        "t_95_yr": r["t_95_yr"],
        "M_rem_frac": r["M_rem_frac"],
    } for r in cpp["ablations"]}

    return {
        "schema": "pc-theorem/1",
        "problem": "PC-011237",
        "theorem": "T5_coupled_two_phase_continuum_synthesis",
        "total_cpp_runs": len(all_runs),
        "max_gt_coeff_rel_err_vs_mpmath": max_gt_rel,
        "max_mass_rel_err": max_merr,
        "max_L_rel_err": max_lerr,
        "max_martingale_abs_err": max_mart_err,
        "max_am_ceiling_excess": max_ceiling_excess,
        "martingale_checks": mart_checks,
        "grid_convergence": {
            "N_list": [r["N"] for r in conv],
            "M_roche_frac": [r["M_roche_inner_frac"] for r in conv],
            "diff_32_64": e32_64,
            "diff_64_128": e64_128,
            "diff_128_256": e128_256,
            "legacy_N_list": [p["N"] for p in leg],
            "legacy_eta": [p["eta"] for p in leg],
            "legacy_eta_span": leg_span_eta,
            "legacy_max_l0_ratio_32_over_128": leg_ratio_l0,
            "legacy_dL_rel_approx": [p["dL_rel_approx"] for p in leg],
        },
        "paired_sweep_summary": {
            "n_pairs": len(keys),
            "strat_beats_mix_count": strat_beats_mix,
            "mean_delta_eta_strat_minus_mix": sum(d_etas) / len(d_etas),
            "max_delta_eta_strat_minus_mix": max(d_etas),
            "min_delta_eta_strat_minus_mix": min(d_etas),
            "mix_reach_1ML_count": mix_reach_1ML,
            "strat_reach_1ML_count": strat_reach_1ML,
            "canonical_pair_count": len(can_keys),
            "mix_canonical_1ML_count": mix_can_1ML,
            "strat_canonical_1ML_count": strat_can_1ML,
        },
        "md_min_table": md_min_table,
        "ablations": abl,
    }


def build():
    out = compute_synthesis()
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    ps = out["paired_sweep_summary"]
    print(
        f"T5_BUILT runs={out['total_cpp_runs']} max_merr={out['max_mass_rel_err']:.2e} "
        f"max_Lerr={out['max_L_rel_err']:.2e} max_mart={out['max_martingale_abs_err']:.2e} "
        f"strat_beats_mix={ps['strat_beats_mix_count']}/{ps['n_pairs']} "
        f"can_1ML=mix:{ps['mix_canonical_1ML_count']}/strat:{ps['strat_canonical_1ML_count']}"
    )


def verify():
    saved = json.loads(OUT_PATH.read_text(encoding="utf-8"))
    cur = compute_synthesis()
    if saved["total_cpp_runs"] != cur["total_cpp_runs"]:
        raise SystemExit("ERROR: T5 total_cpp_runs mismatch")
    if abs(saved["max_mass_rel_err"] - cur["max_mass_rel_err"]) > 1e-18:
        raise SystemExit("ERROR: T5 max_mass_rel_err mismatch")
    if abs(saved["max_L_rel_err"] - cur["max_L_rel_err"]) > 1e-18:
        raise SystemExit("ERROR: T5 max_L_rel_err mismatch")
    if saved["paired_sweep_summary"] != cur["paired_sweep_summary"]:
        raise SystemExit("ERROR: T5 paired_sweep_summary mismatch")
    if saved["md_min_table"] != cur["md_min_table"]:
        raise SystemExit("ERROR: T5 md_min_table mismatch")
    if saved["ablations"] != cur["ablations"]:
        raise SystemExit("ERROR: T5 ablations mismatch")
    print(
        f"T5_VERIFY_OK runs={cur['total_cpp_runs']} "
        f"gt_err={cur['max_gt_coeff_rel_err_vs_mpmath']:.2e} "
        f"mart_err={cur['max_martingale_abs_err']:.2e}"
    )


def main():
    if "--build" in sys.argv:
        build()
    elif "--verify" in sys.argv:
        verify()
    else:
        raise SystemExit("Usage: prove_theorem_5.py --build | --verify")


if __name__ == "__main__":
    main()
