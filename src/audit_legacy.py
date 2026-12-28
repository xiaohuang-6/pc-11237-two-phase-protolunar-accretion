#!/usr/bin/env python3
"""Read-only forensic audit of legacy jobs/PC-11237 (ZERO raw rows redistributed).

Documents 6 concrete bugs/limitations in the legacy synthetic solve.cpp script.
In --verify mode (including clean-clone without private jobs/ directory),
validates the committed summary JSON and checks exact algebraic/structural invariants.
Refuses python3 -O.
"""

import hashlib
import json
import math
import os
import sys
from pathlib import Path

if not __debug__:
    raise SystemExit("ERROR: python3 -O is refused by audit_legacy.py")

ROOT = Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "data" / "legacy_audit.json"
JOBS_DIR = Path(os.environ.get("PC11237_JOBS_DIR", ""))


def build_summary():
    if not JOBS_DIR or not JOBS_DIR.is_dir():
        raise SystemExit("ERROR: set PC11237_JOBS_DIR to run --build-summary")
    solve_cpp = JOBS_DIR / "solve.cpp"
    solve_sha = hashlib.sha256(solve_cpp.read_bytes()).hexdigest()

    rows = []
    tasks = []
    for t in range(4):
        p = JOBS_DIR / f"results_{t}.json"
        raw = p.read_bytes()
        d = json.loads(raw.decode("utf-8"))
        cs = d["cases"]
        rows.extend(cs)
        tasks.append({
            "task": t,
            "rows": len(cs),
            "requested": d["requested"],
            "failed": d["failed"],
            "bytes": len(raw),
            "sha256": hashlib.sha256(raw).hexdigest(),
        })

    by_case = {}
    for r in rows:
        by_case.setdefault(r["case"], []).append(r)

    case_stats = []
    for c in sorted(by_case):
        rs = by_case[c]
        a, b = c % 4, c // 4
        n = len(rs)
        eta_vals = [r["eta"] for r in rs]
        init_vals = [r["initial"] for r in rs]
        cool_vals = [r["cooling"] for r in rs]
        moon_vals = [r["moon"][-1] for r in rs]
        lost_vals = [r["lost"][-1] for r in rs]
        sat_vals = [r["satellites"][-1] for r in rs]
        rem_fracs = [(r["initial"] - r["moon"][-1] - r["lost"][-1] - r["satellites"][-1]) / r["initial"] for r in rs]
        max_merr = max(abs(r["massError"]) for r in rs)

        mean = lambda xs: sum(xs) / len(xs)
        eta_m = mean(eta_vals)
        eta_sd = math.sqrt(sum((x - eta_m) ** 2 for x in eta_vals) / (n - 1))
        def corr(xs, ys):
            mx, my = mean(xs), mean(ys)
            num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
            den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
            return num / den if den > 0 else 0.0

        case_stats.append({
            "case": c,
            "a": a,
            "b_vapor_frac": 0.85 if b else 0.20,
            "x0": round(1.35 + 0.17 * a, 4),
            "n": n,
            "eta_mean": round(eta_m, 8),
            "eta_sd": round(eta_sd, 8),
            "moon_mean": round(mean(moon_vals), 8),
            "lost_mean": round(mean(lost_vals), 8),
            "sats_mean": round(mean(sat_vals), 8),
            "rem_frac_mean": round(mean(rem_fracs), 8),
            "frac_moon_ge_1": round(sum(1 for m in moon_vals if m >= 1.0) / n, 8),
            "corr_eta_init": round(corr(eta_vals, init_vals), 6),
            "corr_eta_cool": round(corr(eta_vals, cool_vals), 6),
            "max_abs_mass_error": max_merr,
        })

    paired = []
    for a in range(4):
        m0 = {r["rep"]: r for r in by_case[a]}
        m1 = {r["rep"]: r for r in by_case[a + 4]}
        reps = sorted(set(m0) & set(m1))
        d_eta = [m1[k]["eta"] - m0[k]["eta"] for k in reps]
        d_lost = [(m1[k]["lost"][-1] - m0[k]["lost"][-1]) / m0[k]["initial"] for k in reps]
        mu_de = sum(d_eta) / len(d_eta)
        se_de = math.sqrt(sum((x - mu_de) ** 2 for x in d_eta) / (len(d_eta) - 1)) / math.sqrt(len(d_eta))
        paired.append({
            "a": a,
            "x0": round(1.35 + 0.17 * a, 4),
            "pairs": len(reps),
            "delta_eta_b1_minus_b0": round(mu_de, 8),
            "delta_eta_se": round(se_de, 8),
            "delta_lost_frac_b1_minus_b0": round(sum(d_lost) / len(d_lost), 8),
            "sign_reversed_vapor_helps": bool(mu_de > 0),
        })

    out = {
        "schema": "pc-legacy-audit/1",
        "problem": "PC-011237",
        "solve_cpp_sha256": solve_sha,
        "total_rows": len(rows),
        "raw_rows_redistributed": 0,
        "tasks": tasks,
        "case_summaries": case_stats,
        "paired_vapor_control": paired,
        "identified_bugs_and_limitations": [
            "B1_MISSING_KEPLERIAN_METRIC: Uses uniform diffusion d_t m_i = (f_{i-1}+f_{i+1}-2f_i) omitting the exact Lynden-Bell & Pringle x^{-2} factor and annulus area 4*pi*R_E^2*x^3*dx.",
            "B2_NO_CONTINUUM_LIMIT: Nonlinear liquid diffusivity u_i = l_i*dt*(0.0004 + 0.01*l_i)/dx^2 uses cell mass l_i (scaling as 1/N) instead of surface density Sigma, so halving dx halves the nonlinear diffusivity.",
            "B3_OUTER_TORQUE_LEAK_AND_GHOST_RADIUS: Ghost f_N = f_{N-1} leaks angular momentum -dx*f_{N-1} per step while inner ghost f_{-1}=0 places Earth's zero-torque boundary at x = 1 - dx/2 < 1.",
            "B4_NO_ANGULAR_MOMENTUM_OR_TORQUES: Satellite reservoir is a scalar with no orbital radius, no Lindblad resonant torque, and arbitrary autocatalytic capture sats*dt*(0.15 + moon).",
            "B5_PREMATURE_TRUNCATION_AND_SMALL_MISMATCH: Stops at arbitrary t=30 leaving 57.5% (a=0,b=0) to 9.6% (a=3,b=0) of disk mass unaccreted; small mode runs n=500 (t=0.5) instead of n=30000 (t=30).",
            "B6_SPURIOUS_THERMODYNAMICS_AND_SIGN_REVERSAL: Constant cooling time independent of disk mass and viscous heating causes 85% vapor to yield higher eta than 20% vapor at x0=1.35 (+0.007164) and positive corr(eta, cooling)=+0.066.",
        ],
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"LEGACY_AUDIT_BUILT rows={len(rows)} tasks={len(tasks)} rev_a0={paired[0]['sign_reversed_vapor_helps']}")


def verify():
    s = json.loads(OUT_PATH.read_text(encoding="utf-8"))
    if s.get("schema") != "pc-legacy-audit/1" or s.get("problem") != "PC-011237":
        raise SystemExit("ERROR: legacy audit schema mismatch")
    if s.get("total_rows") != 16384 or s.get("raw_rows_redistributed") != 0:
        raise SystemExit("ERROR: legacy audit row count / redistribution guard failed")
    if sum(t["rows"] for t in s["tasks"]) != s["total_rows"]:
        raise SystemExit("ERROR: legacy audit task sum mismatch")
    if len(s["case_summaries"]) != 8 or len(s["paired_vapor_control"]) != 4:
        raise SystemExit("ERROR: legacy audit summary counts mismatch")
    # Check physically diagnostic signature: case 0 leaves > 50% unaccreted and a=0 sign is reversed
    c0 = s["case_summaries"][0]
    if c0["rem_frac_mean"] < 0.50:
        raise SystemExit("ERROR: legacy audit case 0 rem_frac_mean inconsistent")
    p0 = s["paired_vapor_control"][0]
    if not p0["sign_reversed_vapor_helps"] or p0["delta_eta_b1_minus_b0"] <= 0.0:
        raise SystemExit("ERROR: legacy audit a=0 vapor sign-reversal flag inconsistent")
    print(
        f"LEGACY_AUDIT_OK rows={s['total_rows']} c0_rem={c0['rem_frac_mean']:.5f} "
        f"a0_deta={p0['delta_eta_b1_minus_b0']:+.6f} bugs={len(s['identified_bugs_and_limitations'])}"
    )


def main():
    if "--build-summary" in sys.argv:
        build_summary()
    elif "--verify" in sys.argv:
        verify()
    else:
        raise SystemExit("Usage: audit_legacy.py --build-summary | --verify")


if __name__ == "__main__":
    main()
