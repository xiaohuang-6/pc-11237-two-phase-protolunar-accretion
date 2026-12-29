#!/usr/bin/env python3
"""31 adversarial mathematical, code, data, refusal, and manifest SHA-256 tamper tests.

Copies repo into a temp directory before mutating; never modifies repository files.
Refuses python3 -O.
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

if not __debug__:
    raise SystemExit("ERROR: python3 -O is refused by tamper_suite.py")

ROOT = Path(__file__).resolve().parent.parent


def run_cmd(cmd, cwd, env=None):
    p = subprocess.run(cmd, cwd=str(cwd), capture_output=True, text=True, env=env)
    return p.returncode


def main():
    if "--verify" not in sys.argv:
        raise SystemExit("Usage: tamper_suite.py --verify")
    tests = []

    def expect_reject(name, mutate, cmd, env=None):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td) / "repo"
            shutil.copytree(ROOT, tmp, ignore=shutil.ignore_patterns(".git", "__pycache__", "disk_solver"))
            mutate(tmp)
            rc = run_cmd(["bash", "-c", cmd], tmp, env=env)
            if rc == 0:
                raise SystemExit(f"TAMPER_NOT_REJECTED: {name}")
            tests.append(name)

    def patch_json(p, fn):
        d = json.loads(p.read_text(encoding="utf-8"))
        fn(d)
        p.write_text(json.dumps(d, indent=2) + "\n", encoding="utf-8")

    def replace_text(p, old, new):
        s = p.read_text(encoding="utf-8")
        if old not in s:
            raise AssertionError(f"Pattern not found in {p}: {old}")
        p.write_text(s.replace(old, new, 1), encoding="utf-8")

    # 1-4: Theorem 1 symbolic & numerical tampers
    expect_reject("T01_T1_corrupt_eta_ceiling", lambda r: replace_text(r/"src/prove_theorem_1.py", "chi * sp.sqrt(2 * XM * aR_RE) - 1", "chi * sp.sqrt(2 * XM * aR_RE) + 1"), "python3 -B src/prove_theorem_1.py --verify")
    expect_reject("T02_T1_corrupt_uniform_h_4_5", lambda r: replace_text(r/"src/prove_theorem_1.py", "sp.Rational(4, 5)", "sp.Rational(3, 5)"), "python3 -B src/prove_theorem_1.py --verify")
    expect_reject("T03_T1_shift_sc12_c_esc", lambda r: patch_json(r/"data/theorem1_bounds.json", lambda d: d["numerical"]["sc12_eq24_audit"].__setitem__("computed_c_esc_approx_inputs", 2.30)), "python3 -B src/prove_theorem_1.py --verify")
    expect_reject("T04_T1_corrupt_gt_cm2", lambda r: patch_json(r/"data/theorem1_bounds.json", lambda d: d["numerical"]["goldreich_tremaine_cm"][0]["c_m_exact"].__setitem__("mid", "9.99")), "python3 -B src/prove_theorem_1.py --verify")

    # 5-7: Theorem 2 symbolic & numerical tampers
    expect_reject("T05_T2_corrupt_8_9_prefactor", lambda r: replace_text(r/"src/prove_theorem_2.py", "sp.Rational(8, 9) * sigSB", "sp.Rational(7, 9) * sigSB"), "python3 -B src/prove_theorem_2.py --verify")
    expect_reject("T06_T2_corrupt_lyapunov_sign", lambda r: replace_text(r/"src/prove_theorem_2.py", "dV + (u - 1)**2", "dV - (u - 1)**2"), "python3 -B src/prove_theorem_2.py --verify")
    expect_reject("T07_T2_shift_sigma_trans", lambda r: patch_json(r/"data/theorem2_two_phase.json", lambda d: d["numerical"]["sc12_eq_audit"]["SC12_Eq8_sigma_trans_exact_8_9"].__setitem__("mid", "1.0e6")), "python3 -B src/prove_theorem_2.py --verify")

    # 8-10: Theorem 3 symbolic & numerical tampers
    expect_reject("T08_T3_corrupt_lbp_3_4", lambda r: replace_text(r/"src/prove_theorem_3.py", "sp.Rational(3, 4) / RE**2", "sp.Rational(1, 2) / RE**2"), "python3 -B src/prove_theorem_3.py --verify")
    expect_reject("T09_T3_corrupt_pileup_28", lambda r: replace_text(r/"src/prove_theorem_3.py", "28 * sigSB", "24 * sigSB"), "python3 -B src/prove_theorem_3.py --verify")
    expect_reject("T10_T3_shift_bessel_k1", lambda r: patch_json(r/"data/theorem3_pde_martingale.json", lambda d: d["numerical"]["bessel_modes_const_nu"][0].__setitem__("k_n", "3.0")), "python3 -B src/prove_theorem_3.py --verify")

    # 11-13: Theorem 4 symbolic & numerical tampers
    expect_reject("T11_T4_corrupt_nak24_8_3", lambda r: replace_text(r/"src/prove_theorem_4.py", "sp.Rational(8, 3) * rho_p", "sp.Rational(4, 3) * rho_p"), "python3 -B src/prove_theorem_4.py --verify")
    expect_reject("T12_T4_corrupt_inspiral_sign", lambda r: replace_text(r/"src/prove_theorem_4.py", "sp.diff(r_sol, t) + A *", "sp.diff(r_sol, t) - A *"), "python3 -B src/prove_theorem_4.py --verify")
    expect_reject("T13_T4_shift_R_tau1", lambda r: patch_json(r/"data/theorem4_gas_drag.json", lambda d: d["numerical"]["nakajima2024_audit"]["R_tau1_km_printed_1.8"].__setitem__("mid", "5.0")), "python3 -B src/prove_theorem_4.py --verify")

    # 14-16: Theorem 5 C++17 conservation, martingale & sweep tampers
    expect_reject("T14_T5_violate_mass_conservation", lambda r: patch_json(r/"data/disk_solver_results.json", lambda d: d["main_sweep"][0].__setitem__("mass_rel_err", 1e-6)), "python3 -B src/prove_theorem_5.py --verify")
    expect_reject("T15_T5_violate_martingale", lambda r: patch_json(r/"data/disk_solver_results.json", lambda d: d["martingale_tests"][0].__setitem__("M_roche_inner_frac", 0.99)), "python3 -B src/prove_theorem_5.py --verify")
    expect_reject("T16_T5_corrupt_gt_cpp_mode", lambda r: patch_json(r/"data/disk_solver_results.json", lambda d: d["gt_modes"][0].__setitem__("c_m", 1.23)), "python3 -B src/prove_theorem_5.py --verify")

    # 17-18: Legacy archive audit tampers
    expect_reject("T17_legacy_row_count", lambda r: patch_json(r/"data/legacy_audit.json", lambda d: d.__setitem__("total_rows", 100)), "python3 -B src/audit_legacy.py --verify")
    expect_reject("T18_legacy_redistribution_flag", lambda r: patch_json(r/"data/legacy_audit.json", lambda d: d.__setitem__("raw_rows_redistributed", 1)), "python3 -B src/audit_legacy.py --verify")

    # 19-20: Primary-source audit tampers
    expect_reject("T19_hide_sc12_eq24_flag", lambda r: patch_json(r/"data/primary_source_audit.json", lambda d: [c.__setitem__("status", "MATCH") for c in d["checked_by_calculation"] if c["id"] == "PS03_SC12_Eq24_c_esc"]), "python3 -B src/audit_primary_sources.py --verify")
    expect_reject("T20_hide_couturier_sign_flag", lambda r: patch_json(r/"data/primary_source_audit.json", lambda d: [c.__setitem__("status", "MATCH") for c in d["checked_by_calculation"] if c["id"] == "PS13_Couturier26_Eq3_denom_sign"]), "python3 -B src/audit_primary_sources.py --verify")

    # 21-24: Manifest SHA-256 & forbidden file tampers
    expect_reject("T21_manifest_bitflip_readme", lambda r: (r/"README.md").write_text((r/"README.md").read_text(encoding="utf-8") + " ", encoding="utf-8"), "python3 -B src/build_manifest.py --verify")
    expect_reject("T22_manifest_forbidden_pdf", lambda r: (r/"leak.pdf").write_bytes(b"%PDF-1.4\n"), "python3 -B src/build_manifest.py --verify")
    expect_reject("T23_manifest_missing_file", lambda r: (r/"src/constants.py").unlink(), "python3 -B src/build_manifest.py --verify")
    expect_reject("T24_manifest_bad_digest", lambda r: patch_json(r/"manifest.json", lambda d: d["files"][0].__setitem__("sha256", "0" * 64)), "python3 -B src/build_manifest.py --verify")

    # 25-26: python3 -O & PYTHONOPTIMIZE=1 refusal checks
    env_opt = dict(os.environ)
    env_opt["PYTHONOPTIMIZE"] = "1"
    expect_reject("T25_refuse_python_dash_O", lambda r: None, "python3 -O -B src/build_manifest.py --verify")
    expect_reject("T26_refuse_PYTHONOPTIMIZE", lambda r: None, "python3 -B src/prove_theorem_1.py --verify", env=env_opt)

    # 27-30: rev-1 regression tampers (SC12 Eq. 23 erratum, zero torque clipping, f_inner provenance, full-grid convergence)
    expect_reject("T27_T1_corrupt_eq23_erratum", lambda r: patch_json(r/"data/theorem1_bounds.json", lambda d: d["numerical"]["sc12_eq24_audit"].__setitem__("computed_printed_eq23_third_term_XM_2.15", 2.36)), "python3 -B src/prove_theorem_1.py --verify")
    expect_reject("T28_T5_inject_torque_clip", lambda r: patch_json(r/"data/disk_solver_results.json", lambda d: d["main_sweep"][0].__setitem__("torque_clip_count", 1)), "python3 -B src/prove_theorem_5.py --verify")
    expect_reject("T29_T5_violate_f_inner_provenance", lambda r: patch_json(r/"data/disk_solver_results.json", lambda d: d["main_sweep"][-1].__setitem__("f_inner", 0.86)), "python3 -B src/prove_theorem_5.py --verify")
    expect_reject("T30_T5_corrupt_full_grid_entry", lambda r: patch_json(r/"data/disk_solver_results.json", lambda d: d["full_grid_convergence"][0].__setitem__("eta", 0.99)), "python3 -B src/prove_theorem_5.py --verify")
    expect_reject("T31_T5_corrupt_tacc_entry", lambda r: patch_json(r/"data/disk_solver_results.json", lambda d: d["tacc_sensitivity"][0].__setitem__("eta", 0.99)), "python3 -B src/prove_theorem_5.py --verify")

    print(f"TAMPER_TESTS_REJECTED={len(tests)}/31")


if __name__ == "__main__":
    main()
